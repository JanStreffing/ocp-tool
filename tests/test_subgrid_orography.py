"""
Tests for step 15, the subgrid orography of a paleo run.

The Lott and Miller statistics themselves are validated against ECMWF's
climate files by tools/validate_subgrid_orography.py, which needs ETOPO1 and
takes a while. These tests cover what step 15 adds around them: the config
switch, the reconstruction entering as an anomaly rather than as the fine
orography, the sea mask, the fields landing under the right GRIB codes, and the
calnoro reader taking either byte order.
"""

import struct
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from conftest import make_config
from ocp_tool.config import _load_paleo_config
from ocp_tool.subgrid_oro_lott_miller import (
    PARAM_ANOR, PARAM_ISOR, PARAM_SDOR, PARAM_SLOR,
    FineOrography, ReducedGaussian, anomaly_delta, compute_sso,
)

SSO_CODES = (PARAM_SDOR, PARAM_ISOR, PARAM_ANOR, PARAM_SLOR)


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------
def write_latlon(path, lat, lon, values, var='z', lat_name='y', lon_name='x'):
    nc = pytest.importorskip('netCDF4')
    with nc.Dataset(path, 'w') as ds:
        ds.createDimension(lat_name, lat.size)
        ds.createDimension(lon_name, lon.size)
        ds.createVariable(lat_name, 'f8', (lat_name,))[:] = lat
        ds.createVariable(lon_name, 'f8', (lon_name,))[:] = lon
        ds.createVariable(var, 'f4', (lat_name, lon_name))[:] = values
    return path


def synthetic_dem(path, step=0.25, seed=0):
    """Cell-centred global DEM: two ridges and some noise, with an ocean half."""
    lat = np.arange(-90 + step / 2, 90, step)
    lon = np.arange(-180 + step / 2, 180, step)
    LON, LAT = np.meshgrid(lon, lat)
    rng = np.random.default_rng(seed)
    z = (1500 * np.exp(-((LON - 20) / 4) ** 2) * (np.abs(LAT) < 60)
         + 800 * np.exp(-((LAT + 30) / 3) ** 2)
         + 50 * rng.standard_normal(LAT.shape))
    z = np.where(LON < -60, -2000.0, z)       # an ocean west of 60W
    return write_latlon(path, lat, lon, z)


def small_grid(nrows=16, npts=32):
    """A regular-in-row Gaussian-like grid, enough for the box mapping."""
    pl = np.full(nrows, npts, dtype=np.int64)
    row_lat = np.linspace(90 - 90 / nrows, -90 + 90 / nrows, nrows)
    start = np.concatenate([[0], np.cumsum(pl)[:-1]])
    return ReducedGaussian(pl=pl, row_lat=row_lat, start=start, size=int(pl.sum()))


# ---------------------------------------------------------------------------
# Config
# ---------------------------------------------------------------------------
PALEO_BASE = {
    'enabled': True,
    'experiment_id': 'LP',
    'reconstruction_dir': '/r',
    'modern_reference_dir': '/m',
    'icmsh_input_file': '/i',
}


def load_paleo(**extra):
    return _load_paleo_config({'paleo': {**PALEO_BASE, **extra}}, Path)


class TestConfig:
    def test_default_is_lott_miller_and_needs_a_dem(self):
        with pytest.raises(ValueError, match='fine_orography is not set'):
            load_paleo()

    def test_lott_miller_with_dem(self):
        p = load_paleo(fine_orography='/dem.grd')
        assert p.subgrid_orography == 'lott_miller'
        assert p.fine_orography == Path('/dem.grd')

    def test_calnoro_binary_alone_still_means_calnoro(self):
        """Configs from before the switch named only the binary."""
        assert load_paleo(calnoro_binary='/a.out').subgrid_orography == 'calnoro'

    def test_calnoro_without_binary_raises(self):
        with pytest.raises(ValueError, match='calnoro_binary is not set'):
            load_paleo(subgrid_orography='calnoro')

    def test_none_needs_nothing(self):
        assert load_paleo(subgrid_orography='none').subgrid_orography == 'none'

    def test_unknown_method_raises(self):
        with pytest.raises(ValueError, match='must be one of'):
            load_paleo(subgrid_orography='lott-miller')


# ---------------------------------------------------------------------------
# anomaly_delta
# ---------------------------------------------------------------------------
class TestAnomalyDelta:
    lat = np.arange(-89.5, 90, 1.0)
    lon = np.arange(-179.5, 180, 1.0)

    def anomaly(self):
        LON, LAT = np.meshgrid(self.lon, self.lat)
        return 100 * np.cos(np.radians(LON)) + LAT

    def test_reproduces_the_grid_points(self):
        d = anomaly_delta(self.lat, self.lon, self.anomaly())
        np.testing.assert_allclose(d(self.lat, self.lon), self.anomaly(), atol=1e-3)

    def test_wraps_at_the_dateline(self):
        """-180 and 180 are the same meridian and sit between two columns."""
        d = anomaly_delta(self.lat, self.lon, self.anomaly())
        a = d(np.array([0.5]), np.array([-180.0, 180.0, 179.9, -179.9]))
        assert a[0, 0] == pytest.approx(a[0, 1])
        a_edge = self.anomaly()[90, [0, -1]].mean()
        assert a[0, 0] == pytest.approx(a_edge, abs=1e-3)

    def test_longitude_convention_does_not_matter(self):
        lon360 = self.lon % 360
        order = np.argsort(lon360)
        d1 = anomaly_delta(self.lat, self.lon, self.anomaly())
        d2 = anomaly_delta(self.lat, lon360[order], self.anomaly()[:, order])
        q_lat, q_lon = np.array([-30.2, 45.7]), np.array([-120.3, 10.0, 200.0])
        np.testing.assert_allclose(d1(q_lat, q_lon), d2(q_lat, q_lon), atol=1e-3)

    def test_constant_beyond_the_outer_rows(self):
        d = anomaly_delta(self.lat, self.lon, self.anomaly())
        np.testing.assert_allclose(d(np.array([-90.0]), self.lon),
                                   d(np.array([-89.5]), self.lon))

    def test_rejects_non_finite(self):
        a = self.anomaly()
        a[3, 3] = np.nan
        with pytest.raises(ValueError, match='non-finite'):
            anomaly_delta(self.lat, self.lon, a)


# ---------------------------------------------------------------------------
# compute_sso around the delta
# ---------------------------------------------------------------------------
class TestComputeSso:
    @pytest.fixture
    def dem(self, tmp_path):
        return FineOrography(synthetic_dem(tmp_path / 'dem.nc'))

    def test_zero_delta_changes_nothing(self, dem):
        grid = small_grid()
        a = compute_sso(dem, grid)
        b = compute_sso(dem, grid, delta=lambda lat, lon: np.zeros((lat.size, lon.size)))
        for key in ('sdor', 'isor', 'anor', 'slor'):
            np.testing.assert_array_equal(a[key], b[key])

    def test_sea_cells_are_zero(self, dem):
        grid = small_grid()
        land = np.zeros(grid.size)
        land[::3] = 1.0
        out = compute_sso(dem, grid, land_fraction=land)
        for key in ('sdor', 'isor', 'anor', 'slor'):
            assert np.all(out[key][land < 0.5] == 0.0), key

    def test_drowning_delta_leaves_no_negative_orography(self, dem):
        """A delta below sea level is sea again, so the box mean stays >= 0."""
        grid = small_grid()
        out = compute_sso(dem, grid,
                          delta=lambda lat, lon: np.full((lat.size, lon.size), -5000.0))
        assert out['mean'].min() >= 0.0
        assert np.allclose(out['sdor'], 0.0)


# ---------------------------------------------------------------------------
# The paleo anomaly from the reconstruction files
# ---------------------------------------------------------------------------
class TestPaleoAnomaly:
    lat = np.arange(-89.5, 90, 1.0)
    lon = np.arange(-179.5, 180, 1.0)

    def paleo(self, tmp_path, paleo_z, modern_z):
        p = write_latlon(tmp_path / 'LP_topo.nc', self.lat, self.lon, paleo_z,
                         var='p4_topo', lat_name='lat', lon_name='lon')
        m = write_latlon(tmp_path / 'Modern_topo.nc', self.lat, self.lon, modern_z,
                         var='etopo1_topo', lat_name='lat', lon_name='lon')
        return SimpleNamespace(get_reconstruction_file=lambda key: p,
                               get_modern_file=lambda key: m)

    def test_bathymetry_change_does_not_enter(self, tmp_path):
        from ocp_tool.paleo_subgrid_oro import paleo_anomaly_delta

        shape = (self.lat.size, self.lon.size)
        modern = np.full(shape, -3000.0)
        paleo = np.full(shape, -500.0)          # shallower sea, still sea
        paleo[:, :10] = 300.0                   # and a new coast
        d = paleo_anomaly_delta(self.paleo(tmp_path, paleo, modern))
        out = d(self.lat, self.lon)
        assert np.allclose(out[:, 20:-20], 0.0)
        assert np.allclose(out[:, 2:8], 300.0)

    def test_grid_mismatch_raises(self, tmp_path):
        from ocp_tool.paleo_subgrid_oro import paleo_anomaly_delta

        shape = (self.lat.size, self.lon.size)
        cfg = self.paleo(tmp_path, np.zeros(shape), np.zeros(shape))
        other = write_latlon(tmp_path / 'other.nc', self.lat[::2], self.lon,
                             np.zeros((self.lat[::2].size, self.lon.size)),
                             var='etopo1_topo', lat_name='lat', lon_name='lon')
        cfg.get_modern_file = lambda key: other
        with pytest.raises(ValueError, match='not on the same grid'):
            paleo_anomaly_delta(cfg)


# ---------------------------------------------------------------------------
# Step 15 end to end on a real ICMGG
# ---------------------------------------------------------------------------
def test_step15_writes_the_four_fields(work_48r1, tmp_path):
    from ocp_tool.paleo_input import _get_grib_field_by_code
    from ocp_tool.paleo_subgrid_oro import modify_paleo_subgrid_orography
    from test_paleo_input import count_messages

    lat = np.arange(-89.5, 90, 1.0)
    lon = np.arange(-179.5, 180, 1.0)
    zeros = np.zeros((lat.size, lon.size))
    p = write_latlon(tmp_path / 'LP_topo.nc', lat, lon, zeros,
                     var='p4_topo', lat_name='lat', lon_name='lon')
    m = write_latlon(tmp_path / 'Modern_topo.nc', lat, lon, zeros,
                     var='etopo1_topo', lat_name='lat', lon_name='lon')

    config = make_config('48r1', work_48r1)
    config.paleo = SimpleNamespace(
        experiment_id='TEST', subgrid_orography='lott_miller',
        fine_orography=synthetic_dem(tmp_path / 'dem.nc'),
        get_reconstruction_file=lambda key: p, get_modern_file=lambda key: m,
    )
    lsm, _, _ = _get_grib_field_by_code(work_48r1, 172)
    land = lsm >= 0.5
    n_before = count_messages(work_48r1)

    modify_paleo_subgrid_orography(config, None, {'land': land})

    assert count_messages(work_48r1) == n_before
    for code in SSO_CODES:
        values, _, _ = _get_grib_field_by_code(work_48r1, code)
        assert values is not None, code
        # 16-bit GRIB packing: anor spans pi, so zero comes back as -7.6e-6.
        step = (values.max() - values.min()) / 2 ** 16
        assert np.allclose(values[~land], 0.0, atol=step), code
    sdor, _, _ = _get_grib_field_by_code(work_48r1, PARAM_SDOR)
    assert sdor[land].max() > 0.0


def test_step15_none_leaves_the_file_alone(work_48r1):
    from ocp_tool.paleo_subgrid_oro import modify_paleo_subgrid_orography

    before = work_48r1.read_bytes()
    config = make_config('48r1', work_48r1)
    config.paleo = SimpleNamespace(experiment_id='TEST', subgrid_orography='none')
    assert modify_paleo_subgrid_orography(config, None, {}) is None
    assert work_48r1.read_bytes() == before


# ---------------------------------------------------------------------------
# calnoro's SERVICE output, either byte order
# ---------------------------------------------------------------------------
@pytest.mark.parametrize('bo', ['>', '<'])
def test_service_file_in_either_byte_order(tmp_path, bo):
    from ocp_tool.paleo_subgrid_oro import _read_service_file

    nlat, nlon = 4, 8
    data = np.arange(nlat * nlon, dtype=np.float32)
    header = (52, 0, 20000101, 0, nlon, nlat, 0, 0)
    path = tmp_path / f'sso_{"be" if bo == ">" else "le"}.srv'
    with open(path, 'wb') as f:
        for payload in (struct.pack(f'{bo}8i', *header),
                        struct.pack(f'{bo}{data.size}f', *data)):
            f.write(struct.pack(f'{bo}i', len(payload)))
            f.write(payload)
            f.write(struct.pack(f'{bo}i', len(payload)))
    fields = _read_service_file(path, nlat=nlat, nlon=nlon)
    np.testing.assert_array_equal(fields[52], data.reshape(nlat, nlon))

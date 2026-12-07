"""
Tests for step 15, the subgrid orography of a paleo run.

The Lott and Miller statistics themselves are validated against ECMWF's
climate files by tools/validate_subgrid_orography.py, which needs ETOPO1 and
takes a while. These tests cover what step 15 adds around them: the config
switch, the reconstruction entering as an anomaly rather than as the fine
orography, the sea mask, the fields landing under the right GRIB codes, and the
calnoro reader taking either byte order. They also cover the ice sheet
coupling's route in, an ice model surface on a projected grid, and the zonal
high-pass, whose sigma changes with latitude.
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
    projected_surface_delta, zonal_gaussian,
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
# projected_surface_delta
# ---------------------------------------------------------------------------
class TestProjectedSurfaceDelta:
    """A toy projection: 1 km per degree, y running opposite to latitude, as
    PISM's does. The grid spans 10W-10E and 60S-40S at 1 km, y descending."""

    x = np.arange(-10.0, 10.5, 1.0) * 1e3
    y = np.arange(60.0, 39.5, -1.0) * 1e3
    lat_max = -40.0

    @staticmethod
    def to_grid(lon, lat):
        return lon * 1e3, -lat * 1e3

    def dem(self, tmp_path, value):
        lat = np.arange(-90 + 0.125, 90, 0.25)
        lon = np.arange(-180 + 0.125, 180, 0.25)
        z = np.full((lat.size, lon.size), value)
        return FineOrography(write_latlon(tmp_path / 'dem.nc', lat, lon, z))

    def make(self, tmp_path, dem_value, surface, to_grid=None):
        return projected_surface_delta(self.x, self.y, surface,
                                       self.dem(tmp_path, dem_value),
                                       to_grid or self.to_grid, self.lat_max)

    def surface(self, value):
        return np.full((self.y.size, self.x.size), value, dtype=float)

    def test_matching_surface_gives_zero(self, tmp_path):
        d = self.make(tmp_path, 500.0, self.surface(500.0))
        lat, lon = np.arange(-70.0, -30.0, 0.7), np.arange(-20.0, 20.0, 0.7)
        np.testing.assert_allclose(d(lat, lon), 0.0, atol=1e-3)

    def test_raised_surface_only_inside_the_grid(self, tmp_path):
        d = self.make(tmp_path, 500.0, self.surface(800.0))
        out = d(np.array([-50.2, -50.2, 20.0]), np.array([0.3, 40.0]))
        assert out[0, 0] == pytest.approx(300.0, abs=1e-3)
        assert out[1, 1] == 0.0        # east of the grid
        assert np.all(out[2] == 0.0)   # north of the grid

    def test_follows_the_grid_coordinates(self, tmp_path):
        """A surface linear in the grid's own y comes back at the right latitude,
        whatever the axis order."""
        surface = np.repeat(self.y[:, None] / 1e3, self.x.size, axis=1)
        d = self.make(tmp_path, 0.0, surface)
        out = d(np.array([-55.0, -45.25]), np.array([-3.0, 4.6]))
        np.testing.assert_allclose(out, [[55.0, 55.0], [45.25, 45.25]], atol=1e-3)

    def test_sea_level_on_both_sides(self, tmp_path):
        """Bathymetry and a surface below sea level or missing count as 0."""
        surface = self.surface(-100.0)
        surface[::2] = np.nan
        d = self.make(tmp_path, -2000.0, surface)
        lat, lon = np.arange(-60.0, -40.0, 0.5), np.arange(-10.0, 10.0, 0.5)
        assert np.all(d(lat, lon) == 0.0)

    def test_rows_north_of_the_domain_are_not_transformed(self, tmp_path):
        seen = []

        def to_grid(lon, lat):
            seen.append(np.max(lat))
            return self.to_grid(lon, lat)

        d = self.make(tmp_path, 0.0, self.surface(10.0), to_grid=to_grid)
        assert max(seen) <= self.lat_max + 0.5 + 0.25
        seen.clear()
        d(np.array([-50.0, -39.6, -39.4, 30.0]), np.array([0.0]))
        assert max(seen) <= self.lat_max + 0.5

    def test_shape_mismatch_raises(self, tmp_path):
        with pytest.raises(ValueError, match='surface has shape'):
            self.make(tmp_path, 0.0, self.surface(0.0).T[:, :-1])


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
class TestZonalHighpass:
    """The zonal high-pass needs its own sigma in every row."""

    def test_matches_a_periodic_gaussian_per_row(self):
        from scipy.ndimage import gaussian_filter1d
        rng = np.random.default_rng(1)
        field = rng.standard_normal((5, 360))
        # From about two grid points up a sampled kernel is the same filter;
        # the high-pass itself uses tens of points even at the equator.
        sigma = np.array([2.0, 5.0, 11.0, 23.0, 60.0])
        out = zonal_gaussian(field, sigma)
        for row, s in zip(range(5), sigma):
            ref = gaussian_filter1d(field[row], s, mode='wrap', truncate=12.0)
            np.testing.assert_allclose(out[row], ref, atol=1e-8)

    def test_very_large_sigma_gives_the_row_mean(self):
        field = np.arange(40, dtype=float).reshape(2, 20)
        out = zonal_gaussian(field, np.array([1e6, 1e6]))
        np.testing.assert_allclose(out, np.broadcast_to(field.mean(axis=1, keepdims=True), field.shape))

    def test_no_meridional_structure_from_the_filter(self, tmp_path):
        # Orography that varies only with longitude has no meridional gradient,
        # so it has no anisotropy to find. With one sigma per band of rows the
        # smoothed field stepped at the band edges, and isor came out about
        # 0.65 in every southern row; per row it stays small.
        step = 0.25
        lat = np.arange(-90 + step / 2, 90, step)
        lon = np.arange(-180 + step / 2, 180, step)
        z = 1000 + 300 * np.sin(4 * np.radians(np.meshgrid(lon, lat)[0]))
        fine = FineOrography(write_latlon(tmp_path / 'dem.nc', lat, lon, z))
        grid = small_grid(64, 128)
        isor = compute_sso(fine, grid)['isor'].reshape(64, 128).max(axis=1)
        south = (grid.row_lat < -30) & (grid.row_lat > -85)
        assert np.median(isor[south]) < 0.3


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

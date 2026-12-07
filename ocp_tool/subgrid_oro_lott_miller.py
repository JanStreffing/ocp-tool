"""
Subgrid-scale orography for OpenIFS, computed the way OpenIFS expects it.

OpenIFS carries four subgrid orography fields, all gridpoint on the reduced
Gaussian grid, all consumed by the Lott and Miller (1997) gravity-wave drag:

    sdor  160  standard deviation of the orography inside the grid box   [m]
    isor  161  anisotropy of the subgrid orography                       [0-1]
    anor  162  angle of the principal axis, from east                    [rad]
    slor  163  slope of the subgrid orography                            [-]

ECMWF build them to represent scales between 5 km and the grid length, in three
steps (IFS orographic drag documentation, and Elvidge et al., ECMWF Tech Memo
893):

1. the 30 arc-second source is averaged to 2'30", about 5 km, because scales
   below that belong to TOFD and the effective roughness scheme, not here;
2. the grid-scale orography is subtracted from it, leaving a band-passed
   residual that carries only 5 km to grid length;
3. the statistics are accumulated from that residual, not from the orography
   relative to its box mean.

Skipping step 2 leaves the near-grid-scale ramp across each box inside the
gradient tensor. That barely moves the standard deviation or the slope but it
wrecks the anisotropy, which is a ratio of the tensor's eigenvalues and so is
ruined by a term common to both.

The statistics are the gradient correlation tensor of the residual

    K = 1/2 (<hx^2> + <hy^2>)     L = 1/2 (<hx^2> - <hy^2>)     M = <hx hy>

and then

    slor = sqrt(K + sqrt(L^2 + M^2))
    isor = sqrt((K - sqrt(L^2+M^2)) / (K + sqrt(L^2+M^2)))
    anor = 1/2 atan2(M, L)

There are now two ways to produce these fields in ocp-tool, and the difference
between them is the method, not the use case:

  paleo_subgrid_oro.py      shells out to calnoro, for ECHAM
  subgrid_oro_lott_miller.py  this one, Lott and Miller, for OpenIFS

Step 15 of a paleo run picks between them with ``paleo.subgrid_orography``;
paleo_subgrid_oro.py is the entry point for both.

calnoro implements a different definition and cannot serve OpenIFS. Fed
ECMWF's own 9 km orography it returns a global mean sdor of 43.3 against
ECMWF's 60.4, with a point-by-point RMS difference of 74.8 against a field mean
of 60.4. The gap is definitional, not resolution: moving its input from ECHAM5
T511 (26 km, 2007) to ECMWF TCO1279 (9 km) closed only about 9% of it. The
calnoro path is correct for ECHAM and is left alone.

Validation target is what ECMWF ships beside the model, for example
``climate.v020/95_4/{stdgwd,isogwd,anggwd,slogwd}``, which is where the fields
in a stock ICMGG come from.
"""

from __future__ import annotations

import os
from dataclasses import dataclass
from pathlib import Path
from typing import Callable, Dict, Optional, Tuple

import numpy as np

# Earth radius used by the IFS (YOMCST RA).
RA = 6371229.0

# GRIB paramIds of the four fields this module produces.
PARAM_SDOR = 160
PARAM_ISOR = 161
PARAM_ANOR = 162
PARAM_SLOR = 163

# Name each field is known by in the ECMWF climate file set, for validation.
CLIMATE_FILES = {
    PARAM_SDOR: "stdgwd",
    PARAM_ISOR: "isogwd",
    PARAM_ANOR: "anggwd",
    PARAM_SLOR: "slogwd",
}


# ---------------------------------------------------------------------------
# Target grid
# ---------------------------------------------------------------------------
@dataclass
class ReducedGaussian:
    """Row structure of a reduced Gaussian grid, read from a GRIB message.

    Reading it from the file rather than deriving it from N keeps this correct
    for octahedral grids, where the row lengths are not the classic table.
    """

    pl: np.ndarray        # points in each latitude row
    row_lat: np.ndarray   # latitude of each row, north to south
    start: np.ndarray     # index of the first point of each row
    size: int             # total number of points

    @property
    def nrows(self) -> int:
        return int(self.pl.size)


def read_target_grid(grib_file: Path) -> ReducedGaussian:
    """Read the reduced Gaussian row structure from the first GRIB message."""
    import eccodes as ec

    with open(grib_file, "rb") as f:
        gid = ec.codes_grib_new_from_file(f)
        if gid is None:
            raise ValueError(f"No GRIB message in {grib_file}")
        try:
            grid_type = ec.codes_get(gid, "gridType")
            if grid_type != "reduced_gg":
                raise ValueError(
                    f"{grib_file} is a {grid_type} grid; the subgrid orography "
                    "fields are gridpoint and this needs a reduced_gg message"
                )
            pl = np.asarray(ec.codes_get_array(gid, "pl"), dtype=np.int64)
            lats = np.asarray(ec.codes_get_array(gid, "latitudes"), dtype=float)
        finally:
            ec.codes_release(gid)

    start = np.concatenate([[0], np.cumsum(pl)[:-1]])
    return ReducedGaussian(pl=pl, row_lat=lats[start], start=start,
                           size=int(pl.sum()))


# ---------------------------------------------------------------------------
# Fine orography
# ---------------------------------------------------------------------------
@dataclass
class FineOrography:
    """A global orography on a regular latitude/longitude grid.

    ETOPO1 is the intended source (``ETOPO1_*_gmt4.grd``, 21600x10800, cell
    registered, 1 arc-minute). Use the **Ice** surface version, not Bed: the Bed
    version carries bedrock under Greenland and Antarctica, which is wrong for
    an atmospheric orography anywhere PISM does not supply the surface itself.
    """

    path: Path
    variable: str = "z"
    lat_name: str = "y"
    lon_name: str = "x"
    band_rows: int = 600

    def open(self):
        import netCDF4 as nc

        ds = nc.Dataset(self.path)
        lat = np.asarray(ds[self.lat_name][:], dtype=float)
        lon = np.asarray(ds[self.lon_name][:], dtype=float)
        if lat[1] < lat[0]:
            raise ValueError(
                f"{self.path} stores latitude descending; this reader assumes "
                "ascending (ETOPO1 gmt4 does)"
            )
        return ds, lat, lon


# A delta is called with (lat_band, lon) and returns metres to add to the fine
# orography on that band. This is how an ice sheet enters: the fine texture of
# the DEM is kept and only the ice surface change is added, so the 1-2 km
# variance that the DEM resolves and the ice model does not is not destroyed.
DeltaFn = Callable[[np.ndarray, np.ndarray], np.ndarray]


def anomaly_delta(lat: np.ndarray, lon: np.ndarray,
                  anomaly: np.ndarray) -> DeltaFn:
    """Turn an orography anomaly on a regular lat/lon grid into a delta.

    This is the paleo path: the fine orography stays the modern DEM and the
    reconstruction enters only as its difference from the modern reference
    (PlioMIP's PRISM4 minus its Modern_std, both at 1 degree). Upsampling the
    reconstruction itself instead gives a field with nothing below its own
    1 degree spacing, so the statistics measure the edges of its cells: at
    TCO95 the anisotropy then correlates at 0.04 with the stock field and most
    angles lie along the grid axes.

    The anomaly is interpolated bilinearly, wrapping in longitude and held
    constant beyond the outermost latitude rows. Any longitude convention is
    accepted.
    """
    lat = np.asarray(lat, dtype=float)
    lon = np.asarray(lon, dtype=float)
    a = np.asarray(anomaly, dtype=float)
    if a.shape != (lat.size, lon.size):
        raise ValueError(f"anomaly has shape {a.shape}, coordinates give "
                         f"{(lat.size, lon.size)}")
    if not np.isfinite(a).all():
        raise ValueError("anomaly contains non-finite values")

    order = np.argsort(lat)
    lat, a = lat[order], a[order]
    lon = (lon + 180.0) % 360.0 - 180.0
    order = np.argsort(lon)
    lon, a = lon[order], a[:, order]
    lon = np.concatenate([lon[-1:] - 360.0, lon, lon[:1] + 360.0])
    a = np.concatenate([a[:, -1:], a, a[:, :1]], axis=1)

    def weights(src, tgt):
        i = np.clip(np.searchsorted(src, tgt) - 1, 0, src.size - 2)
        w = np.clip((tgt - src[i]) / (src[i + 1] - src[i]), 0.0, 1.0)
        return i, w

    def delta(flat: np.ndarray, flon: np.ndarray) -> np.ndarray:
        i, w = weights(lat, np.asarray(flat, dtype=float))
        rows = (a[i] * (1 - w)[:, None] + a[i + 1] * w[:, None]).astype(np.float32)
        j, v = weights(lon, (np.asarray(flon, dtype=float) + 180.0) % 360.0 - 180.0)
        v = v.astype(np.float32)
        return rows[:, j] * (1 - v) + rows[:, j + 1] * v

    return delta


def projected_surface_delta(
    x: np.ndarray,
    y: np.ndarray,
    surface: np.ndarray,
    fine: FineOrography,
    to_grid: Callable[[np.ndarray, np.ndarray], Tuple[np.ndarray, np.ndarray]],
    lat_max: float,
    prefilter_arcmin: float = 3.0,
    verbose: bool = False,
) -> DeltaFn:
    """Turn a surface on a regular projected grid into a delta.

    This is the ice sheet path, for a model such as PISM on a polar
    stereographic grid. Unlike :func:`anomaly_delta` the caller has no modern
    reference on its own grid, so the reference is built here from ``fine``
    itself: the DEM as :func:`compute_sso` sees it, clipped at sea level and
    block-averaged to the same ``prefilter_arcmin``, then averaged into the
    grid cells that hold its points. Both sides of

        D = max(surface, 0) - reference

    are then surfaces at the grid's resolution, and the bilinear D added back
    carries nothing finer than the grid. D is zero in cells no DEM point falls
    into, and outside the grid; non-finite surface values count as sea level.

    ``surface`` is on the (y, x) grid of the 1-D axes ``x`` and ``y``, which
    must be evenly spaced, in either order. ``to_grid(lon, lat)`` maps
    longitude and latitude arrays to the grid's own (x, y), including any sign
    convention the grid has. ``lat_max`` is the northernmost latitude of the
    grid; fine rows more than half a degree north of it are neither read nor
    transformed, so the domain is taken to lie in the south.
    """
    from scipy.interpolate import RegularGridInterpolator

    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    surface = np.asarray(surface, dtype=float)
    if surface.shape != (y.size, x.size):
        raise ValueError(f"surface has shape {surface.shape}, axes give "
                         f"{(y.size, x.size)}")
    lat_hi = float(lat_max) + 0.5

    # The fine rows the grid reaches, prefiltered as compute_sso does.
    ds, flat, flon = fine.open()
    try:
        src_arcmin = 360.0 * 60.0 / len(flon)
        blk = max(int(round(prefilter_arcmin / src_arcmin)), 1)
        ny2 = (len(flat) // blk) * blk
        nx2 = (len(flon) // blk) * blk
        nrow = int(np.searchsorted(flat[:ny2], lat_hi))
        nrow = min(((nrow + blk - 1) // blk) * blk, ny2)
        h = np.asarray(ds[fine.variable][:nrow, :nx2], dtype=np.float32)
    finally:
        ds.close()
    h = np.maximum(h, 0.0)
    h = h.reshape(nrow // blk, blk, nx2 // blk, blk).mean(axis=(1, 3))
    blat = flat[:nrow].reshape(-1, blk).mean(axis=1)
    blon = flon[:nx2].reshape(-1, blk).mean(axis=1)

    # Each prefiltered point into the grid cell holding it.
    gx, gy = to_grid(*np.meshgrid(blon, blat))
    dx, dy = x[1] - x[0], y[1] - y[0]
    i = np.rint((gx - x[0]) / dx).astype(np.int64)
    j = np.rint((gy - y[0]) / dy).astype(np.int64)
    inside = (i >= 0) & (i < x.size) & (j >= 0) & (j < y.size)
    cell = j[inside] * x.size + i[inside]
    count = np.bincount(cell, minlength=x.size * y.size).reshape(y.size, x.size)
    total = np.bincount(cell, weights=h[inside].astype(np.float64),
                        minlength=x.size * y.size).reshape(y.size, x.size)

    top = np.maximum(np.where(np.isfinite(surface), surface, 0.0), 0.0)
    D = np.where(count > 0, top - total / np.maximum(count, 1), 0.0)
    if verbose:
        seen = count > 0
        print(f"  surface minus DEM at grid resolution: mean "
              f"{D[seen].mean() if seen.any() else 0.0:.1f} m, RMS "
              f"{np.sqrt((D[seen] ** 2).mean()) if seen.any() else 0.0:.1f} m, "
              f"range [{D.min():.0f}, {D.max():.0f}] m, over {int(seen.sum())} cells")

    # Ascending axes for the interpolator.
    ox, oy = np.argsort(x), np.argsort(y)
    interp = RegularGridInterpolator((y[oy], x[ox]), D[np.ix_(oy, ox)],
                                     bounds_error=False, fill_value=0.0)

    def delta(flat: np.ndarray, flon: np.ndarray) -> np.ndarray:
        out = np.zeros((flat.size, flon.size), dtype=np.float32)
        rows = np.nonzero(flat <= lat_hi)[0]
        if rows.size:
            gx, gy = to_grid(*np.meshgrid(flon, flat[rows]))
            out[rows] = interp((gy, gx)).astype(np.float32)
        return out

    return delta


# ---------------------------------------------------------------------------
# The computation
# ---------------------------------------------------------------------------
def interpolate_to_fine(values: np.ndarray, grid: ReducedGaussian,
                        flat: np.ndarray, flon: np.ndarray) -> np.ndarray:
    """Bilinearly interpolate a reduced Gaussian field onto a regular lat/lon grid.

    Bilinear and not nearest: a piecewise-constant grid-scale orography would put
    a cliff at every box edge, and those cliffs would then dominate the very
    gradient statistics this is subtracted from.
    """
    rl = grid.row_lat                      # north to south
    jj = np.clip(np.searchsorted(-rl, -flat), 1, grid.nrows - 1)
    j0, j1 = jj - 1, jj
    wlat = (rl[j0] - flat) / (rl[j0] - rl[j1])
    wlat = np.clip(wlat, 0.0, 1.0)

    def row_interp(j):
        step = (360.0 / grid.pl[j])[:, None]
        x = (flon[None, :] % 360.0) / step
        i0 = np.floor(x).astype(np.int64) % grid.pl[j][:, None]
        i1 = (i0 + 1) % grid.pl[j][:, None]
        w = x - np.floor(x)
        base = grid.start[j][:, None]
        return values[base + i0] * (1 - w) + values[base + i1] * w

    return row_interp(j0) * (1 - wlat)[:, None] + row_interp(j1) * wlat[:, None]


def zonal_gaussian(field: np.ndarray, sigma: np.ndarray) -> np.ndarray:
    """Periodic Gaussian smoothing along each row, with a sigma per row.

    ``field`` is (rows, nlon) on a regular longitude axis and ``sigma`` holds
    one standard deviation per row, in grid points. The filter is applied in
    Fourier space, so it is exact for any sigma, including the very large
    ones of the polar rows, and costs the same for every row.
    """
    field = np.asarray(field)
    sigma = np.asarray(sigma, dtype=float).reshape(-1, 1)
    nx = field.shape[1]
    k = np.fft.rfftfreq(nx)[None, :]
    spec = np.fft.rfft(field, axis=1)
    spec *= np.exp(-0.5 * (2.0 * np.pi * k * sigma) ** 2)
    return np.fft.irfft(spec, n=nx, axis=1).astype(field.dtype)


def compute_sso(
    fine: FineOrography,
    grid: ReducedGaussian,
    delta: Optional[DeltaFn] = None,
    sea_level_clip: bool = True,
    remove_mean_slope: bool = False,
    gradient_stencil: int = 1,
    prefilter_arcmin: float = 3.0,
    highpass_km: Optional[float] = None,   # None means 1.5 * grid spacing
    grid_scale_orography: Optional[np.ndarray] = None,
    land_fraction: Optional[np.ndarray] = None,
    land_threshold: float = 0.5,
    verbose: bool = False,
) -> Dict[str, np.ndarray]:
    """Accumulate the Lott and Miller statistics onto ``grid``.

    Returns a dict with ``mean``, ``sdor``, ``isor``, ``anor``, ``slor`` and the
    per-box fine-point count ``n``.

    The fine grid is streamed in latitude bands, so the memory cost is the band
    and not the DEM: ETOPO1 at the default band size is about 100 MB rather than
    1.8 GB.

    ``sdor`` is the spread of the prefiltered orography about its box mean.
    ``slor``, ``isor`` and ``anor`` come from the band-passed residual: taking
    ``sdor`` from the residual too costs accuracy, ratio 0.68 against 0.78,
    for a correlation gain of 0.02.

    ``prefilter_arcmin`` is a physical choice and not a free parameter: at
    TCO319 refining it from 3' to 1' takes the slope ratio from 0.93 to 1.73,
    because scales below about 5 km belong to TOFD rather than here.

    Behaviour across resolution, TCO79 to TCO319, against climate.v020:
    sdor holds at 0.76-0.80 and slor at 0.91-0.93, both with correlations near
    0.85 and 0.90. isor is flat at 0.52 for TCO79 and TCO95 and then falls to
    0.39 by TCO319, for reasons not understood; it is not sample starvation,
    since nine times the fine points per box does not move it.
    """
    ds, flat, flon = fine.open()
    try:
        ny, nx = len(flat), len(flon)
        src_arcmin = 360.0 * 60.0 / nx
        blk = max(int(round(prefilter_arcmin / src_arcmin)), 1)
        if verbose:
            print(f"    source {src_arcmin:.2f}', prefilter block {blk} "
                  f"({blk * src_arcmin:.2f}')")
        # Step 1: average the source to about 5 km. Trim to a whole number of
        # blocks rather than padding, so no block is a partial average.
        ny2, nx2 = (ny // blk) * blk, (nx // blk) * blk
        h = np.asarray(ds[fine.variable][:ny2, :nx2], dtype=np.float32)
    finally:
        ds.close()

    if sea_level_clip:
        # The IFS orography is zero over sea, not bathymetry.
        h = np.maximum(h, 0.0)
    flat = flat[:ny2].reshape(-1, blk).mean(axis=1)
    flon = flon[:nx2].reshape(-1, blk).mean(axis=1)
    h = h.reshape(ny2 // blk, blk, nx2 // blk, blk).mean(axis=(1, 3))
    ny, nx = h.shape

    # The block average above makes the cell about 5 km north to south, but a
    # regular lat/lon cell shrinks as cos(lat) east to west: 5.5 km at the
    # equator is 1 km at 80S. Left alone that samples the gradient tensor far
    # more finely in longitude than in latitude, biasing the anisotropy toward
    # zonal structure in a pattern organised radially about the pole. It shows
    # as radial spokes in isor over Antarctica, which is precisely where an ice
    # sheet coupling needs the field. So bring the zonal resolution back to the
    # meridional one, per row.
    from scipy.ndimage import uniform_filter1d

    dy_km = 180.0 / ny * 111.0
    dx_km = 360.0 / nx * 111.0 * np.cos(np.radians(flat))
    zonal_width = np.clip(
        np.round(dy_km / np.maximum(dx_km, 1e-9)).astype(int), 1, max(nx // 4, 1))
    for w in np.unique(zonal_width):
        if w > 1:
            rows_w = zonal_width == w
            h[rows_w] = uniform_filter1d(h[rows_w], int(w), axis=1, mode="wrap")
    if verbose:
        print(f"    zonal prefilter width 1 at the equator, "
              f"{zonal_width.max()} at the polar row")

    if delta is not None:
        h = h + delta(flat, flon).astype(np.float32)
        if sea_level_clip:
            # A negative delta takes land below sea level where the
            # reconstruction drowns it; it is sea again, so zero again.
            h = np.maximum(h, 0.0)

    # Box mean and standard deviation come from the prefiltered orography
    # itself: they describe the box, not the band-passed residual.
    rows = np.abs(grid.row_lat[None, :] - flat[:, None]).argmin(axis=1)
    cols = [np.floor((flon % 360.0) / (360.0 / grid.pl[r])).astype(np.int64)
            % grid.pl[r] for r in range(grid.nrows)]
    idx_of = lambda r: grid.start[r] + cols[r]

    # Weight by cos(lat): a regular lat/lon cell carries less area the further
    # poleward it is, so an unweighted box mean over-represents its poleward
    # edge. Small inside one box, but free to get right.
    wrow = np.cos(np.radians(flat)).clip(1e-9)

    acc = {k: np.zeros(grid.size) for k in
           ("n", "h", "h2", "gx", "gy", "gx2", "gy2", "gxy")}
    for k, r in enumerate(rows):
        idx = idx_of(r)
        acc["n"] += np.bincount(idx, weights=np.full(nx, wrow[k]),
                                minlength=grid.size)
        acc["h"] += np.bincount(idx, weights=h[k] * wrow[k], minlength=grid.size)
        acc["h2"] += np.bincount(idx, weights=h[k].astype(np.float64) ** 2 * wrow[k],
                                 minlength=grid.size)

    if (acc["n"] <= 0).any():
        raise RuntimeError(
            f"{int((acc['n'] == 0).sum())} of {grid.size} target boxes received "
            "no fine point. The prefiltered orography is too coarse for this "
            "target grid; lower prefilter_arcmin."
        )
    n = acc["n"]
    mean = acc["h"] / n
    sdor = np.sqrt(np.maximum(acc["h2"] / n - mean ** 2, 0.0))

    # Step 2: band-pass, so the tensor sees only 5 km to grid length.
    #
    # Two ways to remove the large scales. The IFS uses a smoothed version of
    # the prefiltered source, which is what highpass_km does; subtracting the
    # grid-scale orography interpolated back onto the fine grid is the other
    # form given in the same description. The smoothed version wins on the
    # anisotropy, 0.51 against 0.45, because it has no box-edge structure of
    # its own for the gradient to pick up.
    if highpass_km is None:
        # The documentation calls this a "1-dx filter", so the cutoff is the
        # grid length and is derived, not fitted. Confirmed across a fourfold
        # resolution range: held at a fixed 150 km the slor ratio drifts from
        # 0.910 at TCO79 to 0.955 at TCO319, while scaled with the grid it
        # stays inside 0.911 to 0.927.
        highpass_km = 1.5 * (360.0 / int(grid.pl.max())) * 111.0
    if highpass_km > 0:
        from scipy.ndimage import gaussian_filter1d

        row_km = 180.0 / ny * 111.0
        sm = gaussian_filter1d(h, highpass_km / row_km, axis=0, mode="nearest")
        # Zonal spacing shrinks as cos(lat), so a single sigma in grid points
        # would smooth over far too short a distance near the poles, which is
        # exactly where the ice sheets are. Each row gets its own sigma. One
        # sigma per band of rows is not enough: near the pole cos(lat) changes
        # a lot inside a band, the smoothed field then steps at every band
        # edge, and the meridional gradient of that step shows as rings in
        # anor, isor and slor around the pole.
        coslat = np.maximum(np.cos(np.radians(flat)), 1e-3)
        sm = zonal_gaussian(sm, highpass_km / (360.0 / nx * 111.0 * coslat))
        resid = h - sm
    else:
        gso = mean if grid_scale_orography is None else np.asarray(
            grid_scale_orography, dtype=float)
        resid = h - interpolate_to_fine(gso, grid, flat, flon).astype(np.float32)

    # Step 3: the gradient correlation tensor of the residual.
    st = max(int(gradient_stencil), 1)
    dlon = np.radians(360.0 / nx)
    dy = RA * np.radians(180.0 / ny)
    dx = (RA * np.cos(np.radians(flat))[:, None] * dlon).clip(1.0)

    # Same reason as the zonal prefilter: the zonal difference has to span the
    # same physical distance as the meridional one, or the tensor is measuring
    # two different scales in the two directions and the anisotropy is an
    # artefact of the grid.
    gx = np.empty_like(resid)
    for w in np.unique(zonal_width):
        rows_w = zonal_width == w
        sx = max(int(w) * st, 1)
        block = resid[rows_w]
        gx[rows_w] = ((np.roll(block, -sx, axis=1) - np.roll(block, sx, axis=1))
                      / (2.0 * sx * dx[rows_w]))
    gy = np.empty_like(resid)
    gy[st:-st] = (resid[2 * st:] - resid[:-2 * st]) / (2.0 * st * dy)
    gy[:st], gy[-st:] = gy[st], gy[-st - 1]

    for k, r in enumerate(rows):
        idx = idx_of(r)
        acc["gx"] += np.bincount(idx, weights=gx[k] * wrow[k], minlength=grid.size)
        acc["gy"] += np.bincount(idx, weights=gy[k] * wrow[k], minlength=grid.size)
        acc["gx2"] += np.bincount(idx, weights=gx[k].astype(np.float64) ** 2 * wrow[k],
                                  minlength=grid.size)
        acc["gy2"] += np.bincount(idx, weights=gy[k].astype(np.float64) ** 2 * wrow[k],
                                  minlength=grid.size)
        acc["gxy"] += np.bincount(idx,
                                  weights=(gx[k] * gy[k]).astype(np.float64) * wrow[k],
                                  minlength=grid.size)

    gx2, gy2, gxy = acc["gx2"] / n, acc["gy2"] / n, acc["gxy"] / n
    if remove_mean_slope:
        gxm, gym = acc["gx"] / n, acc["gy"] / n
        gx2 = gx2 - gxm ** 2
        gy2 = gy2 - gym ** 2
        gxy = gxy - gxm * gym
    K = 0.5 * (gx2 + gy2)
    L = 0.5 * (gx2 - gy2)
    M = gxy
    R = np.sqrt(L ** 2 + M ** 2)

    slor = np.sqrt(np.maximum(K + R, 0.0))
    with np.errstate(invalid="ignore", divide="ignore"):
        ratio = np.where(K + R > 0.0, (K - R) / (K + R), 0.0)
    isor = np.sqrt(np.clip(ratio, 0.0, 1.0))
    anor = 0.5 * np.arctan2(M, L)

    if land_fraction is not None:
        # These fields are defined over land, and ECMWF ship them zeroed
        # everywhere else: all 28782 sea cells of climate.v020/95_4 are exactly
        # zero in all four. Without this, a cell holding a scrap of coast or an
        # island carries a full-scale anisotropy on a sub-metre standard
        # deviation, because isor is a ratio of the tensor's eigenvalues and so
        # is scale free. On ETOPO1 that is 4446 sea cells with isor above 0.3,
        # half of them with sdor below one metre. sdor and slor are polluted in
        # the same places but at metres and 1e-7, so only the normalised field
        # shows it.
        sea = np.asarray(land_fraction, dtype=float) < land_threshold
        for field in (sdor, isor, anor, slor):
            field[sea] = 0.0

    return {"mean": mean, "sdor": sdor, "isor": isor, "anor": anor,
            "slor": slor, "n": n}


# ---------------------------------------------------------------------------
# Validation against what ECMWF ships
# ---------------------------------------------------------------------------
def read_climate_field(climate_dir: Path, param: int) -> np.ndarray:
    """Read one ECMWF climate field, e.g. ``climate.v020/95_4/stdgwd``."""
    import eccodes as ec

    path = Path(climate_dir) / CLIMATE_FILES[param]
    with open(path, "rb") as f:
        gid = ec.codes_grib_new_from_file(f)
        if gid is None:
            raise ValueError(f"No GRIB message in {path}")
        try:
            return np.asarray(ec.codes_get_values(gid), dtype=float)
        finally:
            ec.codes_release(gid)


def validate(
    computed: Dict[str, np.ndarray],
    climate_dir: Path,
    land_mask: Optional[np.ndarray] = None,
) -> Dict[str, Dict[str, float]]:
    """Compare computed fields against the ECMWF climate set.

    Reports the mean ratio, the correlation and the least-squares slope over
    the cells selected by ``land_mask``. Correlation is the number that matters:
    a ratio away from one is a calibration question, a low correlation means the
    formulation is wrong.
    """
    names = {PARAM_SDOR: "sdor", PARAM_ISOR: "isor",
             PARAM_ANOR: "anor", PARAM_SLOR: "slor"}
    if land_mask is None:
        land_mask = np.ones(computed["sdor"].size, dtype=bool)

    report = {}
    for param, key in names.items():
        mine = computed[key][land_mask]
        ref = read_climate_field(climate_dir, param)[land_mask]
        ok = np.isfinite(mine) & np.isfinite(ref)
        if param != PARAM_ANOR:
            # anor is a circular angle on (-pi/2, pi/2]; a ratio or a linear
            # correlation of it is not meaningful, so only its spread is shown.
            ok &= ref > 0
        mine, ref = mine[ok], ref[ok]
        entry = {"n": int(ok.sum()),
                 "mean_mine": float(mine.mean()),
                 "mean_ref": float(ref.mean())}
        if param != PARAM_ANOR:
            entry["ratio"] = float(mine.mean() / ref.mean())
            entry["corr"] = float(np.corrcoef(mine, ref)[0, 1])
            entry["slope"] = float(np.sum(mine * ref) / np.sum(ref * ref))
        report[key] = entry
    return report


def format_report(report: Dict[str, Dict[str, float]]) -> str:
    lines = [f"{'field':6s} {'mine':>10s} {'ECMWF':>10s} {'ratio':>7s} "
             f"{'corr':>7s} {'slope':>7s}  cells"]
    for key, e in report.items():
        if "corr" in e:
            lines.append(f"{key:6s} {e['mean_mine']:10.5g} {e['mean_ref']:10.5g} "
                         f"{e['ratio']:7.3f} {e['corr']:7.3f} {e['slope']:7.3f}  "
                         f"{e['n']}")
        else:
            lines.append(f"{key:6s} {e['mean_mine']:10.5g} {e['mean_ref']:10.5g} "
                         f"{'-':>7s} {'-':>7s} {'-':>7s}  {e['n']}  (circular)")
    return "\n".join(lines)

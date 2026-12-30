"""Interpolate time-varying Arctic fields on a rectilinear periodic grid."""
from itertools import product

import numpy as np


def _axis(values, name):
    arr = np.asarray(values, dtype=np.float64)
    if arr.ndim != 1 or arr.size < 2 or not np.all(np.isfinite(arr)) or not np.all(np.diff(arr) > 0):
        raise ValueError(f"{name} must contain at least two strictly increasing finite coordinates")
    return arr


def _bracket(axis, query):
    upper = np.clip(np.searchsorted(axis, query, side="right"), 1, len(axis) - 1)
    lower = upper - 1
    width = axis[upper] - axis[lower]
    f = (query - axis[lower]) / width
    return lower, upper, f, width


def _trig(degree):
    rad = np.deg2rad(degree)
    return np.sin(rad), np.cos(rad)


class WindField:
    """Grid of east/north 10 m winds (m/s) and SIC (unit fraction).

    Coordinates are seconds since the Unix epoch in UTC, latitude in degrees
    north, and a full periodic longitude axis in degrees east. Every quantity
    array is indexed (time, latitude, longitude). Longitude fixes the local
    east/north basis even at exactly 90°; no special pole values are imputed.
    Use explicit cadence_s if the archive does not contain a complete interval;
    otherwise the shortest timestamp separation is used as the nominal cadence.
    """

    def __init__(self, time_s, lat, lon, u10, v10, sic, *, cadence_s=None):
        self.time_s = _axis(time_s, "time_s")
        self.lat = _axis(lat, "lat")
        self.lon = _axis(lon, "lon")
        if self.lat[0] < -90 or self.lat[-1] > 90 or self.lon[0] < 0 or self.lon[-1] >= 360:
            raise ValueError("latitude must be in [-90,90] and longitude in [0,360)")
        shape = (len(self.time_s), len(self.lat), len(self.lon))
        for name, values in (("u10", u10), ("v10", v10), ("sic", sic)):
            arr = np.asarray(values)
            if arr.shape != shape or arr.dtype.kind != "f":
                raise ValueError(f"{name} must be a floating point array of shape {shape}")
            setattr(self, name, arr)
        if cadence_s is None:
            cadence_s = np.min(np.diff(self.time_s))
        cadence = np.asarray(cadence_s, dtype=float)
        if cadence.ndim != 0 or not np.isfinite(cadence) or cadence <= 0:
            raise ValueError("cadence_s must be a positive finite scalar")
        self.cadence_s = float(cadence)
        self._lon_closed = np.r_[self.lon, self.lon[0] + 360]
        self._slat, self._clat = _trig(self.lat)
        self._slon, self._clon = _trig(self.lon)

    @classmethod
    def from_npz(cls, path):
        """Read a trusted study archive; object arrays are not permitted."""
        with np.load(path, allow_pickle=False) as grid:
            cadence = grid["cadence_s"] if "cadence_s" in grid.files else None
            return cls(grid["time_s"], grid["lat"], grid["lon"], grid["u10"], grid["v10"],
                       grid["sic"], cadence_s=cadence)

    def _stencil(self, t_s, lat, lon):
        t, p, l = np.broadcast_arrays(*(np.asarray(x, dtype=float) for x in (t_s, lat, lon)))
        valid = (np.isfinite(t) & np.isfinite(p) & np.isfinite(l)
                 & (t >= self.time_s[0]) & (t <= self.time_s[-1])
                 & (p >= self.lat[0]) & (p <= self.lat[-1]))
        t = np.where(valid, t, self.time_s[0])
        p = np.where(valid, p, self.lat[0])
        l = self.lon[0] + np.remainder(np.where(valid, l, self.lon[0]) - self.lon[0], 360.0)
        t0, t1, ft, dt = _bracket(self.time_s, t)
        # Exact endpoints need no data from the other side of a gap.
        valid &= (dt <= self.cadence_s) | (ft == 0.0) | (ft == 1.0)
        p0, p1, fp, _ = _bracket(self.lat, p)
        l0, l1, fl, _ = _bracket(self._lon_closed, l)
        l1 %= len(self.lon)
        axes = ((t0, t1, ft), (p0, p1, fp), (l0, l1, fl))
        return p, l, valid, axes

    @staticmethod
    def _corners(axes):
        for switches in product((0, 1), repeat=3):
            t, p, l = (axis[side] for axis, side in zip(axes, switches))
            wt, wp, wl = (axis[2] if side else 1.0 - axis[2] for axis, side in zip(axes, switches))
            yield t, p, l, wt * wp * wl

    def sample(self, t_s, lat, lon):
        """Return EN wind shaped ``broadcast(t_s, lat, lon).shape + (2,)``.

        Interpolate Earth-centered Cartesian vectors from the eight supported
        grid corners first. Dotting with the query's two tangent unit vectors
        removes the radial component and resolves the result into east/north.
        Outside support or if any positively weighted wind corner is missing,
        both components are NaN.
        """
        lat, lon, valid, axes = self._stencil(t_s, lat, lon)
        x = np.zeros(lat.shape)
        y = np.zeros(lat.shape)
        z = np.zeros(lat.shape)
        for t, p, l, w in self._corners(axes):
            u, v = self.u10[t, p, l], self.v10[t, p, l]
            finite = np.isfinite(u) & np.isfinite(v)
            valid &= finite | (w == 0.0)
            u, v = np.where(finite, u, 0.0), np.where(finite, v, 0.0)
            sp, cp, sl, cl = self._slat[p], self._clat[p], self._slon[l], self._clon[l]
            vn = v * sp
            x += w * (-u * sl - vn * cl)
            y += w * (u * cl - vn * sl)
            z += w * v * cp
        sp, cp = _trig(lat)
        sl, cl = _trig(lon)
        east = -x * sl + y * cl
        north = -sp * (x * cl + y * sl) + z * cp
        return np.where(valid[..., None], np.stack((east, north), axis=-1), np.nan)

    def concentration(self, t_s, lat, lon):
        """Return SIC on the broadcast shape; zero is data, not missing.

        Linear scalar interpolation requires all positively weighted corners
        to be valid fractions. Do not fill or renormalize across masked cells.
        """
        lat, _, valid, axes = self._stencil(t_s, lat, lon)
        sic = np.zeros(lat.shape)
        for t, p, l, w in self._corners(axes):
            value = self.sic[t, p, l]
            supported = (value >= 0.0) & (value <= 1.0)
            valid &= supported | (w == 0.0)
            sic += w * np.where(supported, value, 0.0)
        return np.where(valid, np.clip(sic, 0.0, 1.0), np.nan)

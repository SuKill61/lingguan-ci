import json
import numpy as np

R_EARTH = 6371008.8
ARCSEC = 1.0 / 3600.0


class Grid:
    """北向朝上的经纬度栅格，west/north 为左上角点，step 为度。"""

    def __init__(self, west, north, step, nrow, ncol):
        self.west = float(west)
        self.north = float(north)
        self.step = float(step)
        self.nrow = int(nrow)
        self.ncol = int(ncol)

    @property
    def shape(self):
        return self.nrow, self.ncol

    @property
    def size(self):
        return self.nrow * self.ncol

    @property
    def lats(self):
        return self.north - (np.arange(self.nrow) + 0.5) * self.step

    @property
    def lons(self):
        return self.west + (np.arange(self.ncol) + 0.5) * self.step

    def dy(self):
        return np.deg2rad(self.step) * R_EARTH

    def dx(self):
        # 东西向像元宽度随纬度变化，按行给出
        return np.deg2rad(self.step) * R_EARTH * np.cos(np.deg2rad(self.lats))

    def cell_area(self):
        return (self.dx() * self.dy())[:, None] * np.ones((1, self.ncol))

    def rowcol(self, lon, lat):
        c = (np.asarray(lon, float) - self.west) / self.step - 0.5
        r = (self.north - np.asarray(lat, float)) / self.step - 0.5
        return r, c

    def cell(self, lon, lat):
        r, c = self.rowcol(lon, lat)
        r = np.clip(np.rint(r).astype(int), 0, self.nrow - 1)
        c = np.clip(np.rint(c).astype(int), 0, self.ncol - 1)
        return r, c

    def inside(self, lon, lat):
        r, c = self.rowcol(lon, lat)
        return (r > -0.5) & (r < self.nrow - 0.5) & (c > -0.5) & (c < self.ncol - 0.5)

    def index(self, lon, lat):
        r, c = self.cell(lon, lat)
        return r * self.ncol + c

    def lonlat(self, r, c):
        lon = self.west + (np.asarray(c) + 0.5) * self.step
        lat = self.north - (np.asarray(r) + 0.5) * self.step
        return lon, lat

    def to_json(self):
        return json.dumps(dict(west=self.west, north=self.north, step=self.step,
                               nrow=self.nrow, ncol=self.ncol))

    @classmethod
    def from_json(cls, s):
        return cls(**json.loads(s))


def save_dem(path, dem, grid):
    np.savez_compressed(path, dem=dem.astype(np.float32), grid=grid.to_json())


def load_dem(path):
    z = np.load(path)
    return z["dem"].astype(np.float64), Grid.from_json(str(z["grid"]))


class LocalXY:
    """研究区范围小（约 25 km），用等距圆柱投影换算米即可。"""

    def __init__(self, lon0, lat0):
        self.lon0 = lon0
        self.lat0 = lat0
        self.kx = np.deg2rad(1.0) * R_EARTH * np.cos(np.deg2rad(lat0))
        self.ky = np.deg2rad(1.0) * R_EARTH

    def fwd(self, lon, lat):
        return ((np.asarray(lon) - self.lon0) * self.kx,
                (np.asarray(lat) - self.lat0) * self.ky)

    def inv(self, x, y):
        return (np.asarray(x) / self.kx + self.lon0,
                np.asarray(y) / self.ky + self.lat0)


def line_length(xy):
    d = np.diff(np.asarray(xy, float), axis=0)
    return float(np.hypot(d[:, 0], d[:, 1]).sum())


def resample_line(xy, step):
    """按等长分段取各段中点，用于按长度比例统计。"""
    xy = np.asarray(xy, float)
    d = np.hypot(*np.diff(xy, axis=0).T)
    cum = np.r_[0.0, np.cumsum(d)]
    n = max(int(np.ceil(cum[-1] / step)), 1)
    s = (np.arange(n) + 0.5) * cum[-1] / n
    return np.c_[np.interp(s, cum, xy[:, 0]), np.interp(s, cum, xy[:, 1])]


def jitter(rng, lon, lat, r, proj):
    """误差圆内均匀取点"""
    t = rng.uniform(0, 2 * np.pi)
    rr = r * np.sqrt(rng.uniform())
    x, y = proj.fwd(lon, lat)
    return proj.inv(x + rr * np.cos(t), y + rr * np.sin(t))

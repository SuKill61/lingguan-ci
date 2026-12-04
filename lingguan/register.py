# AMS 地形图以金沙江为控制线的配准校正，以及红色道路中线跟踪
import numpy as np
from scipy import ndimage
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import dijkstra

from . import tiles
from .geo import R_EARTH

M_PER_DEG = np.deg2rad(1.0) * R_EARTH


def hsv(rgb):
    x = rgb.astype(np.float64) / 255.0
    r, g, b = x[..., 0], x[..., 1], x[..., 2]
    mx, mn = x.max(-1), x.min(-1)
    d = mx - mn
    h = np.zeros_like(mx)
    k = d > 0
    rm = k & (mx == r)
    gm = k & (mx == g) & ~rm
    bm = k & ~rm & ~gm
    h[rm] = ((g - b)[rm] / d[rm]) % 6
    h[gm] = (b - r)[gm] / d[gm] + 2
    h[bm] = (r - g)[bm] / d[bm] + 4
    s = np.where(mx > 0, d / np.where(mx > 0, mx, 1), 0)
    return h * 60.0, s, mx


def color_mask(rgb, which, smin=0.30, vmin=0.30):
    h, s, v = hsv(rgb)
    if which == "blue":
        m = (h > 185) & (h < 250)
    elif which == "red":
        m = (h < 15) | (h > 340)
    else:
        raise ValueError(which)
    return m & (s > smin) & (v > vmin)


def largest(mask, n=1, close=2, by="size"):
    """只保留最大的 n 个连通块（去掉支流和注记）。
    by="size" 按像元数排序；by="extent" 按外接框对角线长度排序，
    适合河道被图廓线、注记切成数段而图上另有湖塘色块的情况"""
    m = ndimage.binary_closing(mask, iterations=close) if close else mask
    lab, k = ndimage.label(m, structure=np.ones((3, 3)))
    if k <= n:
        return mask & (lab > 0)
    if by == "extent":
        sl = ndimage.find_objects(lab)
        score = np.array([np.hypot(s[0].stop - s[0].start, s[1].stop - s[1].start) for s in sl])
    else:
        score = ndimage.sum(m, lab, np.arange(1, k + 1))
    keep = np.argsort(score)[::-1][:n] + 1
    return mask & np.isin(lab, keep)


def mask_lonlat(mask, z, X0, Y0):
    py, px = np.nonzero(mask)
    return tiles.px_to_lonlat(px + X0 + 0.5, py + Y0 + 0.5, z)


def dem_centerline(water, grid):
    """DEM 江面逐行的中心点：每行每一段连续江面取中点，返回 {行号: 经度数组}"""
    out = {}
    for r in range(grid.nrow):
        row = water[r]
        if not row.any():
            continue
        e = np.diff(np.r_[0, row.astype(np.int8), 0])
        st, en = np.nonzero(e == 1)[0], np.nonzero(e == -1)[0]
        mid = 0.5 * (st + en - 1)
        out[r] = grid.west + (mid + 0.5) * grid.step
    return out


def row_offsets(lon, lat, cl, grid):
    """逐行计算图上河道像元到同一行 DEM 江面中心线的东西向差值 (m)，取中位数"""
    r, _ = grid.rowcol(lon, lat)
    r = np.rint(r).astype(int)
    ok = (r >= 0) & (r < grid.nrow)
    r, lon = r[ok], lon[ok]
    rows, dxs = [], []
    if r.size == 0:
        return np.array([]), np.array([])
    order = np.argsort(r)
    r, lon = r[order], lon[order]
    cut = np.nonzero(np.diff(r))[0] + 1
    for rr, ll in zip(np.split(r, cut), np.split(lon, cut)):
        c = cl.get(rr[0])
        if c is None:
            continue
        near = c[np.argmin(np.abs(ll[:, None] - c[None, :]), axis=1)]
        rows.append(rr[0])
        dxs.append(np.median(near - ll))
    rows = np.asarray(rows)
    lat_r = grid.lats[rows]
    dx_m = np.asarray(dxs) * M_PER_DEG * np.cos(np.deg2rad(lat_r))
    return lat_r, dx_m


class Correction:
    def __init__(self, poly, dlat):
        self.poly = poly      # 东西向改正 (m) 关于纬度的三次多项式
        self.dlat = dlat      # 南北向统一平移 (度)

    def apply(self, lon, lat):
        lat2 = np.asarray(lat) + self.dlat
        dlon = self.poly(lat2) / (M_PER_DEG * np.cos(np.deg2rad(lat2)))
        return np.asarray(lon) + dlon, lat2


def _split(lat_r, n_ctrl, n_chk):
    """沿纬度均匀取 n_ctrl + n_chk 行，交替分为控制点和检查点"""
    pick = np.unique(np.linspace(0, lat_r.size - 1, n_ctrl + n_chk).round().astype(int))
    return pick[0::2], pick[1::2]


def fit(river_lon, river_lat, water, grid, dy_range=(-3000, 3000), dy_step=25,
        n_ctrl=19, n_chk=19):
    cl = dem_centerline(water, grid)
    samp = (grid.dy(), float(grid.dx().mean()))
    dist = ndimage.distance_transform_edt(~water, sampling=samp)

    def mean_dist(corr):
        lo, la = corr.apply(river_lon, river_lat)
        ok = grid.inside(lo, la)
        r, c = grid.cell(lo[ok], la[ok])
        return dist[r, c].mean(), dist[r, c]

    best = None
    for dy in np.arange(dy_range[0], dy_range[1] + dy_step, dy_step):
        dlat = dy / M_PER_DEG
        lat_r, dx_m = row_offsets(river_lon, river_lat + dlat, cl, grid)
        if lat_r.size < n_ctrl + n_chk:
            continue
        ic, _ = _split(lat_r, n_ctrl, n_chk)
        poly = np.polynomial.Polynomial.fit(lat_r[ic], dx_m[ic], 3)
        corr = Correction(poly, dlat)
        md, _ = mean_dist(corr)
        if best is None or md < best[0]:
            best = (md, corr, lat_r, dx_m)

    if best is None:
        raise SystemExit("图上河道与 DEM 江面没有足够的重叠行，无法配准：检查图幅范围或 --rivers")
    md, corr, lat_r, dx_m = best
    ic, ik = _split(lat_r, n_ctrl, n_chk)
    res_c = dx_m[ic] - corr.poly(lat_r[ic])
    res_k = dx_m[ik] - corr.poly(lat_r[ik])
    _, d_all = mean_dist(corr)
    report = dict(
        dy_m=corr.dlat * M_PER_DEG,
        n_ctrl=int(ic.size), rmse_ctrl=float(np.sqrt(np.mean(res_c ** 2))),
        n_chk=int(ik.size), rmse_chk=float(np.sqrt(np.mean(res_k ** 2))),
        median_chk=float(np.median(np.abs(res_k))),
        river_median_dist=float(np.median(d_all)),
        dx_mean_before=float(np.mean(dx_m)),
        lat_range=[float(lat_r.min()), float(lat_r.max())],
    )
    return corr, report


def trace_road(red, waypoints, off_cost=40.0, margin=150):
    """红色道路像元作低成本面，依次连接图上节点，得到道路中线像元序列。
    waypoints: [(px, py), ...]，为拼接图上的像元坐标"""
    wp = np.asarray(waypoints, float)
    r0 = max(int(wp[:, 1].min()) - margin, 0)
    r1 = min(int(wp[:, 1].max()) + margin, red.shape[0])
    c0 = max(int(wp[:, 0].min()) - margin, 0)
    c1 = min(int(wp[:, 0].max()) + margin, red.shape[1])
    m = red[r0:r1, c0:c1]
    # 道路像元越靠中间成本越低，使路径贴着线划中线走
    inner = ndimage.distance_transform_edt(m)
    cost = np.where(m, 1.0 / (1.0 + inner), off_cost)

    nr, nc = cost.shape
    idx = np.arange(nr * nc).reshape(nr, nc)
    I, J, W = [], [], []
    for di, dj in [(0, 1), (1, 0), (1, 1), (1, -1)]:
        rs = slice(0, nr - di)
        cs = slice(max(0, -dj), nc - max(0, dj))
        rt = slice(di, nr)
        ct = slice(cs.start + dj, cs.stop + dj)
        w = 0.5 * (cost[rs, cs] + cost[rt, ct]) * np.hypot(di, dj)
        a, b = idx[rs, cs].ravel(), idx[rt, ct].ravel()
        I += [a, b]
        J += [b, a]
        W += [w.ravel(), w.ravel()]
    G = csr_matrix((np.concatenate(W), (np.concatenate(I), np.concatenate(J))),
                   shape=(nr * nc, nr * nc))

    loc = np.c_[wp[:, 1] - r0, wp[:, 0] - c0].round().astype(int)
    ids = loc[:, 0] * nc + loc[:, 1]
    path = []
    for s, t in zip(ids[:-1], ids[1:]):
        _, pred = dijkstra(G, indices=s, return_predecessors=True)
        seg = [t]
        while seg[-1] != s:
            nxt = pred[seg[-1]]
            if nxt < 0:
                raise RuntimeError("道路跟踪失败：相邻两个图上节点之间不连通")
            seg.append(nxt)
        seg = seg[::-1]
        path += seg if not path else seg[1:]
    pr, pc = np.divmod(np.asarray(path), nc)
    return pc + c0, pr + r0


def smooth(px, py, k=5):
    if px.size <= k:
        return px.astype(float), py.astype(float)
    ker = np.ones(k) / k
    sx = np.convolve(np.pad(px.astype(float), k // 2, mode="edge"), ker, "valid")
    sy = np.convolve(np.pad(py.astype(float), k // 2, mode="edge"), ker, "valid")
    return sx, sy

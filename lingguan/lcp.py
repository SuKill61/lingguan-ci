# 各向异性成本面、双向累积成本与最小成本通道（式1-3）
import numpy as np
from scipy import ndimage
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components, dijkstra

NB8 = [(-1, -1), (-1, 0), (-1, 1), (0, -1), (0, 1), (1, -1), (1, 0), (1, 1)]

# Herzog 所用六次多项式（Llobera & Sluckin 2007），高次在前
HERZOG = [1337.8, 278.19, -517.39, -78.199, 93.419, 19.825, 1.64]


def tobler_v(s):
    """式(1)，km/h；s 为有符号坡度，上坡为正"""
    return 6.0 * np.exp(-3.5 * np.abs(s + 0.05))


def herzog_c(s):
    """式(2)，单位距离相对成本"""
    return np.polyval(HERZOG, s)


def edge_cost(s, h, fn):
    if fn == "tobler":
        return h / 1000.0 / tobler_v(s)                    # 小时
    if fn == "tobler_sym":
        return 0.5 * h / 1000.0 * (1.0 / tobler_v(s) + 1.0 / tobler_v(-s))
    if fn == "herzog":
        return herzog_c(s) * h
    raise ValueError(fn)


def build_graph(dem, grid, blocked, fn="tobler", max_slope=1.0):
    nr, nc = dem.shape
    idx = np.arange(nr * nc).reshape(nr, nc)
    dxr = grid.dx()
    dy = grid.dy()
    I, J, W = [], [], []
    for di, dj in NB8:
        rs = slice(max(0, -di), nr - max(0, di))
        cs = slice(max(0, -dj), nc - max(0, dj))
        rt = slice(rs.start + di, rs.stop + di)
        ct = slice(cs.start + dj, cs.stop + dj)
        za, zb = dem[rs, cs], dem[rt, ct]
        # 斜向一步的东西分量取两行像元宽的平均
        hx = 0.5 * (dxr[rs] + dxr[rt])[:, None] * abs(dj)
        h = np.broadcast_to(np.hypot(hx, dy * abs(di)), za.shape)
        s = (zb - za) / h
        ok = ~blocked[rs, cs] & ~blocked[rt, ct] & (np.abs(s) <= max_slope)
        I.append(idx[rs, cs][ok])
        J.append(idx[rt, ct][ok])
        W.append(edge_cost(s[ok], h[ok], fn))
    I, J, W = np.concatenate(I), np.concatenate(J), np.concatenate(W)
    n = nr * nc
    return csr_matrix((W, (I, J)), shape=(n, n))


class Surface:
    def __init__(self, dem, grid, blocked, fn="tobler", max_slope=1.0):
        self.grid = grid
        self.fn = fn
        self.G = build_graph(dem, grid, blocked, fn, max_slope)
        self.GT = self.G.T.tocsr()
        # 不在主连通区的栅格（江面、孤立格、江对岸）不能作锚点：
        # 锚点扰动可能把临江锚点（如拉鲊）推到对岸，对岸与研究区不连通
        _, lab = connected_components(self.G, directed=True, connection="weak")
        main = np.bincount(lab).argmax()
        dead = ((lab != main) | (np.diff(self.G.indptr) == 0)).reshape(grid.shape)
        self._near = ndimage.distance_transform_edt(
            dead, return_distances=False, return_indices=True)

    def snap(self, lon, lat):
        r, c = self.grid.cell(lon, lat)
        rr, cc = self._near[0][r, c], self._near[1][r, c]
        return int(rr * self.grid.ncol + cc)

    def run(self, a, b):
        f, pred = dijkstra(self.G, directed=True, indices=[a, b], return_predecessors=True)
        g = dijkstra(self.GT, directed=True, indices=[a, b])
        return Accum(f, g, pred, a, b, self.grid.shape)


class Accum:
    """f[0]=D(a->x), f[1]=D(b->x), g[0]=D(x->a), g[1]=D(x->b)"""

    def __init__(self, f, g, pred, a, b, shape):
        self.f, self.g, self.pred = f, g, pred
        self.a, self.b = a, b
        self.shape = shape

    @property
    def cost_ab(self):
        return float(self.f[0][self.b])

    @property
    def cost_ba(self):
        return float(self.f[1][self.a])

    def corridor(self, eps, how="union"):
        ab = self.f[0] + self.g[1] <= (1.0 + eps) * self.cost_ab
        ba = self.f[1] + self.g[0] <= (1.0 + eps) * self.cost_ba
        if how == "ab":
            m = ab
        elif how == "ba":
            m = ba
        elif how == "both":
            m = ab & ba
        else:
            m = ab | ba
        return m.reshape(self.shape)

    def path(self, direction="ab"):
        k, src, dst = (0, self.a, self.b) if direction == "ab" else (1, self.b, self.a)
        p = self.pred[k]
        out = [dst]
        while out[-1] != src:
            nxt = p[out[-1]]
            if nxt < 0:
                raise RuntimeError("两锚点不连通")
            out.append(nxt)
        return np.array(out[::-1])

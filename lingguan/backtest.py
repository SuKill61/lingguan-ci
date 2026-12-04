# 回测：参照线落入比例、单线偏离、直线基线、留一法
import numpy as np
from scipy import ndimage
from scipy.spatial import cKDTree

from .geo import resample_line

STEP = 10.0  # 沿线取样间距 m


def ref_between(ref_ll, a_ll, b_ll, proj):
    """在整条参照道路上截取两锚点之间的一段（取最近顶点）"""
    x, y = proj.fwd(ref_ll[:, 0], ref_ll[:, 1])
    xy = np.c_[x, y]
    ia = int(np.argmin(np.hypot(*(xy - np.r_[proj.fwd(*a_ll)]).T)))
    ib = int(np.argmin(np.hypot(*(xy - np.r_[proj.fwd(*b_ll)]).T)))
    lo, hi = sorted((ia, ib))
    return ref_ll[lo:hi + 1]


def frac_in(mask, grid, line_ll, proj, step=STEP):
    """线落入掩膜的长度比例"""
    xy = np.c_[proj.fwd(line_ll[:, 0], line_ll[:, 1])]
    pts = resample_line(xy, step)
    lon, lat = proj.inv(pts[:, 0], pts[:, 1])
    ok = grid.inside(lon, lat)
    r, c = grid.cell(lon, lat)
    hit = mask[r, c] & ok
    return float(hit.mean())


def path_ll(grid, nodes):
    r, c = np.divmod(nodes, grid.ncol)
    lon, lat = grid.lonlat(r, c)
    return np.c_[lon, lat]


def deviation(path, ref, proj, step=STEP):
    """单线 LCP 上各点到参照线的距离 (m)"""
    rxy = resample_line(np.c_[proj.fwd(ref[:, 0], ref[:, 1])], 2.0)
    pxy = resample_line(np.c_[proj.fwd(path[:, 0], path[:, 1])], step)
    d, _ = cKDTree(rxy).query(pxy)
    return d


def dev_summary(d):
    return dict(median=float(np.median(d)), p90=float(np.percentile(d, 90)),
                max=float(d.max()), over1km=float((d > 1000).mean()))


def corridor_stats(mask, dem, grid, ref_len_m):
    area = float((grid.cell_area() * mask).sum()) / 1e6
    low = float((dem[mask] < 1000).mean()) if mask.any() else np.nan
    return dict(area_km2=area, width_km=area / (ref_len_m / 1000.0), below1000=low)


def dist_to_mask(mask, grid, lon, lat):
    """点到通道的距离 (m)，在通道内为 0"""
    samp = (grid.dy(), float(grid.dx().mean()))
    dt = ndimage.distance_transform_edt(~mask, sampling=samp)
    r, c = grid.cell(lon, lat)
    return float(dt[r, c])


def leave_one_out(surf, grid, nodes, seq, eps_list, how="union"):
    rows = []
    for k in range(1, len(seq) - 1):
        a, mid, b = seq[k - 1], seq[k], seq[k + 1]
        acc = surf.run(surf.snap(*nodes[a]), surf.snap(*nodes[b]))
        for eps in eps_list:
            m = acc.corridor(eps, how)
            d = dist_to_mask(m, grid, *nodes[mid])
            rows.append(dict(removed=mid, prev=a, next=b, eps=eps,
                             covered=d == 0, dist_m=d))
    return rows


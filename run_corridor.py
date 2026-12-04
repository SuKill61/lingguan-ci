"""成本通道计算与回测（表6、图4、留一法）"""
import argparse
import os

import numpy as np
import pandas as pd

from lingguan import backtest as bt
from lingguan import params as P
from lingguan.dem import water_mask
from lingguan.geo import LocalXY, jitter, line_length, load_dem
from lingguan.lcp import Surface
from lingguan.paths import pick, save_json

ap = argparse.ArgumentParser()
ap.add_argument("--dem", default="out/dem.npz")
ap.add_argument("--ref", default="out/ref_road.csv")
ap.add_argument("--nodes", default="data/nodes.csv")
ap.add_argument("--n-mc", type=int, default=P.N_MC)
ap.add_argument("--seed", type=int, default=P.SEED)
ap.add_argument("--how", default="union", choices=["union", "ab", "ba", "both"],
                help="正反两向通道的组合方式")
ap.add_argument("--out", default="out")
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)

dem, grid = load_dem(a.dem)
blocked = water_mask(dem, P.WATER_LEVEL) | ~np.isfinite(dem)
ref = pd.read_csv(pick(a.ref))[["lon", "lat"]].to_numpy()
nd = pd.read_csv(a.nodes)
if nd[["lon", "lat"]].isna().any().any():
    raise SystemExit(f"{a.nodes} 里有节点缺坐标")
nodes = {r.name: (r.lon, r.lat) for r in nd.itertuples()}
radius = {r.name: r.r_m for r in nd.itertuples()}
proj = LocalXY(grid.lons.mean(), grid.lats.mean())

refs = {s: bt.ref_between(ref, nodes[p], nodes[q], proj) for s, (p, q) in P.SEGMENTS.items()}
rlen = {s: line_length(np.c_[proj.fwd(r[:, 0], r[:, 1])]) for s, r in refs.items()}
T6 = {s: {"ref_len_km": rlen[s] / 1000} for s in P.SEGMENTS}
frac = []

# Herzog 与对称化 Tobler 只算基准锚点；蒙特卡洛和留一法只用 Tobler 成本面（tobler_sf）
tobler_sf = None
for fn in ("herzog", "tobler_sym", "tobler"):
    sf = Surface(dem, grid, blocked, fn, P.MAX_SLOPE)
    if fn == "tobler":
        tobler_sf = sf
    for s, (p, q) in P.SEGMENTS.items():
        acc = sf.run(sf.snap(*nodes[p]), sf.snap(*nodes[q]))
        straight = np.array([nodes[p], nodes[q]])
        for eps in P.EPS_LIST:
            m = acc.corridor(eps, a.how)
            frac.append(dict(segment=s, fn=fn, eps=eps,
                             frac=bt.frac_in(m, grid, refs[s], proj),
                             baseline=bt.frac_in(m, grid, straight, proj)))
        # 上下行单线的分离程度
        pab = bt.path_ll(grid, acc.path("ab"))
        pba = bt.path_ll(grid, acc.path("ba"))
        dd = bt.deviation(pab, pba, proj)
        T6[s][f"{fn}_ab_ba_median_m"] = float(np.median(dd))
        T6[s][f"{fn}_ab_ba_max_m"] = float(dd.max())
        if fn == "tobler":
            m5 = acc.corridor(P.EPS_BASE, a.how)
            T6[s]["time_ab_h"] = acc.cost_ab
            T6[s]["time_ba_h"] = acc.cost_ba
            T6[s].update(bt.corridor_stats(m5, dem, grid, rlen[s]))
            dev = bt.deviation(pab, refs[s], proj)
            T6[s].update({f"lcp_{k}": v for k, v in bt.dev_summary(dev).items()})
            T6[s]["baseline_frac"] = bt.frac_in(m5, grid, straight, proj)
            T6[s]["_m5"] = m5
    del sf

frac = pd.DataFrame(frac)
frac.to_csv(os.path.join(a.out, "frac_eps.csv"), index=False)

# 锚点扰动的蒙特卡洛（Tobler）
sf = tobler_sf
rng = np.random.default_rng(a.seed)
mc, hrows = [], []
for s, (p, q) in P.SEGMENTS.items():
    prob = {eps: np.zeros(grid.shape) for eps in P.EPS_LIST}
    m5 = T6[s].pop("_m5")
    for k in range(a.n_mc):
        A = jitter(rng, *nodes[p], radius[p], proj)
        B = jitter(rng, *nodes[q], radius[q], proj)
        acc = sf.run(sf.snap(*A), sf.snap(*B))
        row = dict(segment=s, run=k, a_lon=A[0], a_lat=A[1], b_lon=B[0], b_lat=B[1])
        for eps in P.EPS_LIST:
            m = acc.corridor(eps, a.how)
            prob[eps] += m
            row[f"h_{eps:g}"] = bt.frac_in(m, grid, refs[s], proj)
        dev = bt.deviation(bt.path_ll(grid, acc.path("ab")), refs[s], proj)
        row["lcp_median_m"] = float(np.median(dev))
        # 扰动后的直线基线，放在基准 5% 通道里算
        row["baseline"] = bt.frac_in(m5, grid, np.array([A, B]), proj)
        mc.append(row)
    runs = pd.DataFrame([r for r in mc if r["segment"] == s])
    for eps in P.EPS_LIST:
        hrows.append(dict(segment=s, eps=eps, h_mean=runs[f"h_{eps:g}"].mean(),
                          h_sd=runs[f"h_{eps:g}"].std(ddof=1), n=len(runs)))
    T6[s]["mc_h_mean"] = runs[f"h_{P.EPS_BASE:g}"].mean()
    T6[s]["mc_h_sd"] = runs[f"h_{P.EPS_BASE:g}"].std(ddof=1)
    T6[s]["lcp_median_ci95"] = list(np.percentile(runs.lcp_median_m, [2.5, 97.5]))
    T6[s]["baseline_mc_mean"] = runs.baseline.mean()
    T6[s]["baseline_mc_ci95"] = list(np.percentile(runs.baseline, [2.5, 97.5]))
    np.savez_compressed(os.path.join(a.out, f"corridor_{s}.npz"),
                        grid=grid.to_json(), m5=m5,
                        **{f"prob_{eps:g}": prob[eps] / a.n_mc for eps in P.EPS_LIST})

pd.DataFrame(mc).to_csv(os.path.join(a.out, "mc_runs.csv"), index=False)
pd.DataFrame(hrows).to_csv(os.path.join(a.out, "h_mc.csv"), index=False)

loo = pd.DataFrame(bt.leave_one_out(sf, grid, nodes, P.LOO_SEQ, P.EPS_LIST, a.how))
loo.to_csv(os.path.join(a.out, "loo.csv"), index=False)

save_json(os.path.join(a.out, "backtest.json"), T6, default=float)


# ---- 按表6的格式输出 ----
def f3(x):
    return f"{x:.3f}"


lines = [("参照道路长度（km）", lambda s: f"{T6[s]['ref_len_km']:.1f}")]
for fn, lab in (("tobler", "Tobler"), ("herzog", "Herzog"), ("tobler_sym", "对称化")):
    lines.append((f"落入通道比例，{lab}（2%、5%、10%）",
                  lambda s, fn=fn: "、".join(f3(v) for v in
                                            frac[(frac.segment == s) & (frac.fn == fn)].frac)))
lines += [
    ("蒙特卡洛落入比例（均值，标准差）", lambda s: f"{f3(T6[s]['mc_h_mean'])}，{f3(T6[s]['mc_h_sd'])}"),
    ("单线LCP偏离参照线（中位值，最大值，m）",
     lambda s: f"{T6[s]['lcp_median']:.0f}，{T6[s]['lcp_max']:.0f}"),
    ("5%容差通道面积（km²）", lambda s: f"{T6[s]['area_km2']:.1f}"),
    ("5%容差通道平均等效宽度（km）", lambda s: f"{T6[s]['width_km']:.1f}"),
    ("锚点直线基线落入比例（5%）",
     lambda s: f"{f3(T6[s]['baseline_frac'])}（扰动均值{f3(T6[s]['baseline_mc_mean'])}）"),
    ("正向与反向最小耗时（h）", lambda s: f"{T6[s]['time_ab_h']:.2f}，{T6[s]['time_ba_h']:.2f}"),
    # 描述通道贴近江岸程度的统计口径，与 WATER_LEVEL=975 m 的不可通行阈值不是同一参数
    ("通道内低于1000 m栅格比例", lambda s: f"{T6[s]['below1000']:.1%}"),
]
tab = pd.DataFrame({"检验项": [t for t, _ in lines],
                    **{s: [fn(s) for _, fn in lines] for s in P.SEGMENTS}})
tab.to_csv(os.path.join(a.out, "table6.csv"), index=False, encoding="utf-8-sig")
print(tab.to_string(index=False))
print()
for s in P.SEGMENTS:
    t = T6[s]
    print(f"{s}: 单线偏离 90%分位 {t['lcp_p90']:.0f} m，超过1 km {t['lcp_over1km']:.0%}，"
          f"扰动下中位偏离95%区间 {t['lcp_median_ci95'][0]:.0f}~{t['lcp_median_ci95'][1]:.0f} m")
print()
print(loo.to_string(index=False))

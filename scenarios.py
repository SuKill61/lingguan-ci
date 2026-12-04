"""第四节（二）（四）中的几组对照计算"""
import argparse

import numpy as np
import pandas as pd

from lingguan import params as P
from lingguan.paths import pick
from lingguan.dist import fill_d
from lingguan.ci import evaluate, kappa, load_evidence, screen

ap = argparse.ArgumentParser()
ap.add_argument("--evidence", default="data/evidence.csv")
ap.add_argument("--hmc", default="out/h_mc.csv")
ap.add_argument("--ref", default="out/ref_road.csv")
ap.add_argument("--nodes", default="data/nodes.csv")
ap.add_argument("--h", nargs="*", default=[])
a = ap.parse_args()

ev = fill_d(load_evidence(a.evidence), a.ref, a.nodes)
if a.h:
    h = {k: float(v) for k, v in (x.split("=") for x in a.h)}
else:
    hm = pd.read_csv(pick(a.hmc))
    hm = hm[np.isclose(hm.eps, P.EPS_BASE)]
    h = dict(zip(hm.segment, hm.h_mean))


def show(label, r):
    print(f"{label}: 合成值 {r['combined']:.3f}，κ {r['kappa']:.3f}，CI {r['CI']:.3f}，{r['grade']}级")


base, _ = evaluate(ev, "S2", "qing", h["S2"])
show("S2 清代（基准）", base)

# 1) AMS 图道路与平地段遗存当作两条独立证据叠加
e1 = ev.copy()
st = screen(e1)
k = e1.id == "R02"
st[k] = "计入"
e1.loc[e1.id.isin(["R02", "E01"]), "same_obj"] = np.nan
r, _ = evaluate(e1, "S2", "qing", h["S2"], status=st)
show("S2 清代（AMS道路按独立证据重复计数）", r)
print(f"  比合并后高 {r['CI'] - base['CI']:.3f}")

# 2) 目标年取清初 1644 年
P.PERIODS["qing1644"] = (1644, 1644)
e2 = ev.assign(gamma_qing1644=ev.gamma_qing)
r, lk = evaluate(e2, "S2", "qing1644", h["S2"])
t = lk[lk.id == "E01"].iloc[0]
print(f"清初目标年：Δt {t['dt']:.0f} a，τ {t['tau']:.3f}")
show("S2 清初", r)

# 3) 平地段遗存若断代为清代路面且有实测坐标（γ、τ、φ 取 1）
w = P.W_DEFAULT["road"]
ci = w * kappa(h["S2"])
print(f"S2 遗存确认为清代路面：CI {ci:.3f}（A级阈值 {P.THRESH['A']}，单条证据）")

# 4) S1 中段若发现一处清代路体遗存
ci = w * kappa(h["S1"])
print(f"S1 中段新增清代路体：CI {ci:.3f}，仅一条证据")

# 5) 单条 w=0.90 证据达到 A 级所需的 κ 与 h
kmin = P.THRESH["A"] / w
hmin = (kmin - P.KAPPA_MIN) / (1 - P.KAPPA_MIN)
print(f"单条 w={w} 证据达 A 级需 κ≥{kmin:.3f}，即 h≥{hmin:.3f}")

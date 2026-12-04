"""路段可信度计算，输出路段表与关联表（表4、表5）

h 默认读 run_corridor.py 输出的 out/h_mc.csv（基准 ε 下的蒙特卡洛均值），
也可以用 --h S1=0.784 S2=0.867 直接指定。
"""
import argparse
import datetime
import os

import numpy as np
import pandas as pd

from lingguan import params as P
from lingguan.ci import evaluate, load_evidence, screen

from lingguan.paths import pick
from lingguan.dist import fill_d

ap = argparse.ArgumentParser()
ap.add_argument("--evidence", default="data/evidence.csv")
ap.add_argument("--hmc", default="out/h_mc.csv")
ap.add_argument("--h", nargs="*", default=[])
ap.add_argument("--ref", default="out/ref_road.csv", help="证据缺 d 时用坐标到推定线计算")
ap.add_argument("--nodes", default="data/nodes.csv")
ap.add_argument("--tag", default=datetime.date.today().strftime("%Y%m%d"))
ap.add_argument("--out", default="out")
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)

ev = load_evidence(a.evidence)

if a.h:
    h = {k: float(v) for k, v in (x.split("=") for x in a.h)}
else:
    hm = pd.read_csv(pick(a.hmc))
    hm = hm[np.isclose(hm.eps, P.EPS_BASE)]
    h = dict(zip(hm.segment, hm.h_mean))

ev = fill_d(ev, a.ref, a.nodes)

st = screen(ev)
segs, links = [], []
for s, (p, q) in P.SEGMENTS.items():
    for per in P.PERIODS:
        r, lk = evaluate(ev, s, per, h[s], status=st)
        r.update(anchors=f"{p}—{q}", eps=P.EPS_BASE, cost_fn="tobler", version=a.tag)
        segs.append(r)
        links.append(lk)

seg = pd.DataFrame(segs)[["segment", "anchors", "period", "eps", "cost_fn", "h", "kappa",
                          "combined", "CI", "grade", "n_units", "version"]]
link = pd.concat(links, ignore_index=True)


def free_name(stem):
    # 已有版本不覆盖
    path = os.path.join(a.out, f"{stem}_{a.tag}.csv")
    k = 2
    while os.path.exists(path):
        path = os.path.join(a.out, f"{stem}_{a.tag}_{k}.csv")
        k += 1
    return path


seg.to_csv(free_name("segments"), index=False, encoding="utf-8-sig")
link.to_csv(free_name("links"), index=False, encoding="utf-8-sig")
ev.assign(status=st).to_csv(free_name("evidence_screened"), index=False, encoding="utf-8-sig")

pd.set_option("display.width", 160)
print(seg.drop(columns=["eps", "cost_fn", "version"]).round(3).to_string(index=False))
print()
print(link[link.period == "qing"][["segment", "id", "name", "w", "d", "phi", "tau", "gamma",
                                   "value", "status"]].round(3).to_string(index=False))

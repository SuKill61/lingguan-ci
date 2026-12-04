"""参数敏感性分析（243 种组合）"""
import argparse
import os

import pandas as pd

from lingguan import sens
from lingguan.paths import pick
from lingguan.dist import fill_d
from lingguan.ci import load_evidence

ap = argparse.ArgumentParser()
ap.add_argument("--evidence", default="data/evidence.csv")
ap.add_argument("--hmc", default="out/h_mc.csv")
ap.add_argument("--ref", default="out/ref_road.csv")
ap.add_argument("--nodes", default="data/nodes.csv")
ap.add_argument("--out", default="out")
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)

ev = fill_d(load_evidence(a.evidence), a.ref, a.nodes)
hm = pd.read_csv(pick(a.hmc))
h = {(r.segment, r.eps): r.h_mean for r in hm.itertuples()}

df = sens.run(ev, h)
sm = sens.summary(df)
df.to_csv(os.path.join(a.out, "sens_runs.csv"), index=False)
sm.to_csv(os.path.join(a.out, "sens_summary.csv"), index=False)
print(sm.round(3).to_string(index=False))

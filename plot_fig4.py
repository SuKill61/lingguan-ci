"""图4：参照道路落入比例随成本容差与成本函数的变化"""
import argparse
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

from lingguan import params as P
from lingguan.paths import pick

plt.rcParams["font.sans-serif"] = ["SimHei", "Microsoft YaHei", "Noto Sans CJK SC", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False

ap = argparse.ArgumentParser()
ap.add_argument("--frac", default="out/frac_eps.csv")
ap.add_argument("--out", default="out/fig4.png")
a = ap.parse_args()
os.makedirs(os.path.dirname(a.out) or ".", exist_ok=True)

df = pd.read_csv(pick(a.frac))
lab = {"tobler": "Tobler", "herzog": "Herzog", "tobler_sym": "对称化Tobler"}
mk = {"tobler": "o", "herzog": "s", "tobler_sym": "^"}

fig, axes = plt.subplots(1, len(P.SEGMENTS), figsize=(8, 3.4), sharey=True)
for ax, (s, (p, q)) in zip(axes, P.SEGMENTS.items()):
    d = df[df.segment == s]
    for fn in lab:
        g = d[d.fn == fn]
        ax.plot(g.eps * 100, g.frac, marker=mk[fn], color="k", lw=1, ms=4, label=lab[fn])
    b = d[(d.fn == "tobler") & (d.eps == P.EPS_BASE)].baseline.iloc[0]
    ax.axhline(b, color="0.6", ls="--", lw=1, label="直线基线（5%）")
    ax.set_title(f"{s} {p}—{q}", fontsize=10)
    ax.set_xlabel("成本容差 ε（%）")
    ax.set_xticks([e * 100 for e in P.EPS_LIST])
    ax.set_ylim(0, 1.05)
axes[0].set_ylabel("参照道路落入比例")
axes[0].legend(fontsize=8, frameon=False, loc="lower right")
fig.tight_layout()
fig.savefig(a.out, dpi=300)

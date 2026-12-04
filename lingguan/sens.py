# 参数敏感性：权重×0.8/1.0/1.2，T 150/300/600，未甄别γ 0.3/0.5/0.7，
# 阈值整体 ±0.05，ε 2%/5%/10%，共 3^5=243 种组合
import itertools

import numpy as np
import pandas as pd

from . import params as P
from .ci import evaluate, screen

WF = (0.8, 1.0, 1.2)
TS = (150.0, 300.0, 600.0)
GU = (0.3, 0.5, 0.7)
SHIFT = (-0.05, 0.0, 0.05)


def run(ev, h_by_eps, segments=None, periods=None):
    """h_by_eps: {(seg, eps): h}"""
    segments = segments or list(P.SEGMENTS)
    periods = periods or list(P.PERIODS)
    st = screen(ev)
    rows = []
    for seg, per in itertools.product(segments, periods):
        for wf, T, gu, sh, eps in itertools.product(WF, TS, GU, SHIFT, P.EPS_LIST):
            thr = {k: v + sh for k, v in P.THRESH.items()}
            r, _ = evaluate(ev, seg, per, h_by_eps[(seg, eps)], status=st, T=T,
                            wf=wf, gamma_unv=gu, thr=thr)
            rows.append(dict(segment=seg, period=per, wf=wf, T=T, gamma_unv=gu,
                             shift=sh, eps=eps, h=r["h"], CI=r["CI"], grade=r["grade"]))
    return pd.DataFrame(rows)


def summary(df):
    out = []
    for (seg, per), g in df.groupby(["segment", "period"], sort=False):
        cnt = g.grade.value_counts()
        q1, q2, q3 = np.percentile(g.CI, [25, 50, 75])
        out.append(dict(segment=seg, period=per, n=len(g),
                        A=int(cnt.get("A", 0)), B=int(cnt.get("B", 0)),
                        C=int(cnt.get("C", 0)), D=int(cnt.get("D", 0)),
                        CI_q1=q1, CI_median=q2, CI_q3=q3))
    return pd.DataFrame(out)

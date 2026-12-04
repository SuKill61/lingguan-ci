# 路段可信度指数 CI 与分级（式4-7，表2）
import numpy as np
import pandas as pd

from . import params as P

E45 = np.exp(-4.5)


def phi(d, r):
    """式(5)，在 3r 处归零的截断高斯"""
    d = np.asarray(d, float)
    r = np.asarray(r, float)
    v = (np.exp(-d ** 2 / (2 * r ** 2)) - E45) / (1 - E45)
    return np.where(d <= 3 * r, v, 0.0)


def delta_t(y0, y1, period):
    """证据年代区间到目标断代区间最近端点的距离，落在区间内为 0"""
    p0, p1 = P.PERIODS[period]
    if np.isnan(y0) or np.isnan(y1):
        return np.nan
    if y1 < p0:
        return p0 - y1
    if y0 > p1:
        return y0 - p1
    return 0.0


def tau(dt, T=P.T_YEARS):
    return np.exp(-np.asarray(dt, float) / T)   # 式(6)


def kappa(h, kmin=P.KAPPA_MIN):
    return kmin + (1 - kmin) * h                 # 式(7)


def load_evidence(path):
    ev = pd.read_csv(path, dtype={"same_src": str, "same_obj": str})
    ev["w"] = ev["w"].fillna(ev["kind"].map(P.W_DEFAULT))
    ev["year_to"] = ev["year_to"].fillna(ev["year_from"])
    return ev


def screen(ev):
    """独立性与准入判断，给出每条证据的去向"""
    st = pd.Series("计入", index=ev.index)
    st[ev.channel == "node"] = "节点"
    st[ev.channel == "reference"] = "参照线"
    st[ev.channel == "background"] = "背景"
    seg = ev.channel == "segment"
    topo = seg & (ev.kind == "toponym")
    ok_name = ev["name"].astype(str).apply(lambda s: any(k in s for k in P.TRAFFIC_WORDS))
    st[topo & ~ok_name] = "背景"
    st[seg & (ev.r_m.isna() | (ev.r_m > P.MAX_R_CI))] = "线索"
    # 位置去重：与节点证据属同一位置/同一实物的路段证据不再计入
    node_grp = set(ev.loc[ev.channel == "node", "same_obj"].dropna())
    st[seg & ev.same_obj.isin(node_grp)] = "并入节点"
    return st


def item_values(ev, period, T=P.T_YEARS, wf=1.0, gamma_unv=None, d=None):
    """逐条证据的 φ、τ、γ 与单项贡献 w·φ·τ·γ"""
    out = pd.DataFrame(index=ev.index)
    out["w"] = np.minimum(ev["w"].to_numpy() * wf, 1.0)
    dd = ev["d_m"] if d is None else d
    out["d"] = dd
    out["phi"] = phi(dd.to_numpy(), ev["r_m"].to_numpy())
    dt = [delta_t(a, b, period) for a, b in zip(ev.year_from, ev.year_to)]
    out["dt"] = dt
    out["tau"] = tau(dt, T)
    g = ev[f"gamma_{period}"].to_numpy(float).copy()
    if gamma_unv is not None:
        g[np.isclose(g, 0.5)] = gamma_unv
    out["gamma"] = g
    out["value"] = out.w * out.phi * out.tau * out.gamma
    return out


def merge(ev, val, mask):
    """同源合并取较高 w，同物合并取单项贡献较高者；返回计入的行"""
    keep = mask.copy()
    for col, key in (("same_src", "w"), ("same_obj", "value")):
        sub = ev[keep & ev[col].notna()]
        for _, grp in sub.groupby(col):
            if len(grp) < 2:
                continue
            best = val.loc[grp.index, key].idxmax()
            keep[grp.index.drop(best)] = False
    return keep


def grade(ci, units, thr=P.THRESH):
    """先按数值定级，证据条件不满足时逐级下调"""
    n = len(units)
    cond = {
        "A": bool(((units.kind == "road") & (units.gamma == 1) & (units.tau >= 0.8)).any()),
        "B": n >= 2,
        "C": n >= 1,
        "D": True,
    }
    levels = ["A", "B", "C", "D"]
    if ci >= thr["A"]:
        start = 0
    elif ci >= thr["B"]:
        start = 1
    elif ci >= thr["C"]:
        start = 2
    else:
        start = 3
    for g in levels[start:]:
        if cond[g]:
            return g
    return "D"


def evaluate(ev, seg, period, h, status=None, T=P.T_YEARS, wf=1.0,
             gamma_unv=None, thr=P.THRESH, d=None):
    e = ev[ev.segment == seg]
    st = screen(ev).loc[e.index] if status is None else status.loc[e.index]
    val = item_values(e, period, T, wf, gamma_unv, None if d is None else d.loc[e.index])
    cand = (st == "计入") & (val.value > 0)
    use = merge(e, val, cand)
    v = val.value[use].to_numpy()
    comb = 1.0 - np.prod(1.0 - v) if v.size else 0.0   # 式(4)
    k = kappa(h)
    ci = comb * k
    units = pd.concat([e.loc[use, ["kind"]], val.loc[use, ["gamma", "tau"]]], axis=1)
    g = grade(ci, units, thr)

    link = pd.concat([e[["id", "name", "kind"]], val], axis=1)
    link.insert(0, "period", period)
    link.insert(0, "segment", seg)
    link["status"] = st
    link.loc[cand & ~use, "status"] = "已合并"
    link["counted"] = use
    return dict(segment=seg, period=period, combined=comb, h=h, kappa=k,
                CI=ci, grade=g, n_units=int(use.sum())), link

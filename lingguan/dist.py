# 路段证据到推定线的距离 d（式5的输入）
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

from . import backtest as bt
from . import params as P
from .geo import LocalXY, resample_line
from .ci import screen
from .paths import pick


def fill_d(ev, ref_path="out/ref_road.csv", nodes_path="data/nodes.csv"):
    """有坐标的路段证据一律按坐标重算 d；证据表中的 d_m 只在没有坐标时作为人工补充值保留。"""
    ev = ev.copy()
    seg = screen(ev) == "计入"   # 只处理会进入式(4)的路段证据
    lack = seg & ev.d_m.isna() & (ev.lon.isna() | ev.lat.isna())
    if lack.any():
        raise SystemExit("以下路段证据既无坐标也无 d_m，无法计算 φ，请在 data/evidence.csv 补 lon/lat：\n"
                         + ev.loc[lack, ["id", "name"]].to_string(index=False))
    need = seg & ev.lon.notna() & ev.lat.notna()
    if not need.any():
        return ev
    nd = pd.read_csv(nodes_path)
    if nd[["lon", "lat"]].isna().any().any():
        raise SystemExit(f"{nodes_path} 里有节点缺坐标：先运行 run_register.py，"
                         "再把 out/map_nodes.csv 的坐标填入")
    ref = pd.read_csv(pick(ref_path))[["lon", "lat"]].to_numpy()
    nodes = {r.name: (r.lon, r.lat) for r in nd.itertuples()}
    proj = LocalXY(ref[:, 0].mean(), ref[:, 1].mean())
    for i in ev.index[need]:
        p, q = P.SEGMENTS[ev.at[i, "segment"]]
        line = bt.ref_between(ref, nodes[p], nodes[q], proj)
        tree = cKDTree(resample_line(np.c_[proj.fwd(line[:, 0], line[:, 1])], 2.0))
        ev.at[i, "d_m"] = float(tree.query(np.r_[proj.fwd(ev.at[i, "lon"], ev.at[i, "lat"])])[0])
    return ev

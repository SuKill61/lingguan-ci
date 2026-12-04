"""一键离线运行全部计算，并与 results/ 中随仓库发布的中间数据核对

    python run_all.py --data ../lingguan_data            # 从 DEM 到图4 全部重算并核对
    python run_all.py --data ../lingguan_data --update   # 重算后用新结果覆盖 results/
    python run_all.py --ci-only                          # 跳过 DEM、配准和通道，只复核表4、表5、敏感性和图4
                                                         # （本地没有 out/ 中间文件时自动改用 results/）

--data 指向论文数据包 lingguan_data（含 dem/ 与 maps/）。在 Windows、macOS、Linux 上用法相同。
"""
import argparse
import json
import os
import shutil
import subprocess
import sys
import time

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
PUBLISHED = ("ref_road.csv", "h_mc.csv", "backtest.json", "frac_eps.csv", "registration.json")

# 数据包 z12 扫描图的配准参数，理由见 README“离线运行”
REGISTER_ARGS = ["--blue-smin", "0.12", "--rivers", "4", "--river-rank", "extent"]


def step(script, *args):
    t = time.time()
    print(f"\n>>> python {script} {' '.join(args)}", flush=True)
    r = subprocess.run([sys.executable, script, *args], cwd=HERE)
    if r.returncode != 0:
        raise SystemExit(f"{script} 运行失败（退出码 {r.returncode}），后续步骤已停止")
    print(f"    完成，用时 {time.time() - t:.0f} s", flush=True)


def same_json(a, b, tol):
    if isinstance(a, dict) and isinstance(b, dict):
        return a.keys() == b.keys() and all(same_json(a[k], b[k], tol) for k in a)
    if isinstance(a, list) and isinstance(b, list):
        return len(a) == len(b) and all(same_json(x, y, tol) for x, y in zip(a, b))
    if isinstance(a, (int, float)) and isinstance(b, (int, float)):
        return bool(np.isclose(a, b, rtol=tol, atol=tol))
    return a == b


def same_file(p, q, tol=1e-6):
    if p.endswith(".json"):
        with open(p, encoding="utf-8") as f1, open(q, encoding="utf-8") as f2:
            return same_json(json.load(f1), json.load(f2), tol)
    x, y = pd.read_csv(p), pd.read_csv(q)
    if list(x.columns) != list(y.columns) or x.shape != y.shape:
        return False
    for c in x.columns:
        if pd.api.types.is_numeric_dtype(x[c]) and pd.api.types.is_numeric_dtype(y[c]):
            if not np.allclose(x[c], y[c], rtol=tol, atol=tol, equal_nan=True):
                return False
        elif not x[c].equals(y[c]):
            return False
    return True


def check(update):
    out, res = os.path.join(HERE, "out"), os.path.join(HERE, "results")
    print("\n=== 与 results/ 核对 ===")
    bad = []
    for name in PUBLISHED:
        p, q = os.path.join(out, name), os.path.join(res, name)
        if not os.path.exists(q):
            print(f"  {name}：results/ 中没有此文件")
            bad.append(name)
        elif same_file(p, q):
            print(f"  {name}：一致")
        else:
            print(f"  {name}：不一致")
            bad.append(name)
    if update:
        for name in PUBLISHED:
            shutil.copy2(os.path.join(out, name), os.path.join(res, name))
        print("已用本次结果覆盖 results/ 中的 5 个文件")
    elif bad:
        print("有文件与 results/ 不一致。若是有意修改了数据或参数，用 --update 覆盖 results/；"
              "否则请检查依赖版本（见 requirements.txt）")
        raise SystemExit(1)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", help="论文数据包 lingguan_data 的路径")
    ap.add_argument("--ci-only", action="store_true", help="跳过 DEM、配准和通道；没有 out/ 时自动改用 results/")
    ap.add_argument("--update", action="store_true", help="重算后覆盖 results/")
    a = ap.parse_args()

    if not a.ci_only:
        if not a.data:
            raise SystemExit("需要 --data 指向数据包 lingguan_data；只复核 CI 请用 --ci-only")
        data = os.path.abspath(a.data)
        dem = os.path.join(data, "dem", "DEM_30m_study_area_int16.tif")
        ams = os.path.join(data, "maps", "AMS_L500_1940s_z12.tif")
        for f in (dem, ams):
            if not os.path.exists(f):
                raise SystemExit(f"数据包里找不到 {f}")
        step("run_dem.py", "--tif", dem)
        step("run_register.py", "--map", ams, *REGISTER_ARGS)
        step("run_corridor.py")
    step("run_ci.py")
    step("run_sens.py")
    step("scenarios.py")
    step("plot_fig4.py")
    if not a.ci_only:
        check(a.update)
    print("\n全部完成，输出在 out/")


if __name__ == "__main__":
    main()

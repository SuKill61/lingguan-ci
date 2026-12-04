# 中间结果的查找顺序：先找本地运行生成的 out/，找不到再用仓库随附的 results/
import json
import os


def pick(path):
    """path 不存在且位于 out/ 下时，改用 results/ 下的同名文件"""
    if os.path.exists(path):
        return path
    head, name = os.path.split(path)
    if os.path.normpath(head) == "out":
        alt = os.path.join("results", name)
        if os.path.exists(alt):
            print(f"[提示] 未找到 {path}，改用仓库随附的 {alt}")
            return alt
    raise SystemExit(f"找不到 {path}：请先运行生成它的脚本，或把发布的中间数据放入 results/")


def save_json(path, obj, **kw):
    """统一以 UTF-8 写 JSON：Windows 中文系统默认 GBK，不指定编码会导致跨平台文件不一致"""
    with open(path, "w", encoding="utf-8") as f:
        json.dump(obj, f, ensure_ascii=False, indent=1, **kw)


def load_json(path):
    with open(path, encoding="utf-8") as f:
        return json.load(f)

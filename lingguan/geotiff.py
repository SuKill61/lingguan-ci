# 读取数据包里的 GeoTIFF（DEM 与 AMS 拼接图），供离线运行使用；只依赖 Pillow
import numpy as np
from PIL import Image

from .tiles import TILE

Image.MAX_IMAGE_PIXELS = None

R_MERC = 6378137.0                 # Web 墨卡托球半径
HALF = np.pi * R_MERC              # 20037508.34 m


def read(path, rgb=False):
    """返回 (数组, 左上角 x, 左上角 y, 像元宽, 像元高)。

    角点按 PixelIsArea 解释（tiepoint 为左上像元的左上角）；
    若文件声明为 PixelIsPoint，则回退半个像元。"""
    with Image.open(path) as im:
        return _read(im, path, rgb)


def _read(im, path, rgb):
    tags = im.tag_v2
    if 33550 not in tags or 33922 not in tags:
        raise SystemExit(f"{path} 缺少 GeoTIFF 地理参考标签（ModelPixelScale/ModelTiepoint）")
    sx, sy = tags[33550][:2]
    i, j, _, x, y, _ = tags[33922][:6]
    x0 = x - i * sx
    y0 = y + j * sy
    keys = tags.get(34735)
    if keys is not None:
        k = list(keys)
        for n in range(4, len(k), 4):
            if k[n] == 1025 and k[n + 3] == 2:      # GTRasterTypeGeoKey = PixelIsPoint
                x0 -= 0.5 * sx
                y0 += 0.5 * sy
    arr = np.asarray(im.convert("RGB")) if rgb else np.asarray(im)
    return arr, float(x0), float(y0), float(sx), float(sy)


def nodata(path):
    with Image.open(path) as im:
        v = im.tag_v2.get(42113)
    if v is None:
        return None
    return float(str(v).strip("\x00 "))


def xyz_meta(x0, y0, res):
    """Web 墨卡托 GeoTIFF 的角点与像元大小 -> run_register 所需的 {z, X0, Y0}"""
    z = int(round(np.log2(2 * HALF / (TILE * res))))
    exp = 2 * HALF / (TILE * 2 ** z)
    if abs(res - exp) / exp > 1e-6:
        raise SystemExit(f"像元大小 {res} m 不是 XYZ 瓦片的整数级别（最接近 z={z}，应为 {exp} m）")
    X0 = (x0 + HALF) / res
    Y0 = (HALF - y0) / res
    if abs(X0 - round(X0)) > 0.01 or abs(Y0 - round(Y0)) > 0.01:
        raise SystemExit(f"图幅左上角没有对齐瓦片像元网格（X0={X0:.3f}，Y0={Y0:.3f}）")
    return dict(z=z, X0=int(round(X0)), Y0=int(round(Y0)))

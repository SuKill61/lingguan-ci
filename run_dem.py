"""研究区 DEM：拼接 Terrarium 高程瓦片并重采样为 1 弧秒网格，
或用 --tif 直接裁剪数据包里已经做好的 1 弧秒 GeoTIFF（离线运行）"""
import argparse
import os

import numpy as np

from lingguan.geo import ARCSEC, Grid, save_dem

ap = argparse.ArgumentParser()
ap.add_argument("--bbox", nargs=4, type=float, default=[101.74, 26.16, 101.97, 26.40],
                metavar=("W", "S", "E", "N"))
ap.add_argument("--tif", help="数据包中的 DEM GeoTIFF（EPSG:4326），给出时不联网下载")
ap.add_argument("--zoom", type=int, default=13)
ap.add_argument("--cache", default="cache/terrarium")
ap.add_argument("--out", default="out/dem.npz")
a = ap.parse_args()
os.makedirs(os.path.dirname(a.out) or ".", exist_ok=True)
west, south, east, north = a.bbox

if a.tif:
    from lingguan import geotiff
    arr, x0, y0, sx, sy = geotiff.read(a.tif)
    if abs(sx - ARCSEC) > 1e-9 or abs(sy - ARCSEC) > 1e-9:
        raise SystemExit(f"{a.tif} 的像元不是 1 弧秒（{sx}°×{sy}°）")
    c0 = int(round((west - x0) / sx))
    r0 = int(round((y0 - north) / sy))
    ncol = int(round((east - west) / sx))
    nrow = int(round((north - south) / sy))
    if r0 < 0 or c0 < 0 or r0 + nrow > arr.shape[0] or c0 + ncol > arr.shape[1]:
        raise SystemExit(f"bbox 超出 {a.tif} 的范围")
    dem = arr[r0:r0 + nrow, c0:c0 + ncol].astype(np.float64)
    nd = geotiff.nodata(a.tif)
    if nd is not None:
        dem[dem == nd] = np.nan
    grid = Grid(x0 + c0 * sx, y0 - r0 * sy, sx, nrow, ncol)
else:
    from lingguan.dem import build_dem
    dem, grid = build_dem(a.bbox, z=a.zoom, cache_dir=a.cache)

save_dem(a.out, dem, grid)
print(f"{grid.nrow} x {grid.ncol}，高程 {np.nanmin(dem):.0f}~{np.nanmax(dem):.0f} m，"
      f"缺测 {int(np.isnan(dem).sum())} 格 -> {a.out}")

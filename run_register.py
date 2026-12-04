"""AMS 地形图配准校正与参照道路提取

图幅可以是按 XYZ 瓦片规则拼好的 png（配 --meta，内容为 {"z":..,"X0":..,"Y0":..}），
也可以给 --url 由脚本下载拼接。图上节点的像元坐标写在 data/map_nodes_px.csv，
顺序即道路跟踪的顺序，is_node=0 的行只作跟踪途经点。
"""
import argparse
import os

import numpy as np
import pandas as pd
from PIL import Image
from scipy import ndimage

from lingguan import params as P
from lingguan import register as rg
from lingguan import tiles
from lingguan.dem import water_mask
from lingguan.geo import LocalXY, load_dem
from lingguan.paths import load_json, save_json

ap = argparse.ArgumentParser()
ap.add_argument("--dem", default="out/dem.npz")
ap.add_argument("--map", help="拼接好的图幅 png")
ap.add_argument("--meta", help="图幅的瓦片原点 json")
ap.add_argument("--url", help="瓦片地址模板，含 {z}{x}{y}")
ap.add_argument("--zoom", type=int, default=13)
ap.add_argument("--cache", default="cache/ams")
ap.add_argument("--nodes-px", default="data/map_nodes_px.csv")
ap.add_argument("--nodes", default="data/nodes.csv", help="用于核对拉鲊已知坐标")
ap.add_argument("--rivers", type=int, default=1, help="保留的图上河道连通块个数")
ap.add_argument("--river-rank", default="size", choices=["size", "extent"],
                help="河道连通块排序依据：像元数或延伸长度")
ap.add_argument("--blue-smin", type=float, default=0.30,
                help="河道蓝色的最低饱和度；数据包 z12 扫描图江面偏浅，用 0.12")
ap.add_argument("--red-smin", type=float, default=0.30, help="道路红色的最低饱和度")
ap.add_argument("--out", default="out")
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)

dem, grid = load_dem(a.dem)
water = water_mask(dem, P.WATER_LEVEL)

if not a.map and not a.url:
    raise SystemExit("需要 --map/--meta 或 --url")
if a.map and a.map.lower().endswith((".tif", ".tiff")) and not a.meta:
    # 数据包里的 AMS 拼接图（EPSG:3857 GeoTIFF），瓦片原点由地理参考标签推出
    from lingguan import geotiff
    img, x0, y0, sx, _ = geotiff.read(a.map, rgb=True)
    meta = geotiff.xyz_meta(x0, y0, sx)
    z, X0, Y0 = meta["z"], meta["X0"], meta["Y0"]
    print(f"{a.map}：z={z}，X0={X0}，Y0={Y0}")
elif a.map:
    if not a.meta:
        raise SystemExit("png 图幅需要配 --meta；GeoTIFF 图幅可以不给")
    img = np.asarray(Image.open(a.map).convert("RGB"))
    meta = load_json(a.meta)
    z, X0, Y0 = meta["z"], meta["X0"], meta["Y0"]
else:
    bbox = (grid.west, grid.north - grid.nrow * grid.step,
            grid.west + grid.ncol * grid.step, grid.north)
    img, (X0, Y0) = tiles.mosaic(bbox, a.zoom, a.url, a.cache)
    z = a.zoom
    Image.fromarray(img).save(os.path.join(a.out, "ams_mosaic.png"))
    save_json(os.path.join(a.out, "ams_mosaic.json"), dict(z=z, X0=X0, Y0=Y0))

if a.map:
    # 与 --url 模式一致：按覆盖 DEM 的整块瓦片裁剪。整块瓦片留有几公里余量，
    # 图上河道相对 DEM 有约 3 km 系统偏移，裁到 DEM 严格边界会把部分江段裁掉
    bbox = (grid.west, grid.north - grid.nrow * grid.step,
            grid.west + grid.ncol * grid.step, grid.north)
    tx0, ty0, tx1, ty1 = tiles.tile_range(bbox, z)
    c0, r0 = max(tx0 * tiles.TILE - X0, 0), max(ty0 * tiles.TILE - Y0, 0)
    c1 = min((tx1 + 1) * tiles.TILE - X0, img.shape[1])
    r1 = min((ty1 + 1) * tiles.TILE - Y0, img.shape[0])
    if c1 <= c0 or r1 <= r0:
        raise SystemExit("图幅与 DEM 范围不重叠")
    img = img[r0:r1, c0:c1]
    X0, Y0 = X0 + c0, Y0 + r0
    # 节点像元坐标按整幅图读取，裁剪后同步平移
    crop_off = (c0, r0)
else:
    crop_off = (0, 0)

river = rg.largest(rg.color_mask(img, "blue", smin=a.blue_smin), n=a.rivers, by=a.river_rank)
rlon, rlat = rg.mask_lonlat(river, z, X0, Y0)
corr, rep = rg.fit(rlon, rlat, water, grid)
lat_lo, lat_hi = rep["lat_range"]

print(f"东西向平均偏差（校正前）{rep['dx_mean_before']:.0f} m，南北平移 {rep['dy_m']:.0f} m")
print(f"控制点 {rep['n_ctrl']} 个，拟合 RMSE {rep['rmse_ctrl']:.0f} m")
print(f"检查点 {rep['n_chk']} 个，RMSE {rep['rmse_chk']:.0f} m，中位数 {rep['median_chk']:.0f} m")
print(f"校正后河道像元到 DEM 江面距离中位数 {rep['river_median_dist']:.0f} m")

# 道路中线
wp = pd.read_csv(a.nodes_px)
if wp[["px", "py"]].isna().any().any():
    raise SystemExit(f"{a.nodes_px} 里还有节点没填像元坐标")
red = rg.color_mask(img, "red", smin=a.red_smin)
wxy = wp[["px", "py"]].to_numpy(float) - np.array(crop_off)
if (wxy < 0).any() or (wxy[:, 0] >= img.shape[1]).any() or (wxy[:, 1] >= img.shape[0]).any():
    raise SystemExit(f"{a.nodes_px} 里有节点落在 DEM 范围之外")
# 节点应落在红色道路上；偏离较远通常是像元坐标读错（如行列颠倒、没按整幅图读）
far = ndimage.distance_transform_edt(~red)[wxy[:, 1].round().astype(int), wxy[:, 0].round().astype(int)]
for nm, d in zip(wp.name, far):
    if d > 5:
        print(f"[警告] 节点 {nm} 距最近的红色道路像元 {d:.0f} 像元，请核对 {a.nodes_px}")
px, py = rg.trace_road(red, wxy)
px, py = rg.smooth(px, py)
lon, lat = tiles.px_to_lonlat(px + X0 + 0.5, py + Y0 + 0.5, z)
lon, lat = corr.apply(lon, lat)
out_rng = (lat < lat_lo - 1e-9) | (lat > lat_hi + 1e-9)
if out_rng.any():
    print(f"[警告] 参照道路有 {out_rng.mean():.0%} 的点落在河道控制范围（{lat_lo:.3f}~{lat_hi:.3f}°N）之外，"
          "东西向改正为多项式外推，结果不可靠")
pd.DataFrame(dict(lon=lon, lat=lat)).to_csv(os.path.join(a.out, "ref_road.csv"), index=False)

nd = wp[wp.is_node == 1]
nlon, nlat = tiles.px_to_lonlat(nd.px.to_numpy() - crop_off[0] + X0 + 0.5,
                                nd.py.to_numpy() - crop_off[1] + Y0 + 0.5, z)
nlon, nlat = corr.apply(nlon, nlat)
mn = pd.DataFrame(dict(name=nd.name.to_numpy(), lon=nlon, lat=nlat))
mn.to_csv(os.path.join(a.out, "map_nodes.csv"), index=False)

proj = LocalXY(grid.lons.mean(), grid.lats.mean())
xy = np.c_[proj.fwd(lon, lat)]
print(f"参照道路全长 {np.hypot(*np.diff(xy, axis=0).T).sum() / 1000:.1f} km")

known = pd.read_csv(a.nodes).set_index("name")
if "拉鲊" in known.index and "拉鲊" in set(mn.name) and not known.loc["拉鲊", ["lon", "lat"]].isna().any():
    k = known.loc["拉鲊"]
    m = mn.set_index("name").loc["拉鲊"]
    d = np.hypot(*(np.r_[proj.fwd(m.lon, m.lat)] - np.r_[proj.fwd(k.lon, k.lat)]))
    print(f"图上拉鲊渡口端与已知坐标相距 {d / 1000:.2f} km")
    rep["lazha_check_m"] = float(d)

save_json(os.path.join(a.out, "registration.json"), rep)

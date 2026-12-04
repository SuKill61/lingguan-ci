# DEM：Terrarium 瓦片拼接后重采样到 1 弧秒经纬度网格
import numpy as np
from scipy import ndimage

from . import tiles
from .geo import ARCSEC, Grid

TERRARIUM = "https://s3.amazonaws.com/elevation-tiles-prod/terrarium/{z}/{x}/{y}.png"


def decode_terrarium(rgb):
    rgb = rgb.astype(np.float64)
    return rgb[..., 0] * 256.0 + rgb[..., 1] + rgb[..., 2] / 256.0 - 32768.0


def build_dem(bbox, z=13, step=ARCSEC, cache_dir="cache/terrarium", url=TERRARIUM):
    west, south, east, north = bbox
    img, (X0, Y0) = tiles.mosaic(bbox, z, url, cache_dir)
    elev = decode_terrarium(img)

    nrow = int(round((north - south) / step))
    ncol = int(round((east - west) / step))
    grid = Grid(west, north, step, nrow, ncol)
    lon, lat = np.meshgrid(grid.lons, grid.lats)
    px, py = tiles.lonlat_to_px(lon, lat, z)
    # 双线性重采样；像元中心在 +0.5 处
    dem = ndimage.map_coordinates(elev, [py - Y0 - 0.5, px - X0 - 0.5], order=1, mode="nearest")
    return dem, grid


def water_mask(dem, level=975.0, min_cells=500):
    """低于 level 的连片栅格作为江面，去掉零星洼地"""
    low = dem < level
    lab, n = ndimage.label(low, structure=np.ones((3, 3)))
    if n == 0:
        return low
    size = ndimage.sum(low, lab, index=np.arange(1, n + 1))
    keep = np.r_[False, size >= min_cells]
    return keep[lab]

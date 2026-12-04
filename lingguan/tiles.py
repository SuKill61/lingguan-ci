# XYZ 瓦片（Web Mercator）的下载、拼接与像元坐标换算
import os
import time
import urllib.request

import numpy as np
from PIL import Image

TILE = 256


def lonlat_to_px(lon, lat, z):
    """经纬度 -> 第 z 级全球像元坐标"""
    n = TILE * 2 ** z
    lat = np.deg2rad(np.asarray(lat, float))
    x = (np.asarray(lon, float) + 180.0) / 360.0 * n
    y = (1.0 - np.log(np.tan(lat) + 1.0 / np.cos(lat)) / np.pi) / 2.0 * n
    return x, y


def px_to_lonlat(x, y, z):
    n = TILE * 2 ** z
    lon = np.asarray(x, float) / n * 360.0 - 180.0
    lat = np.rad2deg(np.arctan(np.sinh(np.pi * (1 - 2 * np.asarray(y, float) / n))))
    return lon, lat


def tile_range(bbox, z):
    west, south, east, north = bbox
    x0, y0 = lonlat_to_px(west, north, z)
    x1, y1 = lonlat_to_px(east, south, z)
    return (int(x0 // TILE), int(y0 // TILE),
            int(x1 // TILE), int(y1 // TILE))


def get_tile(url_tpl, z, x, y, cache_dir, retry=3):
    path = os.path.join(cache_dir, str(z), str(x), f"{y}.png")
    if not os.path.exists(path):
        os.makedirs(os.path.dirname(path), exist_ok=True)
        url = url_tpl.format(z=z, x=x, y=y)
        for k in range(retry):
            try:
                urllib.request.urlretrieve(url, path)
                break
            except Exception:
                if k == retry - 1:
                    raise
                time.sleep(2)
    return np.asarray(Image.open(path).convert("RGB"))


def mosaic(bbox, z, url_tpl, cache_dir):
    """返回拼接后的 RGB 数组和左上角全球像元坐标 (X0, Y0)"""
    tx0, ty0, tx1, ty1 = tile_range(bbox, z)
    nx, ny = tx1 - tx0 + 1, ty1 - ty0 + 1
    out = np.zeros((ny * TILE, nx * TILE, 3), np.uint8)
    for j in range(ny):
        for i in range(nx):
            t = get_tile(url_tpl, z, tx0 + i, ty0 + j, cache_dir)
            out[j * TILE:(j + 1) * TILE, i * TILE:(i + 1) * TILE] = t
    return out, (tx0 * TILE, ty0 * TILE)

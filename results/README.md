# results/：随仓库发布的中间数据

这些文件由 `python run_all.py --data ../lingguan_data` 生成后复制到这里，供读者跳过 DEM 读取、地图配准和通道计算，直接复核表 4–6、图 4 和敏感性分析：

| 文件 | 生成脚本 | 用途 |
| --- | --- | --- |
| `ref_road.csv` | run_register.py | 校正后的 1940 年代参照道路（推定线） |
| `registration.json` | run_register.py | 配准校正结果（正文第四节（一）） |
| `h_mc.csv` | run_corridor.py | 各容差下的蒙特卡洛落入比例 h（表5、表6、敏感性分析） |
| `backtest.json` | run_corridor.py | 回测与稳健性检验（表6） |
| `frac_eps.csv` | run_corridor.py | 落入比例与直线基线（图4） |

生成条件：数据包 `lingguan_data`（DEM `DEM_30m_study_area_int16.tif`，AMS 拼接图 `AMS_L500_1940s_z12.tif`），配准参数 `--blue-smin 0.12 --rivers 4 --river-rank extent`，其余参数见 `lingguan/params.py`（随机种子 1941，蒙特卡洛 40 次）。

读取顺序：脚本先找 `out/` 下本地生成的文件，找不到时自动改用本目录。重新运行 `run_all.py` 会自动与本目录核对。

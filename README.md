# 古道线路复原的可信度分层方法：计算代码与证据表

论文《古道线路复原的可信度分层方法——以零关古道攀枝花拉鲊至平地段为例》的配套代码，包括 AMS 地形图配准、双向各向异性最小成本通道、回测与留一法、路段可信度指数（CI）与分级、参数敏感性分析。

计算环境为 Python 3.12，最短路径用 SciPy 1.18.1 稀疏图的 Dijkstra 算法。依赖见 `requirements.txt`。

## 数据

本仓库的计算结果（`results/`）由随论文整理的数据包 `lingguan_data` 离线算得，用到其中两个文件：`dem/DEM_30m_study_area_int16.tif`（Terrarium 瓦片拼接重采样的 1 弧秒 DEM，EPSG:4326）与 `maps/AMS_L500_1940s_z12.tif`（AMS L500 拼接图，EPSG:3857，z12，像元 38.2 m）。两者都带 GeoTIFF 地理参考，脚本直接读取，无需联网。也可以按下面的说明从原始来源重新获取：

- DEM：AWS 开放数据计划的 Terrarium 高程瓦片（研究区底源为 SRTM），`run_dem.py` 自动下载、拼接并重采样为 1 弧秒网格。
- 历史地图：美国陆军制图局（U.S. Army Map Service）Series L500《China 1:250,000》地形图，研究区所在图幅为 NG 47-8（北纬 26°–27°、东经 100°30′–102°）。扫描图可从以下两处获取：
  - 得克萨斯大学 Perry-Castañeda 图书馆：<https://maps.lib.utexas.edu/maps/china.html> → “1:250,000 - China - Topographic Maps (China Series) U.S. Army Map Service, Series L500”，在索引图中点选 NG 47-8 下载 jpg；
  - 哈佛地理空间库（已地理配准的栅格）：<https://hgl.harvard.edu/>，检索 `harvard-ams7810-s250-u54-ng47-8`。

  下载后有两种用法：把图幅拼成 png 并写出瓦片原点 json，用 `--map ams.png --meta ams.json`；或者自己把图切成 XYZ 瓦片后用 `--url` 给出地址。`--meta` 的格式为 `{"z": 13, "X0": <左上角瓦片列号×256>, "Y0": <左上角瓦片行号×256>}`。已带 EPSG:3857 地理参考的 GeoTIFF 可直接 `--map xxx.tif`，不需要 `--meta`。
- `data/evidence.csv`：证据表。
- `data/nodes.csv`：锚点与留一法节点的坐标和误差半径。拉鲊为已知坐标（r=300 m），其余为配准后的图上节点（r=1000 m），坐标取自 `run_register.py` 输出的 `out/map_nodes.csv`。
- `data/map_nodes_px.csv`：图上节点在拼接图上的像元坐标，按道路走向排列，用于跟踪参照道路。

证据表字段：

| 字段 | 含义 |
| --- | --- |
| id, name | 证据编号、名称 |
| kind | 类型：road 路体/桥基，stele 碑刻，survey_map 实测地形图道路，station 驿站聚落，mileage 文献里程，toponym 交通地名，oral 口述；节点另有 ferry、settlement |
| channel | node 节点证据（放锚点），segment 路段证据（进 CI），reference 回测参照线（只进 κ），background 背景资料 |
| segment | 所属路段 |
| same_src | 同源合并组，组内取 w 较高者 |
| same_obj | 同物合并组，组内取单项贡献较高者；与节点同组的路段证据按位置去重剔除 |
| lon, lat, r_m | 坐标与误差半径（m） |
| d_m | 到推定线的距离（m）。有坐标的证据一律由脚本按坐标重算，此列只在证据没有坐标时作人工补充值 |
| year_from, year_to | 证据所指年代 |
| w | 基准权重，为空时按 kind 取表 3 的值 |
| gamma_qing, gamma_minguo | 各目标断代下的 γ |

## 节点与证据坐标的来源

以下几处数据缺失时脚本会直接报错退出，不会静默跳过。仓库中已填好，来源如下：

- `data/map_nodes_px.csv`：拉鲊、老王庙、迤沙拉、平地 4 个节点在 AMS 拼接图（`AMS_L500_1940s_z12.tif`，整幅像元坐标）上的位置，取图上注记圆圈并吸附到最近的红色道路像元（吸附距离 4–7 像元，约 160–280 m）。
- `data/nodes.csv`：拉鲊为已知坐标（101.925972°E，26.362228°N）；其余 3 个取 `run_register.py` 输出的 `out/map_nodes.csv` 中配准后的坐标。
- `data/evidence.csv`：E01 茶马古道平地段在名录中只记到乡镇级，坐标取平地镇（坪地街）图上节点的配准后位置，r 按聚落范围取 1000 m。d_m 由 `run_ci.py` 按坐标到推定线的距离自动计算，不手填。

## 运行

### 一键运行（Windows / macOS / Linux ）

```
pip install -r requirements.txt
python run_all.py --data ../lingguan_data
```

`--data` 指向论文数据包 `lingguan_data`（含 `dem/` 与 `maps/`）。脚本按下文顺序依次运行全部步骤（约 1 分钟），最后把 `out/` 中的 5 个中间文件与 `results/` 逐项核对（数值容差 1e-6），不一致时以非零退出码结束。修改了数据或参数、需要更新发布结果时加 `--update`。只复核 CI 与敏感性用 `python run_all.py --ci-only`。

### 离线运行（逐步执行，使用数据包 lingguan_data）

```
pip install -r requirements.txt

python run_dem.py --tif ../lingguan_data/dem/DEM_30m_study_area_int16.tif
python run_register.py --map ../lingguan_data/maps/AMS_L500_1940s_z12.tif \
       --blue-smin 0.12 --rivers 4 --river-rank extent
# 把 out/map_nodes.csv 中配准后的节点坐标填入 data/nodes.csv（仓库中已填好）
python run_corridor.py
python run_ci.py
python run_sens.py
python scenarios.py
python plot_fig4.py
```

三个配准参数的理由：数据包中的 z12 扫描图上金沙江为浅蓝色，江面像元饱和度中位数约 0.15，低于默认阈值 0.30，故取 `--blue-smin 0.12`（取 0.15 时配准结果相差约 30 m）；图上江线被图廓线和注记切成 4 段，而江东岸另有一处较大的蓝色湖塘色块，按像元数取前 4 段会把湖塘选入、漏掉一段江线，因此按延伸长度排序（`--river-rank extent`）。`run_register.py` 读取 GeoTIFF 时由地理参考自动推出瓦片原点，不需要 `--meta`；并按覆盖 DEM 的整块瓦片裁图，与 `--url` 模式一致。

### 联网运行（重新下载 DEM 与地图瓦片）

```
python run_dem.py --bbox 101.74 26.16 101.97 26.40
python run_register.py --map ams.png --meta ams.json      # 或 --url "https://.../{z}/{x}/{y}.png"
```

之后同上。`run_corridor.py` 在 40 次锚点扰动下要做约 160 次全区 Dijkstra。

## 只复核 CI 与敏感性（不跑 DEM 和通道）

仓库在 `results/` 中随附了作者运行得到的 `ref_road.csv`、`h_mc.csv`、`backtest.json`、`frac_eps.csv`、`registration.json`。本地没有 `out/` 时，`run_ci.py`、`run_sens.py`、`scenarios.py`、`plot_fig4.py` 会自动改用这些文件：

```
python run_ci.py
python run_sens.py
python scenarios.py
python plot_fig4.py
```

## 脚本与论文图表对照

| 命令 | 主要输出 | 对应论文内容 |
| --- | --- | --- |
| `python run_dem.py --bbox ...` | `out/dem.npz` | 第二节 DEM，表1 |
| `python run_register.py ...` | `registration.json`、`ref_road.csv`、`map_nodes.csv` | 第四节（一）配准数字（河道距离中位数 62 m，控制点 RMSE 327 m，检查点 RMSE 432 m，拉鲊核对 1.04 km），图2 |
| `python run_corridor.py` | `table6.csv`、`backtest.json`、`h_mc.csv`、`frac_eps.csv`、`loo.csv`、`corridor_S*.npz` | 表6；第四节（三）的单线偏离、直线基线、留一法（5% 容差下迤沙拉距通道 2.9 km）；图3 通道 |
| `python run_ci.py` | `segments_*.csv`、`links_*.csv`、`evidence_screened_*.csv` | 表4（单项值）、表5（CI 与等级） |
| `python run_sens.py` | `sens_runs.csv`、`sens_summary.csv` | 第四节（三）敏感性段落中 243 种组合的各级计数和 CI 四分位数 |
| `python scenarios.py` | 屏幕输出 | 第四节（二）重复计数对照（0.519），（四）清初 1644 年口径（0.156）、升级所需条件（0.803、κ≥0.944） |
| `python plot_fig4.py` | `fig4.png` | 图4 |

## 输出（out/）

- `registration.json`：配准校正结果（南北平移量，控制点和检查点 RMSE，河道距离中位数，拉鲊核对距离）
- `ref_road.csv`：校正后的参照道路
- `table6.csv`、`backtest.json`：回测与稳健性检验（表 6）
- `frac_eps.csv`：各成本函数、各容差下的落入比例及直线基线（图 4）
- `h_mc.csv`、`mc_runs.csv`：蒙特卡洛落入比例
- `corridor_S*.npz`：5% 通道与各容差的概率通道
- `loo.csv`：留一法
- `segments_<版本>.csv`、`links_<版本>.csv`、`evidence_screened_<版本>.csv`：路段表、关联表和带去向标记的证据表，同名版本已存在时不覆盖
- `sens_runs.csv`、`sens_summary.csv`：243 种参数组合

## 几点约定

- 江面取 DEM 中低于 975 m 的连片栅格，不可通行；|s|>1 的边截断。
- 表6 中“通道内低于 1000 m 栅格比例”是描述通道贴近江岸程度的统计量，统计的是通道内高程低于 1000 m 的（可通行）栅格；它与上面 975 m 的江面阈值不是同一个参数，改动其中一个不影响另一个。
- 正反两向通道默认取并集（`--how union`），即 a→b 或 b→a 任一方向在容差内的栅格都算通道。
- 推定线取两锚点之间的参照道路段，落入比例按沿线 10 m 等距取样计算。
- 敏感性分析中权重放大后以 1 为上限。
- 锚点扰动在误差圆内均匀取点，随机种子见 `lingguan/params.py`。

也可以不读 h_mc.csv，直接给 h：

```
python run_ci.py --h S1=0.784 S2=0.867
python scenarios.py --h S1=0.784 S2=0.867
```

## 许可与引用

代码以 MIT 许可发布（见 `LICENSE`）。引用信息见 `CITATION.cff`。

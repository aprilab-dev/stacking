# stacking

从多对已地理编码的 InSAR 视线向（LOS）位移 GeoTIFF 估计**相对年平均形变速率**。支持不同时间基线、逐像元缺测、稳定参考区筛选、稳健估计、异常观测剔除和可选的地形主动叠掩掩膜。

一次处理一个图幅。主成果为 `stacking/velocity.tif`（mm/年）；开启叠掩后另存 `layover/velocity_masked.tif`。正负号沿用输入的 LOS 约定。本程序不执行 SAR 配准、干涉或解缠，也不反演逐日期累计位移序列。

## 快速开始

在已安装 Conda 的终端中，进入仓库根目录。以下命令以 Linux 为例。

```bash
conda env create -f environment.yml
conda activate stacking
python main.py --help
cp templates/stacking.parms templates/local.parms
```

1. 将位移数据放在 `data/pairs/`，或编辑 `templates/local.parms` 中的 `paths.input`。输入目录结构见下文。
2. 将 `paths.output` 指向一个**尚未创建**的目录。默认写入仓库下的 `results/run_001/`。输入已严格同网格时，将 `alignment.enabled` 设为 `false`。
3. 执行下列命令。运行结束后检查 `SUCCESS.txt` 中的成果路径，并查看 `stacking/summary.md` 和 `stacking/preview.png`。

```bash
python main.py templates/local.parms
```

不传参数时读取 [templates/stacking.parms](templates/stacking.parms)。配置使用 UTF-8 JSON，布尔值写为 `true` 或 `false`，空值写为 `null`。请保留全部字段，不加注释。**相对路径从参数文件所在目录解析**。例如模板中的 `../data/pairs` 对应仓库根目录下的 `data/pairs`。建议将机器专用配置保存在 `templates/local.parms`，该文件已列入 Git 忽略规则。

环境文件从 conda-forge 安装 Python、NumPy、Numba、Rasterio 和 Matplotlib。无需安装完整的 TERESA。首次运行时 Numba 会编译计算函数。修改环境文件后可执行 `conda env update -n stacking -f environment.yml`。

## 文件结构

```text
stacking/
├── main.py                    # 命令行入口和流程控制
├── environment.yml            # Conda 环境
├── templates/
│   └── stacking.parms         # 通用参数模板
├── los_stack/
│   ├── __init__.py
│   ├── config.py              # 参数解析、路径处理和校验
│   ├── align.py               # LOS 网格对齐
│   ├── stacking.py            # 配对读取、参考区、速率估计、统计与绘图
│   └── layover.py             # 顶底倒置掩膜与掩膜前后对比
├── .gitignore
└── README.md
```

## 输入数据

每个日期对包含一张单波段 LOS **位移**图，像元值以米为单位。文件夹使用 `YYYYMMDD_YYYYMMDD` 命名，较早日期在前。以下仅展示目录格式，仓库不含实测数据。

```text
data/pairs/
├── pair_selection.csv                          # 可选
├── 20240101_20240129/slave/geocoded/los_displacement.tif
├── 20240129_20240226/slave/geocoded/los_displacement.tif
└── 20240101_20240226/slave/geocoded/los_displacement.tif
```

- 输入应来自同一观测几何并采用一致的位移符号，具备有效 CRS 和仿射变换。数据集级 `units` 标签应为 `m`、`meter`、`meters`、`metre` 或 `metres`。毫米值先除以 1000；弧度相位须先转换成 LOS 位移。单改标签不会转换数值。
- 无效观测使用 NoData、有效性掩膜或 NaN。未标记的 0 是真实零位移。当前算法不读取相干性图。
- 输入可直接指向日期对目录的父目录，也可指向包含 `workspace/pairs/` 或 `pairs/` 的项目。建议直接指定要用的那一组日期对。
- 清单优先级为 `paths.pair_list`（每行一个日期对名）、输入目录中的 `pair_selection.csv`、自动发现日期对目录。CSV 至少包含以下两列，仅使用 `status` 恰为 `selected` 的行。之后再应用 `max_days`。

```csv
name,status
20240101_20240129,selected
20240129_20240226,selected
20240101_20240226,excluded
```

默认至少需要两对数据；参考区还需足够的空间覆盖。少于 5 次有效观测时，默认不执行逐像元硬剔除。

## 处理步骤

1. **选择与对齐。** 从日期名计算实际历时，以 365.25 天为一年。开启对齐后，按各方向分辨率中位数和并集范围建立网格，最近邻重采样。要求同一 CRS、正北向及公共交集。关闭对齐时，所有栅格的 CRS、尺寸和仿射变换须一致。
2. **稳定参考。** 以高覆盖区域中位数作初始偏移。根据稳健速率、保留观测残差、前后分组速率及邻域趋势筛选相对稳定区。合格区块不足时加密采样。留出部分区块用于内部复核，用其余块的中位数估计各对参考偏移。
3. **逐像元拟合。** 忽略缺测及其对应历时。默认从时间加权的速率中位数开始，通过 Huber 迭代降低大残差的影响。启用硬剔除时，根据 MAD 稳健尺度识别严重异常观测，剔除一次后重新拟合。剩余对数不足的像元不输出速率。
4. **可选主动叠掩。** 在 DEM 原始网格上计算近距到远距方向的坡角。坡角大于入射角时标记为顶底倒置。此步骤只作用于已生成的速率图，不改变选点或拟合，也不识别雷达阴影和被动叠掩。
5. **输出与检查。** 保存参数快照、栅格、统计表和可选的固定色标图。成功后写入 `SUCCESS.txt`。

## 运行模式

| 目标 | 输入参数 | alignment.enabled | stacking.enabled | layover.enabled | visualization.enabled |
|---|---|---|---|---|---|
| 默认流程 | paths.input | true | true | false | true |
| 已对齐数据并加掩膜 | paths.input | false | true | true | true |
| 仅对已有速率图加掩膜 | paths.existing_result | 忽略 | false | true | false |
| 仅重绘已有结果 | paths.existing_result | 忽略 | false | false | true |

若关闭 Stacking，`paths.existing_result` 要指向**包含 velocity.tif 的目录**，例如 `../results/run_001/stacking`。重绘 RMSE 还需要同目录的 `residual_rms.tif`。请给本次运行另设输出目录。

## 参数说明

### 路径、对齐与估计

| 参数 | 默认值 | 说明 |
|---|---|---|
| paths.input / output | ../data/pairs / ../results/run_001 | 输入根目录与新输出根目录 |
| paths.existing_result | null | 跳过 Stacking 时读取的结果目录 |
| paths.los_file | slave/geocoded/los_displacement.tif | 相对每个日期对目录的文件路径 |
| paths.pair_list / max_days | null / null | 可选配对清单；最大时间基线（天） |
| alignment.enabled / max_pixels | true / 100000000 | 是否对齐；并集网格像元数上限 |
| stacking.enabled / method | true / robust_stack | 是否估计速率；可选 stack、ls、robust_stack、robust_ls |
| stacking.min_pairs / min_fraction | null / 0.5 | 未指定对数时取 `max(2, ceil(输入对数 × min_fraction))`；显式指定对数会覆盖比例规则 |

`stack` 为位移和除以历时和，`ls` 为过原点最小二乘。带 `robust_` 前缀的两种方法分别在上述估计中引入稳健权重。普通方法的最终拟合不做稳健降权及硬剔除。

### 稳定参考区（reference）

| 参数 | 默认值 | 说明 |
|---|---|---|
| enabled | true | 仅在各对已统一参考时关闭 |
| box / exclude_boxes | null / [] | 单个候选框及多个排除框。EPSG:4326，顺序为西、南、东、北，单位为度 |
| reference_samples / min_reference | 250000 / 10 | 初始目标采样数及高覆盖候选点数下限 |
| ref_strides / ref_radii_px | [7,5,3] / [10,20] | 仅尝试小于初始间隔的步长；邻域半径以原网格像元计 |
| ref_valid / max_ref_reject | 0.90 / 0.20 | 候选点有效率下限及允许的异常观测比例上限 |
| ref_speed / ref_half_speed | 5 / 20 | 全期及按日期对排序后前后两组的绝对速率上限（mm/年） |
| ref_rms | 6 | 保留观测位移残差 RMS 上限（mm） |
| block / min_points / min_blocks | 9 / 6 / 6 | 抽样区块边长、每块最少候选点、留出后最少参考块 |
| local_trend / neighbor_med / neighbor_p85 | 2 / 9 / 20 | 邻域速率中位数绝对值、块内绝对速率中位数和 P85 上限（mm/年） |
| support_valid / support_fraction | 0.7 / 0.65 | 邻域样点有效率下限及支持点占比下限 |
| holdout_interval / min_pair_blocks | 5 / 3 | 每隔多少块留出一块；每个干涉对至少需要的参考块数 |

### 异常观测（robust）

| 参数 | 默认值 | 说明 |
|---|---|---|
| reject_outliers | true | 参考初筛和稳健拟合中的硬剔除开关。关闭后 Huber 降权仍生效 |
| outlier_sigma / min_clip_n | 3.5 / 5 | 硬剔除阈值倍数及启动硬剔除的最少有效观测数 |
| huber_k / min_scale | 1.5 / 2 | Huber 阈值系数和残差尺度下限（mm） |
| iterations / tol | 12 / 0.01 | 最大迭代次数和速率变化收敛阈值（mm/年） |

### 地形掩膜（layover）

默认 `enabled=false`，此时无需 DEM 和轨道文件。启用时，`dem` 指向以米为单位的高程栅格，DEM 与速率图均须为北向上、单波段 EPSG:4326。两种几何输入选择一种。

- `geometry="orbit"`：将 `res` 指向含轨道状态向量的 DORIS `master.res`。使用 WGS84 椭球高。仅对同轨且观测几何相近的数据采用代表性轨道。
- `geometry="manual"`：`incidence` 填入射角常数（0 到 90 度之间）或角度栅格路径；`heading` 填卫星飞行航向角，正北起顺时针；`side` 为 `right` 或 `left`。仅有升降轨名称不足以确定航向。

下面是手动模式的局部配置示例，角度须替换为实际值。

```json
{
"layover": {
    "enabled": true,
    "dem": "../data/dem.tif",
    "geometry": "manual",
    "res": null,
    "incidence": 30,
    "heading": 349,
    "side": "right"
}
}
```

### 绘图与资源

| 参数 | 默认值 | 说明 |
|---|---|---|
| visualization.enabled / dpi | true / 220 | PNG 开关与输出分辨率 |
| visualization.velocity_limit / velocity_cmap | 100 / jet_r | 速率固定为 ±100 mm/年 |
| visualization.rmse_limit / rmse_cmap | 200 / viridis | 位移残差固定为 0–200 mm |
| runtime.threads / cache_mb | 4 / 128 | 计算线程数及 GDAL 缓存（MiB） |

## 输出与质量检查

输出根目录含 `run.parms` 和 `SUCCESS.txt`。前者会记录解析后的本地路径，后者记录主成果路径。对齐副本位于 `aligned/pairs/`。下列文件按启用的模块生成。

| stacking/ 下的文件 | 含义 |
|---|---|
| velocity.tif | 相对 LOS 速率，mm/年 |
| count.tif、sum_days.tif | 剔除前的有效对数及累加历时（天），重叠时间段会重复计入 |
| final_count.tif、outlier_count.tif、outlier_fraction.tif | 保留对数、剔除数量及其占初始有效观测的比例 |
| downweight_fraction.tif | 保留观测中超过最终 Huber 阈值的比例 |
| residual_rms.tif、inlier_rms.tif、clipped_rms.tif | 全观测、保留观测及截断残差 RMS，均为 mm |
| reference_samples.tif、reference_blocks.csv | 参考样本分布（1 参考、2 留出）及区块统计 |
| pairs.csv、pair_quality.csv | 使用的配对、参考偏移、源文件路径及逐对异常统计 |
| preview.png、rmse.png、summary.md | 速率图、位移残差图和统计摘要。色标不裁剪 GeoTIFF 数值 |

仅重绘时图片写入 `maps/`。启用地形掩膜后，`layover/` 中含 `velocity_masked.tif`、`layover_mask.tif`、`incidence.tif`、`layover_margin.tif`（坡角减入射角，度）、`summary.json` 和可选的 `comparison.png`。掩膜值 0 表示未判定主动叠掩，1 表示主动叠掩，255 表示几何未知。仅保留掩膜为 0 的有效速率。

首先核对配对清单、参考区分布和留出块，再对照有效观测数量、异常比例及全观测残差。不同图幅应统一参考后再比较。真实的季节性变化或突发形变也可能被降权或剔除；残差减小不能替代外部控制点验证。

## 常见问题

- **Grid mismatch**：检查坐标系、栅格尺寸和起点。原投影一致且有公共覆盖时可开启对齐。
- **Expected single-band metres**：检查波段数、实际单位和数据集级 `units` 标签。
- **Insufficient stable reference**：检查低质量配对、覆盖范围和排除框，优先选择已知稳定区。
- **输出目录已存在**：换一个新的 `paths.output`。运行中断后若没有 `SUCCESS.txt`，请检查日志和中间结果。


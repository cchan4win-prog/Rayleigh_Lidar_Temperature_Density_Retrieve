# ERA5 Model Level Height Toolkit

这是一个用于将 ERA5 L137 model level 转换为压力、位势高度和几何高度的小工具包。

它适用于从 CDS/MARS 下载的 ERA5 model level 数据，输入温度、比湿、地表气压对数和地表位势，按 ECMWF 的静力积分方法计算每个 model level 对应的真实高度近似值。

## 功能

工具会输出三个主要变量：

- `p_full`：full model level 上的压力，单位 Pa
- `z_full`：full model level 上的位势高度，单位 m
- `h_full`：full model level 上的几何高度，也就是近似真实海拔高度，单位 m

其中：

- `z_full` 是位势除以标准重力加速度得到的位势高度；
- `h_full` 是在球形地球近似下由位势高度换算得到的几何高度。

## 计算原理

ERA5 model level 是混合 sigma-pressure 坐标。半层压力由 A/B 系数和地表气压决定：

```text
p_half = A + B * sp
sp = exp(lnsp)
```

然后利用温度 `t` 和比湿 `q` 计算虚温：

```text
Tv = T * (1 + 0.608 * q)
```

从地表位势 `z` 开始，利用静力平衡从地面向上积分位势：

```text
dphi = Rd * Tv * ln(p_lower / p_upper)
```

再将 full level 位势转换为高度：

```text
z_full = phi_full / g0
h_full = Re * z_full / (Re - z_full)
```

这里：

- `Rd = 287.058 J kg-1 K-1`
- `g0 = 9.80665 m s-2`
- `Re = 6.371e6 m`

一个容易出错的细节是最顶层。ERA5 顶部半层压力为 0，ECMWF 官方算法对最顶层 full level 使用：

```text
alpha = ln(2)
```

本工具已经包含这个修正。若误用 `alpha = 1`，model level 1 的高度会明显偏高。

## 文件结构

```text
.
├── README.md
├── requirements.txt
├── .gitignore
└── era5_ml_height_toolkit
    ├── __init__.py
    ├── compute_heights.py
    └── download_era5.py
```

各文件用途：

- `era5_ml_height_toolkit/compute_heights.py`  
  低内存分块计算脚本，用于从 NetCDF 输入文件生成高度文件。

- `era5_ml_height_toolkit/download_era5.py`  
  CDS API 下载示例，用于下载高度计算所需的 ERA5 变量。

- `requirements.txt`  
  Python 依赖列表。

## 需要的 ERA5 变量

高度转换需要以下变量：

| 变量 | ERA5 param | 含义 | 维度 |
|---|---:|---|---|
| `t` | `130` | 温度 | model levels 1 到 137 |
| `q` | `133` | 比湿 | model levels 1 到 137 |
| `lnsp` | `152` | 地表气压对数 | 通常取 model level 1 |
| `z` | `129` | 地表位势 | 通常取 model level 1 |

注意：ERA5 的 `z` 变量是位势，单位是 `m2 s-2`，不是已经除以重力加速度后的位势高度。

## 安装依赖

```bash
pip install -r requirements.txt
```

## 推荐用法：在代码开头填写路径

如果你习惯在编译器或 IDE 里直接运行脚本，可以直接修改脚本开头的配置区。

### 1. 下载数据

打开：

```text
era5_ml_height_toolkit/download_era5.py
```

修改文件开头的配置：

```python
DATE_RANGE = "2014-09-01/to/2014-11-01"
AREA = "39/112/38/113"
GRID = "1/1"
TQ_OUT = r"C:\JOBS\era5\2014\era5_tq_ml_201409-201411.nc"
SURFACE_OUT = r"C:\JOBS\era5\2014\era5_z_lnsp_201409-201411.nc"
```

然后直接运行 `download_era5.py`。脚本会分别请求：

- `130/133`：所有 model levels 上的温度和比湿；
- `129/152`：地表位势和地表气压对数。

### 2. 计算高度

打开：

```text
era5_ml_height_toolkit/compute_heights.py
```

修改文件开头的配置：

```python
T_FILE = r"C:\JOBS\era5\2014\era5_tq_ml_201409-201411.nc"
Q_FILE = r"C:\JOBS\era5\2014\era5_tq_ml_201409-201411.nc"
LNSP_FILE = r"C:\JOBS\era5\2014\era5_z_lnsp_201409-201411.nc"
Z_FILE = r"C:\JOBS\era5\2014\era5_z_lnsp_201409-201411.nc"
OUT_FILE = r"C:\JOBS\era5\2014\era5_real_heights_201409-201411.nc"

T_VAR = "t"
Q_VAR = "q"
LNSP_VAR = "lnsp"
Z_VAR = "z"

USE_Q = True
CHUNK_TIME = 10
```

然后直接运行 `compute_heights.py`。

如果想用干空气近似，把：

```python
USE_Q = False
```

这会令 `q = 0`，不再读取 `Q_FILE`。

## 命令行用法，可选

脚本也保留了命令行参数。如果你提供命令行参数，命令行参数会覆盖开头配置。

使用 CDS API 下载 2014 年 9 月 1 日到 2014 年 11 月 1 日、区域 `39/112/38/113`、分辨率 `1/1` 的数据：

```bash
python era5_ml_height_toolkit/download_era5.py \
  --date 2014-09-01/to/2014-11-01 \
  --area 39/112/38/113 \
  --grid 1/1 \
  --tq-out era5_tq_ml.nc \
  --surface-out era5_z_lnsp.nc
```

### 命令行计算高度

如果 `t` 和 `q` 在同一个文件中：

```bash
python era5_ml_height_toolkit/compute_heights.py \
  --t-file era5_tq_ml.nc \
  --q-file era5_tq_ml.nc \
  --lnsp-file era5_z_lnsp.nc \
  --z-file era5_z_lnsp.nc \
  --out-file era5_ml_heights.nc \
  --chunk-time 10
```

如果希望使用干空气近似，即令 `q = 0`：

```bash
python era5_ml_height_toolkit/compute_heights.py \
  --t-file era5_t_ml.nc \
  --lnsp-file era5_z_lnsp.nc \
  --z-file era5_z_lnsp.nc \
  --out-file era5_ml_heights_dry.nc \
  --no-q
```

如果变量名不是默认的 `t`、`q`、`lnsp`、`z`，可以手动指定：

```bash
python era5_ml_height_toolkit/compute_heights.py \
  --t-file input_t.nc \
  --q-file input_q.nc \
  --lnsp-file input_lnsp.nc \
  --z-file input_z.nc \
  --out-file heights.nc \
  --t-var t \
  --q-var q \
  --lnsp-var lnsp \
  --z-var z
```

## 输出文件

输出 NetCDF 文件包含：

```text
p_full(valid_time, model_level, latitude, longitude)
z_full(valid_time, model_level, latitude, longitude)
h_full(valid_time, model_level, latitude, longitude)
```

其中 model level 顺序保持 ERA5 原始顺序：

```text
model level 1   = 大气顶附近
model level 137 = 近地面
```

## 注意事项

- `lnsp` 必须是地表气压的自然对数，不能直接传入 surface pressure。
- `z` 必须是 ERA5 的地表位势，单位 `m2 s-2`。
- `q` 会被限制在 `0` 到 `0.05 kg kg-1` 之间，用于避免异常值导致高度积分异常。
- `p_full` 使用相邻半层压力的算术平均，适合作为输出参考压力场；高度计算本身使用的是半层压力。
- `h_full` 是几何高度近似值，假设地球为球体，不考虑重力随纬度和高度的复杂变化。
- 对大范围长时间 ERA5 数据，建议调小 `--chunk-time` 以降低内存占用。

## 参考

计算方法对应 ECMWF/Copernicus 对 ERA5 model level pressure、geopotential、geopotential height 和 geometric height 的说明。

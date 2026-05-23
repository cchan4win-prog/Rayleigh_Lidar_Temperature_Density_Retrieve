# Rayleigh Lidar Temperature Retrieval Toolkit

用于 Licel 光子计数率 TXT 文件的瑞利激光雷达中高层大气密度、温度反演。

核心流程：

1. 读取一个或多个 Licel TXT 文件。
2. 将 Licel MHz 归一化计数率转换为累计光子数。
3. 按时间窗口累计，例如 30 min 窗口、15 min 步长。
4. 按高度窗口累计，例如 225 m 垂直分辨率。
5. 扣除高空背景，计算 SNR 和探测误差。
6. 用参考高度模式大气密度归一化，反演数密度。
7. 以参考高度模式温度为边界，用静力平衡向下积分反演温度。

## 输入文件

支持类似下面格式的 Licel TXT 文件：

```text
PC bits:8
Binwidth:3.750000
Total Shots:48000
Photon Counts Data (counts per bin):

   0.71833    0.021667    0    0.42917
   ...
```

Licel 光子计数通道常见输出不是原始光子数，而是 MHz 计数率。脚本默认按下面公式转换：

```text
photon_counts = licel_value_MHz * total_shots / sampling_rate_MHz
```

例如采集卡 40 MHz、累计 48000 发时：

```text
photon_counts = licel_value_MHz * 1200
```

`Total Shots` 会优先从文件头自动读取。如果文件头没有这个字段，可以手动传入：

```powershell
python rayleigh_temperature_retrieval.py data --channel 2 --shots-per-file 48000
```

## 安装依赖

```bash
pip install -r requirements.txt
```

仅依赖 `numpy`。

## 基本用法

处理一个文件夹，选择第 2 列作为反演通道：

```powershell
python rayleigh_temperature_retrieval.py "C:\path\to\txt_folder" --channel 2 -o output
```

默认参数：

```text
时间累计窗口: 30 min
时间步长: 15 min
原始高度 bin: 从文件头 Binwidth 读取
垂直累计窗口: 225 m
最低反演高度: 20 km
参考高度: 60 km
Licel 采样率: 40 MHz
输入单位: licel_mhz
```

等价显式命令：

```powershell
python rayleigh_temperature_retrieval.py "C:\path\to\txt_folder" `
  --channel 2 `
  --window-minutes 30 `
  --step-minutes 15 `
  --vertical-resolution-m 225 `
  --min-height-km 20 `
  --reference-height-km 60 `
  --sampling-rate-mhz 40 `
  -o output
```

如果文件已经是原始光子数，而不是 Licel MHz 计数率：

```powershell
python rayleigh_temperature_retrieval.py data --channel 2 --input-units counts -o output
```

## 单文件累计时间判断

脚本会按以下顺序判断单个 TXT 文件代表的累计时间：

1. 用户手动指定 `--file-minutes`。
2. 多文件时，由文件名时间戳间隔自动估计。
3. 如果提供 `--laser-repetition-rate-hz`，由 `Total Shots / repetition_rate` 推算。
4. 以上都没有时，默认 1 min。

例如 800 Hz 激光、文件头有 `Total Shots:48000`，单文件时长约 1 min：

```powershell
python rayleigh_temperature_retrieval.py data --channel 2 --laser-repetition-rate-hz 800 -o output
```

## 模式大气文件

可以传入模式大气文件：

```powershell
python rayleigh_temperature_retrieval.py data --channel 2 --model-atmosphere sira86_month.txt -o output
```

模式文件至少 3 列：

```text
height  temperature_K  pressure
```

可选第 4 列为数密度。高度单位可为 km 或 m；压强单位可为 kPa 或 Pa；数密度可为 `cm^-3` 或 `m^-3`，脚本会按数量级自动判断。

如果不提供模式大气，脚本使用 1976 标准大气近似。正式科研处理建议使用对应月份和地点更合适的模式大气或再分析资料。

## 输出

每个时间窗口输出一个 CSV：

```text
height_km
temperature_K
density_m-3
snr
relative_detection_error
density_error_m-3
temperature_error_K
```

误差目前只考虑信号与背景噪声，不包含模式大气误差、瑞利截面误差、气溶胶/Mie 干扰、重叠函数、死时间校正或饱和非线性误差。

## 仿真与检查

生成 60 个 1 min Licel 格式仿真文件：

```powershell
python simulate_rayleigh_photon_files.py -o simulated_photon_files --files 60
```

运行反演：

```powershell
python rayleigh_temperature_retrieval.py simulated_photon_files --channel 2 -o simulated_output
```

汇总 20/30/40/50/60 km 附近的 SNR 和误差：

```powershell
python summarize_retrieval_output.py simulated_output
```

## 注意事项

- 近场饱和或重叠函数未校正时，不建议反演低空；默认跳过 20 km 以下。
- 参考高度必须有足够 SNR。若 60 km 信号太弱，可以降低 `--reference-height-km`，例如 45 或 50 km。
- 当前脚本主要用于瑞利中高层温度反演。中低层若气溶胶影响明显，需要加入拉曼通道或气溶胶消光订正。
- Licel 数据若存在死时间、饱和、背景漂移或强云污染，应先做质量控制。


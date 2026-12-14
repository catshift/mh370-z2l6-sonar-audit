# 民航资料来源和使用边界

以下出处适用于本目录的所有算法、数字表格、图形与说明。给出的结论是本项目的独立试算，原作者没有对其作认可或背书。保留作者的英文题名以便精确查找。

- Trise5631、Jean-Luc Marchand，[Note on the ATC-Caption-2025 dataset](https://www.mh370-caption.net/wp-content/uploads/Note-ATC-Caption-2025-dataset.pdf)，v1.7，2026-09-15，pp. 1–10。数据来自 [ATC-Caption-2025 v2](https://www.mh370-caption.net/wp-content/uploads/ATC-Caption-2025-v2.zip)，同日版本。[总页](https://www.mh370-caption.net/index.php/malaysian-civil-atc-radar-data-atc-caption-2025/)。
- Trise5631、Jean-Luc Marchand、Captain Patrick Blelly (r)，[Analysis of the 7 march 2014 raw ATC radar data](https://www.mh370-caption.net/wp-content/uploads/ATC-Caption-2025-radar-data-report.pdf)，v1.18，2025-10-29。PDF 第 5、20–23、58–59 页等。
- Jean-Luc Marchand、Captain Patrick Blelly (r)、trise5631，[MH370 most realistic 4D-path from take-off until 18h22 UTC (Based on Geoscience and ATC-Caption-2025 datasets on full radar coverage)](https://www.mh370-caption.net/wp-content/uploads/MH370-KLumpur-MEKAR-realistic-trajectory-ATC-Caption-2025.pdf)，v1.2，2025-11-04。PDF 第 15–18 页等。
- 气象表含经处理的 Copernicus Climate Change Service 信息。Hersbach 等，[ERA5 hourly data on pressure levels from 1940 to present](https://doi.org/10.24381/cds.bd0915c6)，Copernicus Climate Data Store。欧委会及 ECMWF 不对本研究的使用及解释负责。澳大利亚地球科学局（GA）图层见[原始索引](../GA_LAYERS.md)。另见 [第八阶段来源](../phase8/SOURCES.md)。
- [NCEP/NCAR Reanalysis 1](https://psl.noaa.gov/data/gridded/data.ncep.reanalysis.html)，NOAA Physical Sciences Laboratory 提供。取 2014-03-07 12 与 18 UTC 气压面 U、V 和温度。ERA5 来自 ARCO-ERA5，原网格与时间见第八阶段。本阶段追加切片及哈希见 [主要输入](weather_source.csv)、[对照航班](control_weather.csv)和[补层](extra_levels.csv)。磁偏角来自 [WMM2010](../phase8/field.py) 的 2014-03-07 与 2010.0 场。

本研究不再分发原始文件。重放脚本 [inputs.py](inputs.py) 下载指定版本并核对 SHA-256，变更后的版本需重新检查。有完整性摘要和同行数据吻合，也无法从二次发布的 CSV 独立鉴证完整原始系统或认定每个未知回波来自哪一架飞机。本项目未把 10 秒合并航迹当原始观测。

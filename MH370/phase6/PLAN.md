# 第六轮　分仪器核对重复回波和缺测区

> 2026-12-13 补记。下文的两处只指最初选择的历史沉船。GA 名单另列两艘现代渔船。已在[后续试验](WRECK_TEST.md)补查。以下保留原计划和门槛。

本计划写于下载 Geoscience Australia 声呐拼图期间。此前已看过第三轮的网页图层、已知沉船位置和 Frederik Lilani 的拼图复扫报告。尚未看过本轮下载的分仪器栅格结果。本轮检验公开降采样拼图的可用性。单凭图上斑点不会认定飞机残骸。

## 需要排查的两个问题

1. **重复性。** 一个在相同地点、不同仪器上都有局部强回波的物体，比只在一张拼图上表现异常的物体更值得检查吗？两组声呐不一定是独立重复，AUV 还会被派去复查原有目标。先检验两艘已知沉船能否被找回，再看 43 个有记录的目标。后者包括两处沉船，大部分来自地质或其他目标，不能当作 43 个飞行器样本。
2. **覆盖。** 公开拼图透明处究竟是压缩、掩码、航带间空白，还是后来已由另一传感器覆盖？有像素处也可能质量不足。用 2022 年复查中的低检出率记录、早期坡面位置和大范围内部空白对照，报告可分辨和不可分辨的部分。2018 和 2025–26 的船位推测只作背景。旧拼图不能说明最新搜寻是否已补扫。

## 预定检验

- 从四个 GeoTIFF 分别读取数据，核对方向、值域、无效值和坐标，取不同观察尺度上的局部对比。主要看约 75 m 内最强局部回波，并检验 40 m 和 120 m。上一轮取整圈中位数可能淹没小物体，本轮取峰值和局部聚集，再和附近相同面积的对照位置比较。传感器噪声、航带纹理、天然岩石和坐标偏移都能造成假阳性。
- 两处沉船以[西澳博物馆第 322 号调查](https://museum.wa.gov.au/maritime-archaeology-db/sites/default/files/no-322-mh370-shipwreck-analysis.pdf)坐标和 [GA 官方 43 个目标](https://www.arcgis.com/home/item.html?id=53b12c81b3024726936859b84fa6692a)坐标分别评估。前者与最近的两个官方标记分别相距约 44 m、38 m，官方经纬度和其自身 UTM 投影点则在 1 cm 内一致。邻域配对和候选排序需要对位置误差敏感。
- 有可比较的重叠海区时，计算跨仪器重复出现的局部强回波，另做空间平移对照，估计偶然重合。核对已有目标、坡度、噪声和先前公开扫描。没有重复数据的地方不降级为无物体。所有新候选都只是原始数据复核点。缺少对照表现的算法仅作探索。
- [2022 年 GA 复核](https://www.atsb.gov.au/mh370-data-review)的 40 海里圆心约为 33.177°S、95.3°E。约 4,900 km² 是被复核的高分辨率区域。另有 72.79 km² 的空白及低检出概率区，包含约 21.7 km² 的一条长带。空白、低检出率和后续覆盖不能直接相减。

## 来源

Source: Governments of Australia, Malaysia and the People's Republic of China, 2018. MH370 Phase 2 data. [Geoscience Australia](https://www.ga.gov.au/scientific-topics/marine-and-coastal/showcase/mh370-data-release)；[AusSeabed 公开拼图档案](https://files.ausseabed.gov.au/survey/MH370-Phase2-SOnarImagery-Backscatter-5m-2018.zip)，[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)。本文使用的 5 m 拼图按仪器分别保存，没有取得原始 10 cm 至 1 m 扫描。研究数据是裁切、校验、拼合或变换后的统计量。

沿用 Frederik Lilani 的[下载目录及极性线索](https://github.com/lilani-dk/mh370-open-search-map/blob/0b4a2a8075d594caf9e51fe1807e2ac15540358c/sources/sonar-inventory.md)和[既有复扫](https://github.com/lilani-dk/mh370-open-search-map/blob/0b4a2a8075d594caf9e51fe1807e2ac15540358c/sources/sonar-scan.md)作比较。后者已用单幅内的回波、阴影、斑块和背景指标扫描公开拼图。此处主要问题是跨仪器重复性、目标相对位置及旧图缺测的可解释范围。

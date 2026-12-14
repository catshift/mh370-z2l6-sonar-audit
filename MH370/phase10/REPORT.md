# 第七弧两侧还有多少公开资料空白

**试验段的结论随边界而变。** 南纬 35.25°–37° 这一段，沿澳洲地球科学局第七弧两侧各 15 海里，四幅公开拼图的空白合计约 1.51 km²。扩到各 25 海里，空白集中在两侧，2018 年周报描图和 2024 年图上的历史范围会给出差异很大的数值。即便所有旧图都没显示覆盖，仍需查作业记录。

![两种历史范围对照](belts.png)

## 区间是事后选的

[海面漂移试验](../phase9/REPORT.md)发现这段在**某些特定漂浮物与误差设定下**较少与当年公开海面搜索范围相交。[事前记录](PLAN.md)已写明使用过这一结果。覆盖计算不能为起初的选段提供独立确认。纬度按目标在参考弧上最近点的纬度取值，故一个实际坐标在 37°S 以南仍可能落入框中。负侧通常偏西北。1 海里为 1,852 m。

[GA 发布参考线](https://services1.arcgis.com/wfNKYeHsOyaFyPw3/ArcGIS/rest/services/7thArc_SingleLine/FeatureServer/0)用于把各类地图放在同一坐标系。以 [00:19:29 的实测时延和卫星参数](../phase8/SOURCES.md)自行求解，试验段 4 万、2 万英尺和海平面的时延等值线分别在参考线西北约 1.99–2.09、4.65–4.74 和 7.31–7.40 海里。高度和计算约定都会改变弧线。不能混用不同线的中心或只凭偏移认定原图出错。[逐点差异](arc_deltas.csv) · [改换弧线重算](bands.csv)

## 公开像素与边界的减法

每个单元约 5 米，按椭球不同纬度的面积积分。[四图措施](../phase6/COVERAGE.md)包括将 0 和文件中明确的无数据值都视为不可见的规则，另检查网格平移。分块求和与整段差小于 0.15 km²。下表均为 km²。最后三列从四图空白中扣除相应几何范围。用作旧边界的是提案图中的历史蓝边，橙色提案框另算。

|弧两侧各扩展|总面积|仅四图空白|再扣 2018 描图|改扣 2024 图中旧蓝边|两范围取并集后扣除|
|---:|---:|---:|---:|---:|---:|
|15 海里|16,654|1.51|1.51|1.51|1.51|
|25 海里|27,756|2,419.96|267.67|31.79|9.78|
|45 海里|49,960|16,693.38|11,244.74|11,016.38|10,918.03|

- 在各 25 海里范围内，只用 2018 描图，把边界收缩和扩展 2 km，残余分别为 785.36 和 27.87 km²。再用七种蓝边配准、历史填色和周报描图的并集，统一外扩 2 km，残余为 8.913 km²。平移两套取样网格为 8.906 和 8.909 km²。这两种误差相差几个量级。[原始表](unions.csv) · [连接和取样试验](robust25.csv) · [2024 图定位](../phase12/REPORT.md)
- 各 15 海里内空白占 0.0091%。八邻连通得到 5,883 个斑块，最大约 0.124 km²。按共用网格取净空半径至少 25 m 的 15 个，回查四图原生像素，最大为 B0070 约 51.2 m。[形态与数量](gap_summary.csv) · [局部核查](gaps_audit.csv) · [边界](gaps.geojson)
- 各 25 海里内的 8.913 km² 分散在 41,084 个八邻连通斑块里。按共用网格半径至少 50 m 选八处，对原图再量，三处的核验中心到最近有效原像素中心至少 100 m。B0025 为 133.6 m、B0106 为 103.6 m、B0086 为 102.2 m。B0092 实为 99.3 m，显示离散阈值会跨档。这些距离没有扣去半个像素。B0106 和 B0086 均有结构相邻的伙伴，见[成对条带](../phase13/REPORT.md)。[核验表](verified25.csv) · [局部边界](residual25.geojson)
- 扣除同样的宽松边界，将区域再扩到各 45 海里，仍有 10,291 km² 未被这些图表示。外侧运动学可达性不同，不能把这整个区域列为高优先级，更不能默认近期作业未覆盖。

## 与航迹及船迹核对

[三个示例起点的 16,200 次末段运动](kinematic.csv)里，初始高度不高于 6,096 m 的组合，均有早期展示像素或落在 2018 描图中。另有一个高空示例恰好落入窄缝，距最近有效原像素约 2.4 m。[局部窗口](kinematic_local.csv)显示在 500 m 范围内仍约有 97.8% 可见。后续[更广航迹及位置平移](../phase17/REPORT.md)不局限于三个起点，得出不同的落图数量。

[CAPTION 追踪](https://www.mh370-caption.net/index.php/armada-tracking/)提供船位信息。将 [19:00 UTC 版本](https://github.com/trise5631/trise5631.github.io/commit/b296bbc57e0805ee1c679efa062945dd9c5344af)截到 2026 年 12 月 12 日 19:00 UTC，12 月 6 日零时以来 327 点。12 月 9 日折线约 41.01 海里，而日首末点直距约 16.43 海里，足以解释[民间日志](https://mh370map.com/news/search-log)里两个不同数值。[逐日复算](ship_days.csv)另列跨日第一段，防止重复求和。

[22:00 UTC 版本](https://github.com/trise5631/trise5631.github.io/commit/8a8f62db1ed3ba778ad571bc349e1144c07f7b8c)截到 12 日 22:00（上海 13 日 06:00），前段位置完全相同，新增六点，共 333 点，半小时折线约 269.34 海里。12 月 8 日以来 237 点里，186 点在[民间重建的 2025 图层](https://mh370map.com/data/search_areas.geojson)内，156 点在其剩余区内。没有点在我复原的 2024 年西北提案框，最近约 67.7 km。**不能据此说船去了错误海域。** 图层的版本和用途不同，母船位置也无法代替多台水下设备的导航、数据质量与合格覆盖边界。[版本核对](later_ship.csv) · [图层对照](later_layers.csv)

## 来源与复算

公开海底资料由澳大利亚、马来西亚和中华人民共和国政府提供，2018 年 [Geoscience Australia](https://www.ga.gov.au/scientific-topics/marine-and-coastal/showcase/mh370-data-release)，[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)。已做重采样、裁切与面积计算。[Frederik Lilani 的描图说明](https://github.com/lilani-dk/mh370-open-search-map/blob/0b4a2a8075d594caf9e51fe1807e2ac15540358c/sources/oi-2018-traced.md)、[本地许可](../LICENSE-lilani-dk.txt)、[Joseph George 资料说明](https://mh370map.com/LICENSE.md)和 CAPTION 的 MarineTraffic / VesselFinder 来源另按原权限。这里只保留非商业研究所需的比较量，不再分发整套船位。

先准备第六、八、九和十二阶段的公开输入及缓存。在本目录按顺序运行 `python regions.py`、`python core.py`、`python native_check.py`、`python scenarios.py`、`python streams.py`、`python relate.py`、`python robust.py`、`python update.py`、`python figure.py`。动态站点改动时应核对 [streams.py](streams.py) 中的版本哈希，避免用新图复现旧日数字。

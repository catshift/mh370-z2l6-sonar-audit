# 可直接交给档案管理方的核查清单

[第二阶段总览](STAGE2.md) · [逐对调档 CSV](line/pairs.csv) · [中点 GeoJSON](line/pairs.geojson) · [离线读图](line/index.html) · [生成脚本](line/lookup.py)

## 第二阶段优先查询　Go Phoenix，Zone 2，Z2L6

**先核对资料质量。** 请对照 Z2L6、Z2L4、Z2L8 的计划与实测导航，包含拖鱼航迹、时间基准、左右声道的有效斜距及被弃用的脉冲、中央多波束、重叠区拼接顺序、恒值写入规则和最终验收。核查同一地点其他航带与后来补测、复阅的记录。先保留各线全宽。未对外发送任何请求。

|建议先查|北端起里程约值|定位依据与能解决的问题|
|---|---|---|
|[第 6 段，第 15 对](line/index.html#Go-0001)|107.9 km|**中点** 33.57826°S、94.80256°E，两侧 Go-0001、0004。与 [2022 年复核图 3](https://www.atsb.gov.au/sites/default/files/2024-02/mh370-data-review-2022-final-report-v2.pdf#page=9)中本项目标为 M04 的设备故障区对照，核对有图与合格覆盖的差别。邻近 Z2L2 另有一对小图斑，见[交叉检查](phase101/REPORT.md)。|
|[第 2 段，第 2–5 对](line/index.html#Go-0008)|约 152–155 km|第 4 对 Go-0008、0009 中点约 152.1 km。Go-0008 **带内圆心** 33.859557°S、94.464083°E。连查 [B0006 的零值与恒值交界](phase101/b0006.geojson)，核实是否存在未覆盖的连接。|
|[第 4 段，第 9–12 对](line/index.html#full-Go-0005)|约 121–122 km|第 12 对约 121.2 km。Go-0005 **全宽核心圆心** 33.659220°S、94.695547°E。对照 [GP-036 工作图第 74 页](https://mh370.radiantphysics.com/wp-content/uploads/2023/10/Contact-Investigation-Report-GP-merged.pdf#page=74)，核实相邻条带在 600–1,000 m 处是否保留可用底图。|

坐标 WGS84。表内里程从北端沿线往西南计，按[历史报告复原](phase86/REPORT.md)的近似值，索引保留 0.1 km 用于区分相邻事件，不具有该精度。优先按坐标、图像和邻近测线共同匹配。Z2L6 表头见 2015 年 1 月 28 日和 2 月 1 日，不能据此指定某一时刻。GP-036 调查的目标在 Z2L10S，借用的是工作图底图。请勿将其目标与这六段混淆。

- [15 行索引](line/pairs.csv)的 mid_lon、mid_lat 与 GeoJSON 点均为成对图斑中点。NW、SE 各列给出本地编号、该侧全宽核心的质心和两种口径的像元数。line_basis 为 map 时，abs_offset_m 取工作图计划线横差的绝对值，其余按跨图线性内插。work_map 只表示两幅作业底图的图幅关系。
- [30 个全宽边界](phase82/panels.geojson)与[26 个带内边界](phase100/within600.geojson)可按本地编号关联。[图像行列](phase82/index.csv)和[带内圆心](phase100/cases.csv)有不同用途，后者用 case 等于 axis 的行。没有为中点或圆心赋予坠机概率。
- 若重叠条带、其他传感器或复扫资料完整、质量合格且已有复阅记录，关闭相应疑点。若仅有地图着色或纯色填值，保留待查状态。只在确认原始数据质量问题且无补测时，按实测缺口重新界定复查范围。

## 第一阶段历史清单

[首阶段总览](RESEARCH.md) · [地图](atlas/index.html) · [GeoJSON 索引](records.geojson) · [生成脚本](records.py)

本页按取得原始记录后能否解决问题排序。未对外发送请求。GeoJSON 采用 WGS84 经度、纬度，南纬为负。两块多边形来自 2014–17 年公开展示图，折线为两个约略端点的连线。B 编号只在本项目内有效。地图上的 weekB 点是按周报对齐后的中部标记，与提案图两端的连线允许有公里级偏差。请按下列作业描述及周围测线索引。不要把多边形当作验收缺口或海上作业范围。

### 三项查询

1. **B0006，33.8739°S、94.4541°E。** 查 Go Phoenix 附近条带和重叠传感器。把 [5 米图上的范围](phase6/voids.geojson)与原始侧扫航带、有效斜距、相邻反向照射和陡坡阴影相叠。优先分辨拼接时置零、未采集、已采集但质量不足三种情况。请同时查有无后续自主水下航行器复测和目标复核记录。[原图核验数值](phase6/void_audit.csv)
2. **2018 年 Site 1、Area 1 北侧靠近 Area 2 的接缝。** 约从 34.66°S、92.93°E 至 34.48°S、93.16°E。对照[第 9 期周报](https://web.archive.org/web/20210411182458id_/http://www.mh370.gov.my/en/mh370-underwater-search-2018?download=131:27-march-2018-english-version)和[第 10 期周报](https://web.archive.org/web/20210411182714id_/http://www.mh370.gov.my/en/mh370-underwater-search-2018?download=132:3-april-2018-english-version)，连同第 6–11 期图层版本，核对周报出图、导航重处理和新增覆盖的时间。若仅图层重绘改变颜色，且原始航带已合格交叠，即可关闭这条线索。[测量过程](phase15/REPORT.md)
3. **B0025，36.6888°S、91.3318°E。** 查东海救 101 邻近航带。先对照原始回波和无效样本掩膜，再看另一方向有无有效覆盖。保留它作为跨船、跨纬段对照，测试与 B0006 是否来自相同的出图规则。[数据](phase10/verified25.csv)

## 需要的最小回执

|字段|用途|
|---|---|
|任务、测线或潜次编号，起止 UTC，坐标基准与版本|确认不同年代记录是否对应同一地点|
|有效条带边界、导航误差、航高和照射方向|核对目标尺度下的重叠和阴影|
|质量分级、无效原因、异常目标编号和人工判读状态|区分资料未显示、资料不可用、已审阅|
|后来补测的编号、范围、验收与复阅结果|防止重复提出已解决的问题|

若原始数据不能提供，仅返回上述状态、覆盖多边形或按位置出具的判读摘要也有价值。原始合格覆盖且已复阅可降低优先级。存在阴影或质量不足时需确认另一方向是否有补充资料。即使证实缺测，也没有据此发现飞机。原件不可得则保持未知。

**英文查询摘要，供核对术语用**

> Could you check the attached archive index against accepted sonar footprints, navigation and quality masks, overlapping passes, later infill and target-review records? The two polygons mark missing values in public display mosaics. The line approximates a cartographic feature in the 2018 Site 1 weekly reports. Please distinguish display processing, inadequate insonification, accepted coverage and unknown status. A status summary with survey or dive references would suffice. No wreck identification is claimed.

多边形源自澳大利亚、马来西亚、中华人民共和国政府与 Geoscience Australia 发布的[公开测绘资料](https://www.ga.gov.au/scientific-topics/marine-and-coastal/showcase/mh370-data-release)，按 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 标注。此处提取、重投影、简化和回填属性。线段按[配准研究](phase12/REPORT.md)近似绘制。运行 `python records.py` 可从库内成果重建。

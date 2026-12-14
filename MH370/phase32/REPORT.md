# 退役声呐档案中的 669 份报告

**后续补充。** [第 85–86 轮](../phase86/REPORT.md)另从第三方合订本找回 45 份 Go Phoenix 目标调查报告，已逐条核对本轮目录，恢复部分计划测线与作业地图。下文为较早的档案状态。

**找回的是文件目录、可核验的报告编号和一套公开示例。** 没拿到原始声呐道集、报告 PDF 或经质量验收的覆盖多边形。现有文件名足以核对已公开的目标，尚不能把没有坐标的目标分派给地图空白。全程只读公开资料，未发出调档请求。

## 直接可核的档案

[澳方数据发布页](https://www.ga.gov.au/scientific-topics/marine-and-coastal/showcase/mh370-data-release)及[第二阶段 DOI](https://doi.org/10.4225/25/5b0cd2b84a2dc)所指向的 [NCI 元数据](https://geonetwork.nci.org.au/geonetwork/srv/eng/catalog.search#/metadata/f3092_9987_3313_4540)标为退役。CSW 记录说明 NCI 于 2025 年 4 月下线该数据，提供按请求获取的渠道。澳方门户仍有公开展示产品。[元数据请求](catalogs.csv)和[历史网址](history.csv)逐项保留，包括会报错的端点。

|档案|可核内容|
|---|---|
|[2022-02-21 目标报告目录](https://web.archive.org/web/20220221134754id_/https://dapds00.nci.org.au/thredds/catalog/iy57/documents/contact_reports/catalog.html)|669 个不同 PDF 文件名，220,228 字节 HTML。CDX 的 SHA-1 Base32 为 `DQRZY52G6DXISYQFZKN4IWPVWRNYDRZS`，与回放字节相同。见[文件名、显示大小、修改时间](registry.csv)。|
|[2022-03-03 GIS 目录](https://web.archive.org/web/20220303032303id_/https://dapds00.nci.org.au/thredds/catalog/iy57/gis/catalog.html)|明确存在 `iy57/gis/contacts/`、`coverage/`、`data_holidays/`、`tracklines/` 四个子目录。|
|[导航](https://web.archive.org/web/20220303032255id_/https://dapds00.nci.org.au/thredds/catalog/iy57/nav/catalog.html)与[侧扫](https://web.archive.org/web/20220303032246id_/https://dapds00.nci.org.au/thredds/catalog/iy57/sidescan/catalog.html)|导航按六艘船分开，侧扫按 SAS、SSS 分开。另有处理成品和专门的 5 m 显示产品。见[校验过的 49 个目录条目](subdirs.csv)。|

同一站点的文件下载目录与目录网页采用不同路径。针对原 `fileServer` 两个域名的精确前缀 CDX 查询返回空数组，抽样的直接文件请求返回 404。部分更宽查询超时或 TLS 失败。不能由此认定其他档案馆也没有副本。公开 GIS 目录没有显示子项的文件名、坐标、记录数和验收规则。

## 交叉检索与反例

1. [GA 的 43 个目标](https://www.arcgis.com/home/item.html?id=53b12c81b3024726936859b84fa6692a)加[另一个 12 点图层](https://www.arcgis.com/home/item.html?id=f9312a20add442558463677cd1e021ad)，8 个点的编号和坐标完全重复，合计 47 点。新增 4 个有坐标的地质或鲸骨示例为 FE0162、HH0030、GP-012、FD0319。28 张图均能下载、通过图像格式检查，见[来源和像素大小](images.csv)。含侧扫定位图、地质实例、沉船照片等。同一发布方的重复图层不能当独立调查。未在仓库重发照片。
2. [交叉表](crosswalk.csv)中 47 个主编号都能在至少一份报告文件名中找到，共涉及 52 份文件。对 GP 类统一连字符，对带字母、返查及修订标记的基础数字编号合并检索，保留原始字符串。1 号沉船可对回含 DJ-008、FE0019、FS0055 的合并文件，FS0057 却未出现在任何文件名里。GP-012 的三个 FS 交叉编号也未找到。由此可见按顺序号找缺号不能推断哪些目标未复查。
3. 669 个文件名按首个基础编号合成 661 组，36 个含 ROV，27 个含 AUV。该数字不代表潜次数。对照 [ATSB 行动报告附录图 4.4，PDF 第 235 页](https://www.atsb.gov.au/sites/default/files/investigation-reports/operational-search-for-mh370_final_3oct2017.pdf#page=235)，五个 Fugro 作业批次转交的报告数为 326、180、54、27、28。FD 文件数恰为 326，但 FE 等前缀还涉及不同设备、复核和合并记录，不宜拿总数差异断言数据遗漏。
4. 对第六轮 40 个重点空白，用 WGS84 计算两图层到各代表点的[最近距离](nearest.csv)。最近一对为 B0012 至 GP-012，5.903 km。B0006 至 GP-038 约 37.98 km，B0025 至 FE0115 约 7.59 km。未有一例能用这些公开目标直接标定空白中心是否有效照射过。两个图层只展出部分目标。

## 复算

按顺序执行 `python archives.py`、`python surveys.py`、`python surveys.py layers`、`python history.py`、`python gallery.py`、`python crosswalk.py`。网络脚本保存原响应及元数据，不解包或执行外部脚本。若遇临时错误，给对应脚本追加 [ID](history.csv) 以重试。历史目录原文需通过 CDX 校验才能构建交叉表。动态检索顺序若变化，优先按表中完整 URL 检索。当前输出的检查仅适用于这批已冻结的页面。

数据取自澳大利亚、马来西亚及中华人民共和国政府和 Geoscience Australia，2018，[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)。从元数据及公共服务提取、规范化编号并重算距离。示例照片的来源与权利标识按原页保留。

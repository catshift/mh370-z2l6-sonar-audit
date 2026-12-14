# 第七弧沿线的海底资料

双击本目录的 [index.html](index.html)，无需联网、安装软件包或运行服务器。浏览器应允许本地 JavaScript。可从 [研究总览](../RESEARCH.md) 返回这一页。图中的 66 个位置都不是已经识别的飞机。

## 三个值得试的操作

1. 选择 B0006，再点“所选位置”。右边是四幅公开展示图按优先顺序拼出的局部窗口。图上黄色细边来自独立提取的空白轮廓。十字中心为核验点。亮区有明显截顶，蓝黑色处只表示这里没有读到有效展示像素。点小图可放大，关闭后按“全段”返回。
2. 切到“提案图”，比较 2018 年周报描图、2024 年图上的蓝边与橙色提案。再选择 weekB、slashB10 和 slashA10。近似配准和截图分辨率足以令同一位置的解释改变。提案视野自动打开提案和比较标记。当前选点带白圈，始终可见。
3. 切到 B0025。三种延续中最近模拟位置到这里约 0.21 km，去掉第二条通信后下降减慢的假设则约 12.29 km。每处短条共用该点自己的最大距离或 1 km 作为刻度，跨点请读数字。[模型说明](../phase17/REPORT.md)解释了为什么不能根据最近距离给目标排序。图上青点和粉点只作两种高敏感示例比较，筛选条件不同，均为未拟合末次时延的模型。它们共享大量输入，不能按照点的疏密猜测概率。

## 数据与误差

- [Geoscience Australia 第七弧参考线与出处](../GA_LAYERS.md)。另三条线据卫星时延与给定高度计算，沿用[第十阶段](../phase10/REPORT.md)的 [arc_deltas.csv](../phase10/arc_deltas.csv)。只显示南纬 32°–40° 的计算段。地图采用 D3 球面墨卡托投影，坐标为 WGS84。比例尺按所在纬度近似。面积和距离另用椭球及等积投影计算。
- [GA 5 m 搜寻拼图](https://pid.geoscience.gov.au/dataset/ga/120969)，Source: Governments of Australia, Malaysia and the People's Republic of China, 2018. Geoscience Australia. [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)。处理包括裁切、重采样、掩码合并、分位数拉伸、调色和再投影。大图将 50 × 50 个 0.00005° 单元的可见比例折为透明度。没有把约 250 m 的总览当作原图量测。局部图以 401×401 格采样，中心间距约 5 m，B0001 约 10 m，北朝上。灰度由局部第 1 和 99 百分位拉伸。按 AUV、Tow、DHJ、Go 顺序填入首次有效像素，没有混合各图强度。实际接缝可能由拼图优先顺序造成。水深和坡度来自更粗的海底地形资料，含义见 [phase6](../phase6/COVERAGE.md)。
- [Frederik Lilani 的 2018 年描图与方法](https://github.com/lilani-dk/mh370-open-search-map/blob/0b4a2a8075d594caf9e51fe1807e2ac15540358c/sources/oi-2018-traced.md)及[许可](../LICENSE-lilani-dk.txt)。读取 [2018 描图](../phase2/oi-2018-coverage-traced.geojson) 中有实际描图范围的部分，简化边界以便呈现。提案框、历史边界及两线见[配准过程](../phase12/REPORT.md)。仅表示粗略图面几何，不表示实际作业合同或验收范围。
- [NOAA NCEI ETOPO 2022](https://doi.org/10.25921/fd45-gt74) 的 60 角秒海底地形来自 [ERDDAP](https://oceanwatch.pifsc.noaa.gov/erddap/griddap/ETOPO_2022_v1_60s.html)。底图用局部坡度生成阴影并按深度重新着色。不能用来识别飞机。
- 地理绘制使用 [d3-geo 3.1.1](https://cdn.jsdelivr.net/npm/d3-geo@3.1.1/dist/d3-geo.min.js) 和 [d3-array 3.2.4](https://cdn.jsdelivr.net/npm/d3-array@3.2.4/dist/d3-array.min.js)。Mike Bostock 等的许可保存在 [geo](vendor/d3-geo.LICENSE) 与 [array](vendor/d3-array.LICENSE)。不加载联网底图，不记录交互，无原船位下载。

## 本地重建

[build.py](build.py) 从已提交的表、图斑及边界构建 data.js，保留 57 处空白和 9 处比较位置。重新生成 snips 及总览才需要 [pixels.py](pixels.py) 与第六和十六阶段本地大缓存。[check.py](check.py) 使用 Playwright 的本地 Chromium 断网测试，核对依赖哈希、地图非空、四种宽度不横向溢出，操作图层、位置、近景和局部图放大。若需移动图集，请保持整个 atlas 目录结构。

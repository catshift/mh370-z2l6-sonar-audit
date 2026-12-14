# 23　同一夜里，卫星能看见哪些已知航班？

**有一架空客值得复查。** 先前标为 UAE435 的光点，在最后一条有速度和航向的 ADS-B 记录外推位置前方约 0.79 公里。沿航线只差约 3 秒。至于没有在这张截图中提前识别的另七架飞机，按事先限定的搜索带，没有一架达到同一光度门槛。单凭波音或空客的机型判断这颗光点的身份，证据不足。

![航班外推与亮度对照](aircraft.png)

## 档案测出了什么

[2025 年 CAPTION 空中交通报告第 3–4 页](https://www.mh370-caption.net/wp-content/uploads/Caption-analysis-MH370-flights-after-FMT.pdf#page=3)及[其参考文献 5 的原档](https://www.mh370-caption.net/wp-content/uploads/Caption-SIOtraffic.zip)记录了 91 个航班。按条目保留[文件目录](traffic_list.csv)、[来源及散列](sources.csv)和[筛选全表](screening.csv)。该档按南印度洋研究问题选取，漏掉了很多近马来西亚航班，不能把航班数当成空域总数。

在 2014-03-07 18:54:02.7 至 18:59:43.1 UTC 的 NPP 单轨影像中，初筛有 12 条轨迹落在有效扫描列。部分 Estimated 或 FlightAware Approximate 点与 Aus ATC (Calculated) 方向相反。最明显的例子是 ETD451，在 18:53:54 至 18:54:00 的 6 秒里从 1.4502°S、89.3866°E 跳到 4.0660°S、92.2314°E。若对这些记录直接插值，七条澳方记录的成像预测位置与筛除估算点后所得相差 11 至 369 公里。不能把这种错误归给真实飞机或原始雷达。

- 先保存[未清洗的位置](positions.csv)和[直接记录摘取](anchors.csv.gz)，再按[读取亮度前的筛选规则](METHOD.md)做[审核](audit.csv)。仅取前后有空管记录且飞行速度合理的七组，加上可从刚过去五分钟内的 ADS-B 记录短时外推的 UAE435。筛选参考了截图中已知的光源和轨道，UAE435 只做外部一致性检查。保存[八个位置](fixed.csv)的提交是 `ee4999f`。
- 澳方记录标签含 Calculated。CAPTION 认为部分可能来自 ADS-C，时标可偏数十秒。两已知点间按 WGS84 最短路径匀速飞行，沿压力高度线性内插。最后一条 ADS-B 短时外推使用所报地速、真航迹和高度。用 [ERA5 大气](../phase8/SOURCES.md)插值气压面的几何高度。沿卫星实际视线投影到零高椭球，计算扫描时间和位置的交点。卫星轨道时间模型见[第十八轮](../phase18/REPORT.md)。
- 每条航迹沿前后各 8 公里、两侧各 1.8 公里的窄带寻找峰值。按相同探测列与浮点辐射值合并重复格点，用距峰 3–10 公里的中位数作背景，MAD 除以 0.67449 作稳健尺度。检出门槛为超出背景 5 倍尺度。该倍数没有高斯尾概率的含义。完整的[光度、云量、红外和有无视差对照](photometry.csv)包含 5 种半径。主试验是固定窄带。

## 空客 A380 的反例有多强

[CAPTION 雷达报告 PDF 第 113 页](https://www.mh370-caption.net/wp-content/uploads/ATC-Caption-2025-radar-data-report.pdf#page=113)把 UAE435 列为 A388，注册号 A6-EDP。交通档也列为 A388。两表对目的机场的记载不同，机型一致。此处检验的是可复核的几何重合，光源身份仍有不确定性。

最后一条 ADS-B 在 18:52:39 报 5.6701°N、98.1789°E，FL380、511 节、311°。预测扫描时刻为 18:55:18.77，早于 MH370 候选光点约 18 秒。机位投影在 5.92235°N、97.86997°E。5.92708°N、97.86460°E 处出现一个晴空峰值，局部高度为 5.66 倍噪声。最后七条记录从不同时间开始外推，[横向误差](timing.csv)均在 0.24 公里内，沿向相当于约 0.08–3.01 秒。七次外推共享同一段航迹，不能当作七次独立目击。

把位置平移到 18.1–45 公里间的 3 公里格点，沿用相同搜索形状，对照至少包含原窗口八成的样本，1.5 公里半径内有 3/591 达到该对比度，窄带内为 14/596。[对照明细](offset_samples.csv.gz)及[分层统计](offset_rates.csv)说明这次重合并非到处可见。原图的标注本身可能参考过同一亮点或航迹。对照也覆盖有船流的海面，格点并不相互独立。不能把比例倒过来解释为飞机的身份概率。未校正位置的窄带也包括该亮点，因而不能靠这一架证明视差修正是唯一的。

其余四架波音和三架空客窄带内的最高对比度为 1.75–3.61。放宽到 10 公里圆后 ETD455、UAE441 各出现一个略高于 5 倍的峰，分别横离模型航迹 6.99 与 7.03 公里，两处均被标为有云。视角、云、航向、航线偏移、定位时差都可影响检出。此处无证据判断任何一架是否打开了特定灯具。

## 两条独立于照片存档的已申报航路

[雷达报告第 115 页](https://www.mh370-caption.net/wp-content/uploads/ATC-Caption-2025-radar-data-report.pdf#page=115)和[第 118 页](https://www.mh370-caption.net/wp-content/uploads/ATC-Caption-2025-radar-data-report.pdf#page=118)分别给出了 UAE343、UAE405 的飞行计划。两架沿 N571 在相关航段申报 FL340。取[马来西亚航空资料](https://aip.caam.gov.my/aip/eAIP/2025-06-17/html/eAIP/WM-ENR-3.3-en-MS.html)、[印度 AIP ENR 4.4 的 2017 年存档](https://aim-india.aai.aero/eaip-v2/25-05-2017/eAIP/EC-ENR-4.4-en-GB.pdf)及马来西亚调查报告的航点。航点值直接写入 [airways.py](airways.py)，印度站点直接下载偶尔返回入口页，未将该网页冒充 PDF。这些版本不能证明 2014 年当时的净空许可。下表各行飞机在照片中的位置均已知，不能算盲检。

| 标记 | 检验线段 | 未改视差离线 km | 改后离线 km | 说明 |
|---|---|---:|---:|---|
|UAE405|NILAM 至 IGOGU|2.24|0.048|FL340，申报路径|
|UAE343|IGOGU 至 LAGOG|2.88|0.49|FL340，申报路径|
|3 月 6 日 MH370|BUNTA 至 IKELA|22.38|0.51|FL370，借用次日的航路|
|3 月 2 日 MH195|GURAS 至 IDASO|11.21|8.53|FL370 假设，未取得该班许可|

[各高度结果](airways.csv)显示，MH195 的几何位置可以约 121.16° 真航向直飞 IDASO，正好接近图中 121°，但偏离 N571 中线约 8.5 公里。直飞许可、偏航及错误身份均未排除。不能将这一例也当成相同强度的确认。

UAE405 另有机载 ADS-B 在 18:27:14 报 5.3047°N、98.6013°E，493 节。取飞经 VAMPI、MEKAR、NILAM 后到 IGOGU 的折线，原地速不变时，在照片上的错距约 1.95 公里。按申报马赫数、压力层间过渡、ERA5 风温计算为 1.69 公里。若固定 FL300、320、340，错距分别约 1.89、0.30、1.19 公里。未补偿提前切弯，改变 10 节足以带来多公里差异。[细表](emirates.csv)是已看过标记之后的相容性检查。

## 复算

先完成第八轮气象裁切和第十八轮卫星观测。Python 从本目录运行。仅首条需要从 CAPTION 下载公开目录中的原文件，下载至忽略的缓存，不解压第三方程序。

```text
python collect.py
python positions.py
python anchors.py
python light.py
python offsets.py
python airways.py
python emirates.py
python plot.py
```

[位置计算](positions.py)需要第八轮的 `era8.npz` 和第十八轮的 sgp4。仅复算成图可直接使用仓库中的表。影像出自 [World Bank Light Every Night](https://worldbank.github.io/OpenNightLights/wb-light-every-night-readme.html)，NOAA/NCEI、University of Michigan。原截图见 [Joseph George 的资料页](https://mh370map.com/mh370-satellite-light)。这里不重新分发原档与截图。

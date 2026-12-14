# 名称含 5 m 的网页图层能看见多小的空白

复核 [Ricardo Pinho 于 2026-12-13 19:27 UTC 发布的研究](https://zenodo.org/records/25164899)及[伴随研究](https://zenodo.org/records/25164909)。两份材料披露借助 AI，公开文件无法识别模型身份。第一份给出 C1 的数值。本轮复核其地图和几何规则，后续[核对 2018 周报及船位](../phase34/REPORT.md)、[检验外接框](../phase35/REPORT.md)、[复算排名](../phase36/REPORT.md)。

**可以重现它的走廊总量，但约 1 km 的二值格会抹去重要细节。** 产品名中的 5 m 描述原始展示图。程序读的是 Web Mercator 第 9 级缩图，每个 PNG 为 256×256。南纬 32–39°处地面像元约 238–259 m。每个 0.01° 格在经纬方向各取中心及 ±0.0033°，九点中至少三点有非零透明度就把全格计入覆盖。

[外部文件清单](files.csv)记录的是归档内容的 SHA-256。仅以文本检查源文件和读取输出，未执行下载的脚本。两份存档先核 Zenodo 的 MD5。192 张[瓦片](tiles.csv)以及 MH370-CAPTION 的[五个存档](kml.csv)均与研究清单 SHA-256 一致。动态 KML 另在[固定提交](https://github.com/trise5631/trise5631.github.io/blob/e30cacf486ca4a52d5c574b0607c60222631dcf7/tracking_MH370-CAPTION.net.kml)恢复到 12 月 13 日 17:00 UTC 的匹配版本。[版本表](live.csv)另列到 19:00 UTC 的复查。这里的日期不是实际海底作业时间戳。

## 同一网格、两种尺度

以 [MH370-CAPTION](https://www.mh370-caption.net/index.php/2025-armada-78-06-paths/) 的两万英尺第七弧为准。32–39°S、85.5–97.5°E 内，中心为 −35.5°、92.5° 的方位等距投影，以约 500 m 间隔采样弧线，按格中心判别带宽。格面积按 WGS84 计算。把[第一阶段四幅原生拼图](../phase6/COVERAGE.md)的 0.00005° 无值区间按行积分，每一大格累计 40,000 个采样点的面积。下表只看 2014–17 展示底图，单位 km²。

|每侧带宽|总面积|缩图二值|原生可见|大格计入但无像素|大格舍弃但有像素|
|---|---:|---:|---:|---:|---:|
|25 海里|110,123.78|80,306.35|79,961.72|436.76|92.14|
|40 海里|175,021.17|99,866.67|99,313.18|771.27|217.79|

若保留九点的非空比例而不将其二值化，两带估计为 79,966.78 和 99,226.45 km²。[详细表](support.csv)同时给出原生比例、图层外框和两类 2018 近似图。所用 192 张瓦片没有完全铺满研究方框，按原算法把未列瓦片计零。四幅原生图的共同格网覆盖了其边界。总面积偏差小不保证逐格可靠。

[40 个空白点](controls.csv)中，19 个所在的缩图像元已出现颜色，38 个所在大格被判有覆盖。B0006 的代表点本身透明，九点中有三点非零，大格只约 24.3% 有原生像素。B0025 的代表点在缩图中不透明，大格约 80.9% 有原生像素。按原研究的 2018 合并规则，40 个大格全部标上了覆盖。它检验的对象是整个格子，不能拿它给格中的特定地点签发复查结论。

## 复算与归属

先运行[第 32 轮](../phase32/REPORT.md)取得 Zenodo 元数据，另备第六轮的 `runs_0.npz`。在本目录执行 `python source.py fetch`、`python tiles.py`、`python caption.py`、`python live.py`、`python mask.py`。源图发布页改动时可按 [KML 清单](kml.csv)的原地址检索。无需重新生成公众船位数据，派生统计表已入库。

数据及方法来源包括 R. Pinho 两项 v1.0.0 存档、[GA](https://www.ga.gov.au/scientific-topics/marine-and-coastal/showcase/mh370-data-release) 和 [F. Lilani](https://github.com/lilani-dk/mh370-open-search-map/tree/0b4a2a8075d594caf9e51fe1807e2ac15540358c) 的署名材料，[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)。重新实现计算，未复制外部源代码。MH370-CAPTION 船位只作研究对照，未重发轨迹文件。

# MH370 最后的卫星通信与海底搜寻边界

> **目前进展见[第二阶段总览](STAGE2.md)**，可直接查看 [Go Phoenix 六段声呐图](line/index.html)、[调档清单](RECORDS.md)和[复算方法](REPRODUCE2.md)。[第一阶段总览](RESEARCH.md)与[离线地图](atlas/index.html)保留供比较。以下是第一轮笔记，后续试验已修正部分判断。

**公开资料复算 ｜ 2026 年 12 月 12 日**

证据支持 MH370 飞向南印度洋，在最后一次卫星通信时可能已快速下降，随后坠海。燃油耗尽是能解释末段断电与重新登录的情景之一。最后一段的飞行状态无法单独回答最初为何偏航，也无法确定机上谁在操纵。[马来西亚调查报告，第 3 节](https://www.mot.gov.my/en/MH370%20Investigation%20Report/01-Report/MH370SafetyInvestigationReport.pdf#page=488)确认了包括襟副翼在内的三块残骸，未能确定失踪的真正原因。[澳方末段分析](https://www.atsb.gov.au/investigations/ae-2014-054)显示，最后 8 秒两次频偏从 182 Hz 降到 −2 Hz，符合下降速度迅速增大的情景。频偏本身不直接测量垂直速度。

截至上述日期，未查到主残骸或飞行记录器获确认的公告。马来西亚交通部披露，2025 年签约后至 2026 年 1 月两阶段在指定区域调查约 7,571 km²，另有签约前的作业。[交通部通报](https://www.mot.gov.my/en/Kenyataan%20Media/Year%202026/MH370%20Search%20Operation%202025-2026%20-%20Update%20to%20Families.pdf)和[马新社 12 月 8 日报道](https://bernama.com/en/news.php?id=2645596)表明新一轮安排从 12 月 6 日起分阶段进行，计划累计 60 天。无完整声呐测线可供本次核对，不能把这些面积从旧图空白中直接扣除。

## 一个可以反驳的假设

如果飞机在南纬 35° 附近坠海，那么早期搜寻图之间是否留有一块既能容纳残骸、又与末段运动方向相符的区域？

[ATSB 2016 年复核](https://www.atsb.gov.au/sites/default/files/media/5772107/ae2014054_final-first-principles-report.pdf)给出历史重点纬带约 33°S 至 36°S，距离第七弧约 25 海里以内。[CSIRO 的漂流试验](https://www.csiro.au/en/news/All/Articles/2017/April/mh370)利用另一架 777 的襟副翼及海流资料，支持 35°S 附近。上述报告有共同证据来源，不能重复计权。这里采用其窗口做检验，没有重跑海洋环流模型，也没有把历史优先级当作今天的概率排序。

![第七弧与新旧覆盖图接缝](map.png)

**结果只支持复核图层接缝。** 将 2014 至 2018 年图层的边界分别外扩 2 km，剩余最大的连通斑块约 41 km²。它大致在 34.72°–34.98°S、92.37°–92.71°E 内，呈窄条形。经纬度是外接框，框内大部分海床不属于斑块。它没有对应的飞机声呐影像，以下三个检验都削弱了将其当作坠点的理由。

1. **地图误差**。把两期图层合并后，分析带共约 44,419 km²，约 98.53% 位于旧图范围内。按不同距离把图面边界向外扩大，得到下表。扩边只测试几何敏感性，不代表实际多搜了这些海床。2018 年图层据小比例尺进度图描绘，整理者估计边界误差约 1–2 km。3 km 是额外压力测试。图内也可能有声呐阴影或低质量区域。

| 每侧扩边 | 全带剩余图面空白 km² | 最大一块 km² |
|---:|---:|---:|
| 0 km | 654.5 | 250.9 |
| 1 km | 208.2 | 137.0 |
| 2 km | 47.0 | 41.4 |
| 2.5 km | 8.5 | 5.6 |
| 3 km | 0.3 | 0.3 |

2. **飞行方向**。这块 41 km² 的区域在参考弧西北侧，最近约 36 km。若把通信高度从 40,000 英尺降到 20,000 英尺，间距仍约 31 km。再将校正时延下调 60 微秒，间距约 19.5 km。若飞机继续向南，通常会远离该处。要支持这个位置，还需解释末段转向、通信测量偏差或其他运动情景。这些变动是敏感性试验，没有赋予概率，也不是对失速和螺旋下降的模拟。
3. **船舶与水下设备不同**。在 [MH370-CAPTION](https://www.mh370-caption.net/index.php/armada-tracking/) 的历史船位样本中，2018 年搜索船最近的逐时位置离该斑块约 2.9 km。母船可在别处支持水下航行器，无法由此断言是否扫过。另用[澳大利亚地球科学局](https://www.ga.gov.au/scientific-topics/marine-and-coastal/showcase/mh370-data-release)公开的深拖侧扫覆盖轮廓复核，距该斑块最近约 1.9 km。这是同源边界检查，只涉及一种设备。未获得本区完整原始声呐影像。

最有判别力的资料是 Ocean Infinity 2018 年及此后的水下航行器测线、有效扫幅与声呐质量掩膜。若接缝已有完整高质量覆盖，应放弃这条线索。若存在空缺，仍须验证末段航迹可达性，并检查多方向声呐是否显示成片散布的人工碎片。[澳方 2022 年复查，第 8–9 页](https://www.atsb.gov.au/sites/default/files/2024-02/mh370-data-review-2022-final-report-v2.pdf)说明了如何区分单个异常、资料空白与残骸场。该次复查针对另一个区域。

## 为什么卫星时延无法给出一个点

第七弧是满足最后一次有效通信时延的一系列可能位置。依据 [Ashton 等，The Search for MH370](https://www.cambridge.org/core/journals/journal-of-navigation/article/search-for-mh370/D2D1C4C99E7BFDE35841CFD70081114A) 的公式 1、表 2–4、表 6 和第 3.3 节，采用校正时延 18,400 微秒、固定偏置 −495,679 微秒。用卫星位置和速度推算各次通信的地心地固坐标，在 WGS84 上求解地面站至卫星、卫星至飞机的往返光程。最后时延取 00:19:29 UTC，后一个 00:19:37 的时延不可靠，但频偏仍有分析价值。

以下给出一项反例试验。固定第七弧上的终点，沿一条测地线倒推，调整航向与地速，使此前五次时延的均方根误差最小。前五次高度固定 35,000 英尺，最后一次设 20,000 英尺。两种地速假设都让最后时延精确满足，误差只统计前五次。

| 假设通信纬度 | 对应东经 | 匀速地速（节） | 匀速误差（微秒） | 最后 509 秒慢 10% 后重新拟合的误差（微秒） |
|---|---:|---:|---:|---:|
| 33°S | 95.25° | 471 | 51.78 | 41.45 |
| 34°S | 94.10° | 471 | 51.93 | 41.58 |
| 35°S | 92.85° | 471 | 52.10 | 41.74 |
| 36°S | 91.48° | 472 | 52.29 | 41.92 |

首末两个点相距约 480 km，匀速误差只差 0.51 微秒。改变末段速度假设的影响更大。此试验仅说明时延对沿弧位置区分力有限。它没有联合拟合频偏、风场、转弯前雷达、燃油或飞机性能，不能证明这些路线都可飞，也不产生坠点概率。表中 35°S 的经度随假设高度变化，在制图用 40,000 英尺参考弧上约为 92.93°E。

## 复算与出处

解压到同一目录。Windows 下使用 Python 3、微软雅黑和 requirements.txt 所列依赖。先执行 `python analysis.py`，再执行 `python map.py`。后者用等面积投影计算范围，投影中心为 34.5°S、93.5°E。纬度限制施加在海面分析带上，1 海里为 1.852 km。面积四舍五入可能略有不同。

- timing.csv 为 174 组简化航线试验。coverage.csv 比较 3 个参考高度、3 种带宽。margins.csv 与 distance.csv 分别记录扩边敏感性和斑块到弧的距离。check.geojson 仅含参考弧及扩边 2 km 后的三个图面差集，供 GIS 复核。
- 两个基础 GeoJSON 图层来自 [Frederik Lilani 的 MH370 Open Search Map](https://github.com/lilani-dk/mh370-open-search-map/tree/main/layers)。2014–2017 年图层合并官方深拖轮廓与三组栅格描绘。2018 年图层只采用标记 covered 的部分，参考[描绘方法和原始进度图出处](https://github.com/lilani-dk/mh370-open-search-map/blob/main/sources/oi-2018-traced.md)。原始资料归澳大利亚、马来西亚及中国政府等权利方。地图和派生空间数据按 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 提供，改动包括投影、裁切、合并、缓冲与差集。
- ga0.png 为 [AusSeabed 深拖轮廓透明图](https://warehouse.ausseabed.gov.au/geoserver/wms?service=WMS&version=1.1.1&request=GetMap&layers=ausseabed:MH370_Phase_2_Sonar_Imagery_Backscatter_Inverse_Deep_Tow__SSS__5m_2018_L0_Coverage&styles=&bbox=92.25,-35.1,92.95,-34.6&width=1280&height=1110&srs=EPSG:4326&format=image/png&transparent=true)，用于局部检查。可选的航迹核对需从上面的地图项目另取 caption-tracks.geojson 放入同目录。航迹由 MH370-CAPTION 整理，另有使用条件，未分发，也不参与面积运算。

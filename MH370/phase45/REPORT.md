# 用三颗接收卫星检查第 43 轮反推时钟

**与轨道相容。** 所检验的 24 个定位格里，18 个在推算时刻至少有一颗候选接收星处于地平线上方。把累计时差保持不变，只把整条船的时钟平移，在 24 小时内每 10 秒取一组共 8640 组，只有 18 组也达到 18 个，占 0.208%。这是时间平移对照的比例，不能读成时钟出错的概率，更不能读成飞机身份的概率。

![接收时钟检验](ship_time.png)

## 从何而来

先有[仅用逐日时间归属的界限](../phase43/REPORT.md)，后找[当年轨道](PLAN.md)。[Orbcomm 与两颗卫星的资料协议](https://www.sec.gov/Archives/edgar/data/1361983/000095012310089589/c06073exv99w1.htm)及 [VesselSat 编号](https://space.skyrocket.de/doc_sdat/vesselsat-1.htm)用于挑选。2014 年 4 月 2 日的 [CelesTrak Orbcomm 目录](captures.csv)列了 FM39，未列两颗 VesselSat。最初若干历史目录未取得这两颗的近时文件，后用公开 [IAU CPS SatChecker 轨道接口](https://satchecker.readthedocs.io/en/develop/tools_data_access.html)取 2014 年 3 月 3–12 日历史根数，返回标注源为 Space-Track。[请求记录](other.csv)含各项 SHA256。为与已知天气星交叉核，另取 Suomi NPP，在[与第 18 轮逐行数值比较](npp.csv)时 7 个历元全部一致，18:55:37.18 位置差在数值精度内为零。两份同源轨道只校验使用方法。

第 43 轮使用的日界推理不依赖全部日内顺序。此处增加假设，海上段一路向西且每个格记时代表一次连续到达，按第 43 轮末次记录区间中点，以各段秒数倒推或正推。各次取最接近的 TLE，经校验和、SGP4、近似格林尼治恒星时与 WGS84 当地天顶求仰角，不作大气折射、天线增益或接收能力修正。时间平移对照使用每次对应的同一组根数。没有卫星接收机唯一清单和报文级时间。

* [3 月 6–8 日 7 个时刻](geometry.csv)有 6 个几何可视，在第 43 轮整段时间不确定性内为 5–6 个。3 月 7 日末次格上方 VesselSat 1 在 19:03:38 UTC 的仰角约 72.9°，从 19:02:46 到 19:04:30 为 57.3–74.9°。3 月 8 日 10:37 的位置三颗均不能解释。对照时移能达到至少 6 个的占 2.00%，也出现了 7 个全中的平移。[三种仰角阈值](controls.csv)。
* 先完成上述计算，随后将相同检验向西延长到 3 月 9–10 日。新增 17 个定位格里，12 个可视，且均超过 10°，该阈值的整体平移达标比例 0.093%。两天的日合计之前已用于约束时钟，过境几何未参与反推。[全部时刻](angles.csv)与[阈值敏感性](extension.csv)中，合并后按 0°、5°、10° 分别命中 18、16、14 次，平移达标为 0.208%、0.463%、0.521%。只用两颗 VesselSat 命中数相同，FM39 未单独解释新的点。
* 未解释的时点允许其他接收机、近岸接收、小时数为多次累计、空间合并或时间错误。整组的多次过境相关，未将它们相乘，也未用最能对上的平移重估时钟。没有查到同日的全部商船。该结果至多支持排除这一艘渔船作为亮点的解释。

## 复查与署名

首次联网运行 python orb.py fetch、python capture.py、python public.py info、python other.py。有效轨道只需要最后一步；第 46 轮另需公开的 SATCAT。前面无关通道部分会返回 401、403 或超时，保留访问限制。安装第 18 轮采用的 sgp4 2.27，依次执行 python reception.py、python later.py、python figure.py。later.py 需要第 43 轮缓存。目标位置和候选编号与光学影像验证相互独立，完整证明仍以来源文件为准。

本研究使用国际天文学联合会 IAU CPS 的 SatHub 数据及 SatChecker 服务。SatChecker 由 NSF NOIRLab 托管，获美国国家科学基金会 AST 2332735 和 AST 2332736 支持。本文结论仅代表本次分析，与 NSF、IAU、NSF NOIRLab、SKAO、ESO 或 IAU CPS 的机构立场无关。[项目致谢说明](https://satchecker.readthedocs.io/en/latest/acknowledgements.html)。

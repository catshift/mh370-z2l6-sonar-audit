# 比较航路复杂度与燃油的补充安排

已看 18:02 和 18:22 两组拟合，FL350 约 21:10 改向的一类在若干留一试验中表现不错。21:10 是通过此前试算选择的。以下**在已有资料上作内部验证**，不声称有新的盲测样本。

- 固定 18:02 趋势速度先验，允许 18:22–28 的短暂横向调整。每次扣掉一个南段观测窗口，用其余窗口在五种导航方式及五个可选时刻中重新选模型。分别比较无改动、改向、改速、两者都改。记录被留出的测距和频偏、命中边界及训练阶段选中的时刻，比较全组预测误差。保留只按大圆模式的对照。另试将北段绕行去掉、加入 T 组或放宽时延和频偏尺度。
- 用无南段改向的基线，检查扫描时刻引入的偶然改善。实际航路、噪声相关性、预热和温度都不完全已知。模拟仅回答在指定模型下的误判风险。
- 用[马方调查报告 PDF 第 97 页](https://www.mot.gov.my/my/Laporan%20Siasatan%20Mh370/01-Laporan/MH370SafetyInvestigationReport.pdf#page=97)中的零燃油重量、[波音附件](https://www.mot.gov.my/my/Laporan%20Siasatan%20Mh370/02-Appendices/Appendices%20Set%201%20-%207%20Appendices%201.1A%20to1.9A/Appendix-1.6E-Aircraft-Performance-Analysis-MH370-%289M-MRO%29.pdf#page=5)的燃油量和续航数据，以及公开动力学模型做拟合外验证。对照温度、发动机差异与爬降的影响，并在预设误差尺度上重估位置。以 [ATSB 2015 估计](https://www.atsb.gov.au/sites/default/files/2022-12/AE-2014-054_MH370-Definition%20of%20Underwater%20Search%20Areas_3Dec2015.pdf#page=12)约 00:17:30 为参照，不当作已测得的时刻。另试由 M0.83 逐步减至接近 M0.80 的航速计划。注意标准温度和实际温度下的真空速差异。
- 原始 [OpenAP](https://pypi.org/project/openap/2.6.2/) 在一个 FL350 测试点高估巡航油耗约 70%。保留其未校正结果，以波音表同高度或留出高度交叉验证校正模型。以此前机载数据和 [Ulich 等人 2020 年推算示例](https://www.dropbox.com/scl/fi/xa15sxl5ctvxxsyo4exs5/2020-03-07-Final-Resting-Place-of-MH370.pdf?dl=0&rlkey=16415od1l69abxjszodmreylv)第 112 页核对，不重复计入来自相同制造商数据的约束。

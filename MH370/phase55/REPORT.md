# 第 54–56 轮　先假设测线从远处经过

[ATSB 行动报告第 95–96 页](https://www.atsb.gov.au/sites/default/files/investigation-reports/operational-search-for-mh370_final_3oct2017.pdf#page=95)、[第 223 页](https://www.atsb.gov.au/sites/default/files/investigation-reports/operational-search-for-mh370_final_3oct2017.pdf#page=223)与[第 233 页](https://www.atsb.gov.au/sites/default/files/investigation-reports/operational-search-for-mh370_final_3oct2017.pdf#page=233)提供了测线间隔和量程背景。按典型相邻中心距 1,700 m，左右各测约 1,000 m，真正同时在两线范围内的横带只有约 300 m。落在这条重叠带里与距测线中心只有两三百米，是两种不同情形。

- [历史正对照](../phase54/contacts.csv)从 43 个接触记录出发，组合不同地形、可用记录和距离解释。未给左右时两侧都算。在可以比较的记录中，没有找到两侧都被预测遮挡的正例。已被发现的目标有选择偏差。不能据此标定未见目标的探测率。
- [第 55 轮主试验](PLAN.md)要求同一点在 30°、45°、53°、60° 下，把两侧横距配成 (700,1000) 至 (1000,700) 共七种，海床上 2 m 目标、仪器离底 125 m，GA 和 GMRT 两套地形每一组合都遮挡。另要求只见一层且图像低。以 1 km 圆中交集的面积排序，考察 100–200 m 仪器高度和 0–10 m 物高。[参数](sensitivity.csv) · [原排名](ranking.csv) · [5 m 重采结果](fine.csv) · [局部多边形](areas.geojson)
- Q01 的 0.5226 km² 单层弱值中有 0.1052 km² 通过主试验。4,208 个 5 m 样点的重心约为 **37.72535°S、88.41557°E**。这是 T2 附近的一处局地筛选结果。默认条件限定的全是远距离重叠，尚未使用实际过线位置。
- [第 56 轮](../phase56/PLAN.md)扩大到四种旧图的全域，新增 Go 层单独标定。先以 GA 条件筛查，[外区粗网格](../phase56/summary.csv)最大约 0.068 km²，没有超过 0.10 km² 的例子。再以第二套地形[复裁 39 个窗口](../phase56/validation.csv)，包含外区和原位置对照。T2 圆心直接取值会得到约 0.121 km²，但完整地形只占约 45%，没有通过资料完整条件。Y01、Q01 的圆高度重合，不是两个独立候选。不同重采原点导致面积有少许变化。

**Q01 不能继续按 0.1052 km² 盲区报告。** [下一步](../phase59/REPORT.md)从范围外的原图纹理反推过线位置，在相同 4,208 个点上验证这一假设。

地形和声呐来源及许可见[第 49 轮](../phase49/REPORT.md)。图层交集是研究用派生数据。

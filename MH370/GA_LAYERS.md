# 澳大利亚地球科学局的公开地图数据

[Geoscience Australia 引介](https://www.ga.gov.au/scientific-topics/marine-and-coastal/showcase/mh370-data-release)及[故事地图项目](https://www.arcgis.com/home/item.html?id=038a72439bfa4d28b3dde81cc6ff3214)。取自该机构的公开 ArcGIS 服务。**位置为示意**。地图层不能当作有精确时标的直接观测。不同图层甚至可能对同一位置采用不同取整、标绘或概化。

© Commonwealth of Australia (Geoscience Australia) 2017。除另有注明外，依 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 标注。ACARS 服务另署 ATSB。海面搜救范围的元数据还说明对原始 KML 的使用许可在核实中。此目录不重发原图层，只列公开查询、测量、变换和统计。未将素材用于暗示官方认可。原出版者保留相应权利。

运行 [ga_public.py](ga_public.py) 经服务声明的图层号请求 GeoJSON，经纬度为 EPSG:4326。折线另请求带 z 的 JSON。检查条目数、没有截断标记及 [响应哈希](ga_sources.csv)。服务器若改变字段、精度或响应顺序，应先核对实际几何，不要无条件覆盖历史摘要。

| 原始服务 | 用途和边界 |
|---|---|
| [RADAR_Points](https://services1.arcgis.com/wfNKYeHsOyaFyPw3/ArcGIS/rest/services/RADAR_Points/FeatureServer/1) 与 [RADAR_Polylines](https://services1.arcgis.com/wfNKYeHsOyaFyPw3/ArcGIS/rest/services/RADAR_Polylines/FeatureServer/1) | 两个标点与三条折线。OID 1 仅为连接两点的线，OID 2 含 10 个分段，部分回折或反向，OID 3 为较早的路线。不能直接把每个顶点当作相隔 10 秒的先后位置，也不能用后两段的零高度判断飞行高度。 |
| [ACARS_Points](https://services1.arcgis.com/wfNKYeHsOyaFyPw3/ArcGIS/rest/services/ACARS_Points/FeatureServer/1) | 最后一次机载位置报告的示意位置。 |
| [Possible_MH370_Debris_Recovered](https://services1.arcgis.com/wfNKYeHsOyaFyPw3/ArcGIS/rest/services/Possible_MH370_Debris_Recovered/FeatureServer/0) | 26 个残片图标，按属性 ItemID 与马方表关联。只能作地名位置的另一组参考，鉴定和发现日期以马方报告为准。 |
| [Search_And_Rescue_Search_Area2014](https://services1.arcgis.com/wfNKYeHsOyaFyPw3/ArcGIS/rest/services/Search_And_Rescue_Search_Area2014/FeatureServer/0) | 387 个分日面。缺日、重叠和搜索是否实施要另核，不能视为实际检出率或海底声呐覆盖。 |
| [第七弧](https://services1.arcgis.com/wfNKYeHsOyaFyPw3/ArcGIS/rest/services/7thArc_SingleLine/FeatureServer/0)、[航迹概化线](https://services1.arcgis.com/wfNKYeHsOyaFyPw3/ArcGIS/rest/services/Generalised_Flight_Path_Probabilities/FeatureServer/0)、[宽搜索范围](https://services1.arcgis.com/wfNKYeHsOyaFyPw3/ArcGIS/rest/services/WideSearchArea/FeatureServer/0) | 可用于几何对照。42 根概化线不能当作从后验分布独立抽到的样本。 |

感谢 [CAPTION 的 2024 年提取说明](https://www.mh370-caption.net/index.php/digital-radar-data-kl-lstrp/)。仅用[工作簿](https://www.mh370-caption.net/wp-content/uploads/Geoscience-Radar-Data-KL-LSTRP-published.xlsx)内第二张表的原始 JSON 作历史对照，无需在 Excel 中运行。 [ga_check.py](phase8/ga_check.py)逐点核对，12 个分段共 502 个顶点的 x、y、z 与本次公开服务完全相同。未使用其作者另行赋予的时间或对原因的推测。

# 复原 2022 年地图的位置

源文件为 C. Yule 等的 [MH370 Data Review – Final Report，2022 年 3 月 8 日，表 2、表 3、图 2、图 3](https://www.atsb.gov.au/sites/default/files/2024-02/mh370-data-review-2022-final-report-v2.pdf)。核对了官网文本及图注。用于提取原始 JPEG 的是当时社区分享的[同题副本](https://www.dropbox.com/s/iy5yx89wi349lgk/mh370-data-review-2022.pdf?dl=0)。SHA256 在 `review.py`，没有假设与后来网站上的版本逐字节一致。图中“拟议地点”只作坐标校验，不表示接受该提案。报告没有在这里提供测线的精确地理坐标。

- 在原始 JPEG 以左上像素中心为 (0,0)。从边框刻度分别拟合图内横纵起点和比例。比较 WGS84 / UTM 45S、46S、47S 以及 Web Mercator，不对原图作任意旋转。45S 在两张图上都最好。详见 [map_fit.csv](map_fit.csv)。图 3 只在左和下边框有刻度，单靠刻度难以排除旋转。中心位置没有参加拟合，作为复核。图 2 还用 GA 官方 GP-038_ROV 校对，其预测位置为 (553.04, 697.65)，落在约 (553.5, 697.5) 的旧目标符号内。
- 图 3 的 21 处经或纬度边框刻度对应的单方向残差 RMS 约 16 m，原图一个像素投影距离约 92 m。再按 GA 150 m 投影网格的海深生成模拟明暗。网格棋盘黑格用于拟合明暗参数，白格作平移验证，两种图层共享早先搜寻的测深来源，检验的只是配准。36 个合格白格中 34 格在原位相关性最高，相关中位数 0.52。向上下约 455 m 并左右不同距离平移的对照相关中位数约 0.13。详见 [map_registration.csv](map_registration.csv)。线宽、颜色压缩、图例遮盖和手工读数另有误差。
- 图 2 刻度残差 RMS 约 67 m，投影像素约 206 m。黄色标记按离提案中心距离排号，再由图上编号核对。图 2 标记直径约 2 km，应在数百米范围检查配准敏感性。`human` 指复查推测为人造的单独目标，`geo` 指地质。三个人造目标 GA_03、04、11 和另外八个均经专业人员复核，被认为不太可能来自飞机残骸场。
- 图 3 鲜粉色按固定阈值提取 11 个连通区的中心。数字恰巧也为 11，和图 2 的 11 个目标没有对应关系。阈值变化会导致并合或分裂，制图符号不能用于反推面积。浅紫色长条按肉眼勾画可见的四段中心线，中间间断处未连接，未判断哪几段属于报告提到的约 21.7 km² 单一低检出率区。沿线约每 100 m 放一个点，并置两侧约 100、200、400、800、1,200 m 平行参照。另记录 5 处有辨识度的其他色块。见 [review_markers.csv](review_markers.csv) 和 [review_lines.csv](review_lines.csv)。经纬度保留位数供复算，不能作精度声明。
- 运行 `python review.py`、`python geolocate.py`。需要第二轮的 [海深栅格](https://files.ausseabed.gov.au/survey/Southern%20Indian%20Ocean%20(MH370)%20Bathymetry%202017%20150m.zip)，解压的 `Southern*.tif` 放在 `../phase2/`。所有文件均为基于原资料的计算与描绘，不是官方 GIS 边界。

Source: Governments of Australia, Malaysia and the People's Republic of China, 2018. Geoscience Australia, MH370 search datasets. [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

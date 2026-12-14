# 第 46–48 轮　从轨道机会查到实际影像

**没有获得能辨认飞机的第二次成像。** 最值得核查的接近机会之一是 23:58–00:00 UTC 的 RADARSAT-2。加拿大公开目录在该时间附近只列了两项，均在北半球。另两条检索路径实际读到了夜光图和热红外图，但对候选点均缺乏分辨力。

## 加拿大雷达卫星

用 [SatChecker 历史轨道](https://satchecker.readthedocs.io/en/develop/tools_data_access.html)查询 43 颗公开气象、遥感、成像卫星，39 颗有可用根数，四颗 DMSP 在该接口未取到。传播至 2014-03-07 夜，地固坐标考察 18:55 亮点、较早两次光源及 20–40°S 每 0.25° 的等时延弧，还逐时查[两条条件航迹](../phase30/REPORT.md)。[固定位置窗口](../phase46/arc_windows.csv)按离轴角 ≤57°、时间差 ≤一小时筛选，时间首尾是极值，中间未必连续。仪器实际侧视与指向可能更窄。

[动态轨迹交会](../phase46/moving.csv)中，两方案和 RADARSAT-2 最近于 23:58:46 和 23:59:30，离轴约 40.4° 和 31.0°。按 [Natural Resources Canada EODMS](https://www.eodms-sgdot.nrcan-rncan.gc.ca/) 的 Radarsat2RawProducts 实际采集时间查询 [23:25–00:36](probe.csv)。只得到 [5239725](https://www.eodms-sgdot.nrcan-rncan.gc.ca/wes/Client/?entryPoint=resultDetails&resultId=5239725&collectionId=Radarsat2RawProducts) 和 [5239690](https://www.eodms-sgdot.nrcan-rncan.gc.ca/wes/Client/?entryPoint=resultDetails&resultId=5239690&collectionId=Radarsat2RawProducts)，分别在 38.95°N、40.20°N。改查当日 00–04 时全球有 46 条。

逐日读取 3 月 7 日至 4 月 10 日全球共 10,353 条，逐条核对完成标记、返回数、时间和标题经纬度。两次窄时段查询均与日表相等。75–110°E、18–47°S 有 [65 组](southern.csv)，最近于第 37 轮漂浮物位置的标题中心仍约 170 km，且晚十天以上。中心距离不能替代实际影幅的交集。仅取过 [4 张目录缩略图](thumbnails.csv)，未订购任何影像。阴性只限该公开库，不能外推至未公开场景。[逐日清单一](early_n.csv) · [二](south_n.csv) · [三](follow_n.csv)

## 第二台夜光相机

[公开 DMSP OLS 单轨档案](https://worldbank.github.io/OpenNightLights/wb-light-every-night-readme.html)中实际读取 F15 的可见、红外、定位及标记层。[21 个裁切检查](../phase47/screen.csv)区分矩形外框与有效覆盖。3 月 7 日标作 18:25 的文件在目标附近无有效像元。标作 20:06 的文件有覆盖，标签为整轨文件标时，不能当成这个位置的准确成像秒。以图表海面点取值为 3，5 km 内最高也是 3，20–50 km 环内中位数 2，95 百分位 3。[同图 15 个 NPP 亮源](../phase47/pixels.csv)的 5 km 最大值全部在 3–5。两次较早飞行对照的结果也只有 3–5。无同时观测的保证，移动目标无法按同一坐标检验。

## Aqua 热红外

NASA [CMR 原始目录查询](access.csv)确认 19:05 和 19:10 有 Aqua 资料。[历史 Aqua 夜间 31 波段显示图](https://gibs.earthdata.nasa.gov/layer-metadata/v1.0/MODIS_Aqua_Brightness_Temp_Band31_Night.json)按 1 km 网格第 6 级取 3 天的 6 张瓦片，按[色表](https://gibs.earthdata.nasa.gov/colormaps/v1.3/MODIS_Brightness_Temp_Band31.xml)转回亮温区间，仅采信完全匹配和不透明的像元。5.36°N 对应行 18，两个新预测点在行 19。3 月 6 日这几个小圆缺值，保留缺值。[新增请求](b31.csv)

在 19:10:36.5 和 19:10:38.3 的模型近点，按约 10.65、12.55 km 几何高度把航空器投影至地表，投影修正 5.47、6.43 km。影像上分别查 3.486°N、93.971°E 和 3.375°N、93.954°E。两处都在 294.8–295.4 K 档，与 5–20 km 环中位数同档。3 km 邻域也只相差约一档。[位置与邻域](projected.csv)。时刻来自近点估算，没有原扫描时钟。日图层可能混合近邻扫线，不能把显示瓦片当作定标的单帧。

一个理想极限试验。取 11 μm 黑体辐亮度，1 km² 内 295 K 背景中有 1,000 m² 的 220 K 区，线性面积混合再反解温度仅降低约 0.051 K。要降 0.6 K 约需 11,648 m²。一个 900 K 的 10 m² 热源只改变约 0.016 K。未预测真实蒙皮和发动机温度，不含光学扩散、视角、透过率。即使正好跨过显示分档也不足以识别。这次无异常没有淘汰任何航法。[对比表](contrast.csv)

[NOAA-19 与相关热红外的目录](metadata.csv)中有 MHS 与 AVHRR 衍生数据条目。未取得可作身份判断的实测高分辨率帧。其他检索中亦有超时、需登录或只有产品目录的情形，均保留在记录中。[复算](../REPRODUCE2.md)。

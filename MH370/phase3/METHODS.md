# 数据出处与复算说明

本目录为第三轮的输入与计算脚本。运行依赖见 requirements.txt。Windows 绘图使用微软雅黑，其他系统请更换 style.py 中的字体路径。无需重新下载即可复算。

## 复算顺序

1. 用 python drift.py 生成浮标外推结果和四批模拟。用 python proxy.py 运行额外两个漂移假设。用 python timingtest.py 将重点情景扩大至每格 3,000 条轨迹，再用 python arrival.py 对比首次到达时间。用 python results.py 生成主图、比例和浮标误差汇总。
2. 用 python early.py 读取上一轮的 profiles.csv，对比 18:39:58 至 19:41:03 的直飞距离和可用时间。调用 arcsource.py 中来自第一轮的测距公式，计算 20,000 英尺假设下的第七弧。起点依次为南纬 26、28、30、32、34.25、35、36、37.5、38.25、39.5 度。小数位仅用于复算。
3. 用 python benchmark.py 和 python matching.py 分别执行像素背景和等大邻域测试。报告使用后者。用 python style.py 绘制控制图。瓦片保存在 tiles 文件夹，缺片时会从原始公开地图读取。

## 输入和出处

- [NOAA 全球漂流浮标计划](https://www.aoml.noaa.gov/proj/global-drifter-program/)和[六小时数据说明](https://www.aoml.noaa.gov/phod/dac/dac.html)。gdp.py 按 gdp.json 描述从 NOAA 公共 AWS 存储的 gdp6h_ragged_sep23.zarr 抽取 2014 年 3 月 8 日至 2015 年 8 月 1 日的记录。buoys.npz 的五列为浮标标识、UTC 秒、东经、北纬、失去水下拖伞的 UTC 秒。浮标有水下拖伞时会更受次表层水流影响。六小时位置为质控插值结果。
- [BRAN2020 数据集](https://doi.org/10.25914/6009627c7af03)及[Chamberlain 等论文](https://essd.copernicus.org/articles/13/5663/2021/)。从澳大利亚 NCI 的 BRAN2020 每日平均流速数据抽取 2.5 米深层。每月从第 1 天起隔 3 天取样，0.1° 原网格每 5 点取 1 点。资料区约 45°–112°E、10.9°–45.9°S。经纬度及时间用线性插值。邻岸缺值用最近湿格延拓供插值，按最近格判定进入陆地。超界和入陆轨迹停止。区域以外的回流未模拟。
- [NOAA NCEP/NCAR 再分析](https://psl.noaa.gov/data/gridded/data.ncep.reanalysis.html) 10 米风，原始六小时间隔。fields.npz 含 t、y、x、v、tw、yw、xw、w、land。时间单位为自 2014 年 3 月 8 日 00 UTC 起的天数，v 与 w 依次存向东、向北流速和风速，单位 m/s。空间网格比留尼汪岛粗，因此只计算经过邻近海域的比例。
- 原始资料若需重新抽取，运行 gdp.py、wind.py、ocean.py、grids.py，耗时取决于网络。取数思路参考 [Lilani 的公开数据项目](https://github.com/lilani-dk/mh370-open-search-map)。本轮的轨迹外推、粒子积分、抽样和统计代码自行编写。
- [Geoscience Australia 的 MH370 Phase Two Web 地图](https://www.arcgis.com/home/item.html?id=405dadf0fdef483392e3f674053c1f09)，[声呐目标目录](https://www.arcgis.com/home/item.html?id=53b12c81b3024726936859b84fa6692a)，资料由澳大利亚、马来西亚和中国政府提供，按 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 标注。裁切并叠加比例尺和坐标圈。已知沉船按[西澳博物馆第 322 号报告](https://museum.wa.gov.au/maritime-archaeology-db/sites/default/files/no-322-mh370-shipwreck-analysis.pdf)第 8、33 页坐标。两处沉船也在 43 个目标中，不能算成 45 个独立目标。
- 航线示例点取自 [Ashton 等表 9](https://www.cambridge.org/core/journals/journal-of-navigation/article/search-for-mh370/D2D1C4C99E7BFDE35841CFD70081114A)。沿用第二轮的 turnFuel 设定，允许 21:41 改变一次航迹方向并以 12 分钟为续航偏差的评分尺度。18:39:58 位置在 7.5°N、94.4°E 周围另取半径 50 和 100 km 两圈，每 15° 取一点，速度取 440、480、520 节。这些是假设检验，不能当作位置测量或速度限制。

## 统计口径

每类浮标每个预测期至多取同一标识一次，优先选择最早连续记录，起始位置限定在 49°–108°E、14°–42°S。去掉拖伞状态改变前后一天，保留预测期内五种设定都未触陆、出界的共同样本。validation.csv 给出中位大圆距离误差以及相对起点不动的改善率，负数表示误差变大。以浮标为单位配对有放回抽样 3,000 次，仅量化当前样本的变动。不同浮标可能受同一涡旋影响。

粒子各自的东西和南北初始位置扰动标准差各 10 km。默认步长 12 小时，中点法推进，湍流随机位移按每轴标准差 √(2KΔt)，默认 K 为 300 m²/s。第 508 天截止。main、replicate 每格各 400 粒子，diffuse 每格 250 粒子且 K 为 1,000，fine 每格 200 粒子且步长 6 小时。proxy 按每格 800 粒子另作比较。recent150 表示最后 90 天曾进入 150 km 范围，不限首次到达。所有发射粒子均计入分母。若轨迹出界前未到达，之后无法再贡献命中，所以要同时看 early_discontinued。角度相对于风吹去的方向，正为左。比例不是事故概率。

声呐对照取 14 级显示图的绿色通道作亮度代理。指标为半宽约 55 m 和 200 m 两个方窗均值之差的绝对值，以及小方窗内标准差。圆形邻域内取中位数，比较距中心 280 m、430 m 两圈各 16 个邻域。每个邻域至少 80% 的位置有效，每个位置两个窗口需至少 98% 可见。目标旁至少 20 个有效对照方可报告百分位。显示颜色不等于仪器原始回波。两个沉船案例不足以估计一般检出率。

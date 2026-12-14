# 用实际卫星测高轨迹检查水位坡向

已看到固定位置在多个流场的结果、旧模型报告对海面高脊的说明和部分短期海温检验。已读取 NOAA RADS 若干轨道文件的时间、变量、起始经度和航迹等元数据。以下口径确定时尚未提取调查区的海面异常数值。这些测高观测可能已进入不同海洋产品的同化过程。下面比较是对输入一致性的检验，不能认作独立的模型外验证。

- 取 Jason-2、CryoSat-2、SARAL 的公开逐轨资料。按周期、轨道编号和少量已知位置预选从 2014 年 3 月 8 日至 23 日约 04:00 UTC 经过附近的轨道，随后一律按文件中的测量时间、经纬度截取 87.5°–96.5°E、32°–39°S。另保留前后各约半天便于检查。预选可能遗漏轨道，不声称穷尽所有数据。海洋高度变量为产品已校正的 ssha，单位米。
- 保留公开元数据标为开阔海域的有效观测，检查测距可疑、雨冰和轨道质量标记，剔除绝对值超过 1 m 的异常值。分轨比较原测量与约 30–60 km 平滑后的剖面。轨道间距不均匀，稠密采样不能替代跨轨观测。
- 直接比较两版 IMOS 的 GSLA。BRAN 的 eta_t 是模型海表高度，比较时扣除 IMOS 的 GSL − GSLA 估计的平均海面地形，并消去每轨的中位差。另看仅扣每轨偏差的版本。平均面定义和物理校正差异仍会影响比较。对有足够观测的轨道考察剖面相关和误差，特别关注离 35.6°S、92.8°E 近、时间靠前的轨道。利用南半球地转平衡的符号检查坡向，不用单条轨迹推断完整流向。
- 来源为 [NOAA Laboratory for Satellite Altimetry 的 RADS 说明](https://www.star.nesdis.noaa.gov/socd/lsa/RADS.php)、[公开文件](https://www.star.nesdis.noaa.gov/pub/sod/lsa/rads/data/)、[IMOS 近实时场](https://thredds.aodn.org.au/thredds/catalog/IMOS/OceanCurrent/GSLA/NRT/2014/catalog.html)和 [IMOS 延迟场](https://thredds.aodn.org.au/thredds/catalog/IMOS/OceanCurrent/GSLA/DM/2014/catalog.html)。

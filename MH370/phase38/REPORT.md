# 摄影几何能把阴影方向限制到哪里

**只有曝光机会窗，无法从轨道推出准确曝光时刻。** 3 月 23 日白天只有一次近距离过境能在这里测试的指向范围内看见四幅图中心。四个中心到卫星距离最小时分别约为 UTC 04:09:08、04:09:06、04:08:56、04:08:54。与 [CSIRO 第 III 部分](https://www.atsb.gov.au/sites/default/files/2024-02/mh370_csiro-ocean-drift-iiil.pdf)约 04 时的说法相容。

[3 月 31 日](https://web.archive.org/web/20140331090755id_/http://www.celestrak.com:80/NORAD/elements/resource.txt)和[4 月 2 日](https://web.archive.org/web/20140402202447id_/http://celestrak.com/NORAD/elements/resource.txt)的 CelesTrak 地球资源卫星档案中均有 Pléiades 1A，编号 38012。[文件表](dated.csv)记录回放和 SHA-256。先以 CDX 的 Base32 SHA-1 校验原件，再验两行根数的行校验和。[摘录顺序](phr1a.txt)依次为两份近时记录、2013 年 12 月和 2014 年 6 月的远时对照。

* SGP4、近似地固变换及 WGS84 地平角见[计算](viewpoint.py)。东北图两个近时最近接结果 04:08:53.802 和 04:08:53.758，两份同源轨道的差值不是测时精度。远时记录回推可差 4–6 分钟。用 PyEphem 4.2.1 重新传播同一组根数和独立计算太阳位置，卫星方向差至多 0.0046°，距离差至多约 40 m。仍有轨道修正、地球自转及定点误差。[全部候选](passes.csv)。
* 按卫星一侧偏离天底角分别限于 25、30、35、40、45、47、50°，每个机会窗均取 61 个样点。这些是敏感性条件，逐幅独立，未要求同一轨道上真的能排进四个拍摄动作。采用 47° 时最宽联合包络为 04:06:56–04:11:09。[角度定义可参考 Airbus 用户手册](https://storage.googleapis.com/p-ssp-iep-prod-8ff-strapi-uploads/210415_Airbus_Pleiades_Imagery_user_guide_be12b8f35b/210415_Airbus_Pleiades_Imagery_user_guide_be12b8f35b.pdf#page=92)。[范围表](bounds.csv)的方位以最近接为中心展开，超过 360° 时按整周归算。
* [NOAA 近似日位公式](https://www.gml.noaa.gov/grad/solcalc/solareqns.PDF)给出物体底部至日影的水平朝向 221.85–224.58°。关闭折射的 PyEphem 复算为 221.36–224.08°，相差至多 0.51°。[逐时比较](audit.csv.gz)。另试 JPL Horizons 接口连接超时，未引用其结果。
* 影像中的亮点如果取物体顶部，拍摄视差会移动亮点。把顶部沿视线投到海平面，定义东、北、天向量 s 指向太阳、v 指向卫星，单位高度的顶部表观位置至日影的水平向量为 `v水平/v天 − s水平/s天`。东北图最近接的近似方位为 233.1°，以独立日位计算在 25° 指向约束下约 220.3–255.8°，30° 时 217.9–265.9°，47° 时 209.9–318.3°。这些范围只能评估几何兼容性。同一幅图不能为每个亮点自由选择不同拍摄时刻，海面也并非水平漫反射面。

因此，[第 37 轮](../phase37/REPORT.md)的西向暗边不能凭地面日影方向排除阴影，也不能在缺少拍摄姿态时用来反推物体高度。最有价值的是原始 DIMAP 影像头中的逐行时刻、视向、辐射和处理参数。

复算需第 18 轮的 `sgp4==2.27` 及 `ephem==4.2.1`。本目录运行 `python viewpoint.py --offline`、`python audit.py --offline` 直接从摘录生成结果。若要重新获取原件，用 `python gp.py`、`python dated.py` 后不带离线选项复算。[其他目录](catalogues.csv)仅记录核查过程。

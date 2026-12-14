# 公开地图在三个对照上失效

**不采用这组图层给 2014 年排船，也不把 2025 年该船的缺报当成停搜。** 使用 Global Fishing Watch（GFW）的公开 ArcGIS 服务开展非商业分析，数据权利及署名归 GFW，见 [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/)。原图块只保留在本地缓存，仓库只发布检验值、源网址与散列。

## 日期

[GFW 公告](https://globalfishingwatch.org/platform-update/explore-global-fishing-watch-data-via-esris-arcgis-online/)谈及从 2012 年起的船位系列。[公开日图服务](https://www.arcgis.com/home/item.html?id=7d8249a1f54b4524ab6b716b5cceb427)的时间切片实际上从 2020-01-01 开始，到 2025-12-31 为止，逐日计 2187 张，另缺 2021-04-04、2021-11-09、2023-08-03、2023-12-20、2025-07-01。月图 72 张，年图 6 张。检查同一机构的 [12 个图层](calendar.csv)，没有覆盖 2014、2018 或 2026 的日期。此处仅指这次公开访问的快照，母数据库还有其他授权渠道。

## 同一响应被赋予了两种意义

依 [Esri 时间切片查询文档](https://developers.arcgis.com/rest/services-reference/enterprise/image-tile/)取各服务自己的 sliceId，无需登录。采用原生第 7 级，每格 0.01°，经纬网起点为西经 180°、北纬 90°。用 [LERC C 接口](https://github.com/Esri/lerc/blob/master/src/LercLib/include/Lerc_c_api.h)解码，逐块核维度和有效像元，包括 F32 和字节格式。保持无数据与零的区分。

* 初查发现不同图层有相同结果，再增加杭州湾、鹿特丹、东京、新加坡、珠江口等地和其他日期的对照。共 12 对当日渔业作业图与船位图，11 对非空（3703 个正值），12 对当日 SAR 匹配与未匹配图，5 对非空（1571 个正值），**24 对均逐字节相等**，包含切片序号不同的配对。[配对表](compare.csv)与请求散列见 [初查](panel.csv)、[另取地区](paired.csv)。
* 单一度量内部则相当一致。2025 年 3 月南印度洋第 49 行 106 列，31 日逐格相加 1755.62，与独立请求的整月图最大差约 1.2×10⁻⁷，共 1610 个正值月格。不同日期的内容确实有变。2020 年 3 月 6–8 日另与第 43 轮独立发布的 GFW v3.0 渔船表对比，公共日图 704 个正值格与 v3.0 的 3462 个船位格仅重合 371 格，其中与作业时数逐格接近的 22 格。[分区表](cross_product.csv)。供应商版本与抽样机制也可能不同，不能判定哪边“正确”，更不能断言服务永久如此。
* [2025 年 3 月 15–27 日搜寻船小时位置](leg.csv)取自第 34 轮第 2 航次。312 个时刻，285 个在该块内，离边界至少 10 km 的 263 个中，船位图同日 10 km 内正格为 **0**。时间控制只依 KML 自带 UTC；日期错位、分类和覆盖都可能影响此项。因此没有把 2020 日图用于夜光身份判别，亦没有将空 SAR 层解释为某日卫星看到一片空海。

这些对照只约束本次实际得到的响应，未确定是制图、转发缓存或数据制作中的哪个环节造成。没有借用私人访问令牌或导出整套图。

## 重算

在本目录，使用第 34 轮 KML 和第 43 轮指定的 2020 年 3 天原档缓存。首次访问需要网络。系统可用 libLerc 或 rasterio 的配套库。

```text
python arc.py discover
python arc.py layers
python arc.py docs
python service.py
python available.py fetch
python target.py
python decode.py
python controls.py fetch
python panel.py fetch
python paired.py fetch
python validation.py
```

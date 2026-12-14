# 第二阶段复算手册　18–108 轮

[阶段报告](STAGE2.md) · [调档索引](RECORDS.md) · [离线图](line/index.html) · [第一阶段环境](REPRODUCE.md)

## 只读检查

在仓库根目录用正常启用断言的 Python 3.10 或更高版本执行。以下两条命令只需标准库，无需下载卫星图、声呐大图或波形，也不会执行归档中其他作者的代码。建议先核对当前分支和提交。

```powershell
git status --short --branch
git log -1 --oneline
python -B MH370/verify.py
python -B MH370/verify2.py
```

- [verify2.py](verify2.py)核对[文件摘要](STAGE2.sha256)、报告内的本地相对链接、关键源表的分母、条件和总量。摘要覆盖本阶段 Git 中 phase18 至 phase108 和 line 下的文件、阶段总览、调档与复算手册、检查脚本和共用依赖说明。它保证文件与本次提交时的内容一致，无法验证上游档案的真实性。
- 例如，检查会独立解开网页内嵌的六张灰度 PNG，按原图行列回放 GeoJSON 和网页边界，逐个检查 119,486 个中心周围的 9 × 9 格，并对照带内的 57,446 个中心。还会从保留的原图小窗复算 1 km 内红外暖峰、重排两组 32 轮名次、核对全域漏计面积与航迹父样本数。只运行这些数值与图形检查可加 `--tables`。
- [line/index.html](line/index.html)可直接用浏览器打开，保持目录相对位置。追加 `#Go-0008` 可直接看带内，`#full-Go-0005` 为全宽。无浏览器时可使用 [CSV](line/pairs.csv)、[全宽](phase82/panels.geojson)及[带内](phase100/within600.geojson)边界。经度在前，南纬为负，WGS84。

## 不需要原始缓存的复算例

第一条需要 NumPy、pandas。后面的例子会重写派生文件，应在独立研究副本中执行。浏览器检查还要求已安装 Playwright 的 Chromium，在离线模式下运行，只写不入库的 preview 图片。

```powershell
python -B MH370/phase105/verify105.py
python -B MH370/line/lookup.py
python -B MH370/phase108/stress108.py
python -B MH370/line/check.py
```

[verify105.py](phase105/verify105.py)重算恢复段约束的积分和系数，对 2,907 个恢复状态逐一验证。lookup.py 将两侧原生像元、计划线和北端里程合并为 15 条索引。stress108.py 从已保存的 1,444 个控制位置重做分区阈值和注入。若版本差异使浮点数或压缩头不同，请在未改动的副本中核对摘要，在研究副本中比较数值。

在只含 Git 跟踪文件的临时副本里，加载下列版本的依赖，试跑上述前三项、[第 38 轮轨道与太阳位置](phase38/REPORT.md)的两个离线命令、[第 83 轮恢复动作校验](phase83/check83.py)和[第 104 轮制图](phase104/figure104.py)。七项均完成，复算前后跟踪文件逐字节一致。浏览器测试另行在离线页面执行。此项验收没有重新访问远程数据。

## 从外部资料再算

本次主环境为 Windows x64、Python 3.14.2。下列为已用的版本，未测试所有版本组合。直接编译的数值模块见 [native.py](native.py)，第 42、49、51、54 轮用 C++17 与 OpenMP，Windows 用 MSVC x64。其他系统需兼容的编译器与 OpenMP，制图可通过 MH370_FONT 和 MH370_FONT_BOLD 指向常规、粗体中文字体文件。

```powershell
python -m pip install -r MH370/requirements2.txt
python -m pip install --target MH370/phase18/.cache/pkg sgp4==2.27
python -m pip install --target MH370/phase38/.cache/astronomy ephem==4.2.1
python -m pip install --no-deps --target MH370/phase93/.cache/deps pymseed==1.1.0
python -m playwright install chromium
```

**材料边界。** 基线为 `beef9cf`。上游大文件、原始许可资料、已失效服务的完整响应、部分临时中间量、编译产物和浏览器未随仓库保存。保留了研究脚本、来源网址、散列、图像裁片、测量结果和敏感性表。下文是研究步骤索引，不保证所有服务能在将来无缓存重放。部分步骤会大量读写磁盘、访问网络或覆盖结果。涉及 PDF 控制点、人工判色与测线标注的地方，代码重放已记录的读数，重新选点是另一项实验。请保留失效请求与缺测行，不可按未检出或零覆盖填入。

### 先备好这些输入

1. [第一阶段说明](REPRODUCE.md)列出早期缓存。第 18–31 轮依赖海岸线、第 8 轮气象和第 17 轮航迹，第 20 轮用第 2 轮风场。第 37 轮在 phase7 内先运行 `python -c "import registration as r; r.verify()"`，核对固定 PDF，再用 ocean.py 对应的 3 月风浪子集。第 38 轮的离线轨道摘录可直接用，重取方式见[报告](phase38/REPORT.md)。第 41–42 轮要第三、五轮浮标资料。
2. 第 49–60、73、77–86、98–107 轮如需从原图重做，先恢复[第 6 轮大图和掩膜](phase6/REPORT.md)以及[第 15 轮周报](phase15/REPORT.md)。第 89 轮需由 [impacts.py](phase17/impacts.py)重建 phase17/.cache/impacts.npz。第 91–92 轮依赖第 67–70 轮气象、能量及既定航线约束。第 107 轮使用第 11 与 18 期周报的原图对象，脚本会核对散列。
3. [第 72 轮版本表](phase72/snapshots.csv)的 key 为本地记录键。archive72.py 取公开存档、核对 MD5 并计算 SHA-256。72、83、87、93 及 103–106 轮共用相应输入。运行代码使用本地实现，上游代码只供对照。船位用 [02:00 UTC 截止的版本](phase82/snapshot_4512875f3.csv)与上一批比较。第 93、96、97 轮的 BHZ 原始波形和元数据来自 EarthScope，事件筛选另用 USGS。
4. 第 103 轮按原种子分批重放一亿次。第 104 轮单次原种子检查可用 `python restore104.py ab:240:0`。ensemble104.py 的参数为进程数，`4` 对应 4 个进程，任务共 33 个起点 × 2 个目标值 × 2 个分支。已存在的一对结果与轨迹日志可被复用。重跑时须区分原种子校验和 32 个新种子，见[一条例外](phase104/REPORT.md)。第 106 轮以 100、50、25 个角度网格步长分块重建全域，最后一级最耗资源。
5. 第 108 轮温度试验取[第 18 轮](phase18/sources.csv)与[第 87 轮](phase87/field.csv)的同一曝光。archive108.py 只查目录，不需登录，未取得的 M12 无实测输出。NASA 显示图属另一条相对独立的处理流程。复算 [tiles108.py](phase108/tiles108.py)前运行 [gibs108.py](phase108/gibs108.py)。

## 逐轮入口

下表按工作顺序列出入口。在同名目录内，每个等宽项各执行一次，在其前加 `python `。例如第 26 轮第一项为 `python recheck.py test`。有些入口执行目录探查或检查诊断，不一定是后续全部计算的先决条件。多轮共用脚本会按相对路径导入，勿把单一目录移出项目。


### 卫星亮点、航迹及海上对照

|目录|脚本与参数，从左往右|
|---|---|
|[phase18](phase18/)|`archive.py wb- wb-SVDNB wb-GDTCN wb-SVM15 wb-GDNBO plates positive2 positive6 tle` → `scene.py` → `opportunity.py` → `register.py` → `peaks.py` → `orbit.py` → `weather.py download` → `plate.py` → `figure18.py`|
|[phase19](phase19/)|`replay.py` → `constrain.py` → `constrain.py last 1` → `constrain.py all 1` → `ray.py` → `overpass.py` → `competition.py`|
|[phase20](phase20/)|`replay_peer.py fetch`|
|[phase21](phase21/)|`revisit.py` → `passes.py` → `spots.py` → `footprint.py` → `counter.py`|
|[phase22](phase22/)|`expand.py` → `replicate.py`|
|[phase23](phase23/)|`collect.py` → `positions.py` → `anchors.py` → `light.py` → `offsets.py` → `airways.py` → `emirates.py` → `plot.py`|
|[phase24](phase24/)|`density.py` → `boats.py` → `context.py` → `point.py` → `chart.py`|
|[phase25](phase25/)|`retrieve.py` → `reports.py` → `vessels.py`|
|[phase26](phase26/)|`recheck.py test` → `recheck.py fetch` → `recheck.py` → `season.py` → `condition.py`|
|[phase27](phase27/)|`trace.py` → `curves.py` → `asym.py` → `bound.py`|
|[phase28](phase28/)|`rhumb.py` → `onward.py` → `pool.py` → `stability.py`|
|[phase29](phase29/)|`experiment.py` → `results.py` → `wide.py`|
|[phase30](phase30/)|`join.py` → `replay_energy.py` → `by_level.py` → `pair.py`|
|[phase31](phase31/)|`manual.py fetch` → `lrc.py` → `paths.py`|

### 声呐目录、图层与搜索覆盖

|目录|脚本与参数，从左往右|
|---|---|
|[phase32](phase32/)|`archives.py` → `surveys.py` → `surveys.py layers` → `history.py` → `gallery.py` → `crosswalk.py`|
|[phase33](phase33/)|`source.py fetch` → `tiles.py` → `caption.py` → `live.py` → `mask.py`|
|[phase34](phase34/)|`reports.py` → `tracks.py` → `agreement.py`|
|[phase35](phase35/)|`bounds.py` → `motion.py` → `visits.py` → `figure.py`|
|[phase36](phase36/)|`wfs.py` → `component.py` → `slopes.py` → `compare.py`|

### 光学观测、漂移和其他卫星

|目录|脚本与参数，从左往右|
|---|---|
|[phase37](phase37/)|`plates.py` → `windows.py` → `ties.py` → `spacing.py`|
|[phase38](phase38/)|`viewpoint.py --offline` → `audit.py --offline`|
|[phase37](phase37/)|`profiles.py` → `direction.py`|
|[phase39](phase39/)|`zoom.py` → `channels.py` → `moments.py` → `inject.py` → `sea.py header meta hour partitions` → `waves.py`|
|[phase40](phase40/)|`shape.py` → `interval.py` → `robust.py` → `phase.py` → `figure.py`|
|[phase41](phase41/)|`archive.py meta series errors types` → `catalog.py` → `other.py` → `hourly.py` → `encounters.py` → `localhours.py` → `checkhours.py` → `pairs.py` → `stats.py` → `groups.py` → `window.py` → `figure.py`|
|[phase42](phase42/)|`grid.py probe` → `grid.py 20 a12 b13 c16 d23 e23` → `grid.py 23 a12 b13 c16 d23 e23` → `sim.py` → `hindcast.py base` → `hindcast.py exact` → `hindcast.py half` → `hindcast.py refine` → `scoring.py` → `refine.py`|
|[phase43](phase43/)|`catalog.py` → `effort.py 2014 docs` → `index.py 2013 2015` → `subset.py 2013 2015` → `archive_days.py m2014 2020` → `day.py` → `lights.py` → `clockbound.py` → `dnb.py`|
|[phase44](phase44/)|`arc.py discover` → `arc.py layers` → `arc.py docs` → `service.py` → `available.py fetch` → `target.py` → `decode.py` → `controls.py fetch` → `panel.py fetch` → `paired.py fetch` → `validation.py`|
|[phase45](phase45/)|`orb.py fetch` → `capture.py` → `public.py info` → `other.py` → `reception.py` → `later.py` → `figure.py`|
|[phase46](phase46/)|`windows.py fetch` → `crossings.py`|
|[phase47](phase47/)|`ois.py` → `meta.py` → `swath.py check` → `swath.py data` → `pixels47.py`|
|[phase48](phase48/)|`access.py` → `metadata.py fetch` → `eodms.py fetch` → `history.py fetch early south follow` → `radar.py fetch` → `gibs48.py` → `projection48.py`|

### 地形与测线遮挡

|目录|脚本与参数，从左往右|
|---|---|
|[phase49](phase49/)|`abyssal.py fetch` → `figures.py` → `terrain.py` → `survey.py` → `probe.py` → `groups.py`|
|[phase50](phase50/)|`rank.py` → `patchview.py` → `jitter.py` → `check.py` → `later.py`|
|[phase51](phase51/)|`visibility.py` → `quantify.py`|
|[phase52](phase52/)|`optimal.py` → `readtile.py` → `archive.py` → `archive.py history` → `gmrt.py` → `refs.py` → `field52.py` → `scan52.py`|
|[phase53](phase53/)|`joint.py` → `sensitivity.py`|
|[phase54](phase54/)|`control.py` → `paired.py` → `shifts.py`|
|[phase55](phase55/)|`robust.py` → `dense.py`|
|[phase56](phase56/)|`global56.py` → `download56.py` → `match56.py` → `context56.py`|
|[phase57](phase57/)|`curtain.py` → `bands.py`|
|[phase58](phase58/)|`noise.py` → `linefit.py` → `stability.py`|
|[phase59](phase59/)|`pass59.py` → `figure59.py`|
|[phase60](phase60/)|`transfer.py` → `screen.py` → `export60.py`|

### 末报约束和燃油

|目录|脚本与参数，从左往右|
|---|---|
|[phase61](phase61/)|`inversion.py` → `held.py`|
|[phase62](phase62/)|`range62.py` → `areas62.py`|
|[phase63](phase63/)|`angles.py` → `validate.py`|
|[phase64](phase64/)|`belts.py` → `check64.py`|
|[phase65](phase65/)|`combine.py` → `gate.py` → `remaining.py`|
|[phase66](phase66/)|`critical.py` → `charts.py` → `connect.py`|
|[phase67](phase67/)|`omega.py` → `work67.py` → `check67.py`|
|[phase68](phase68/)|`surface.py` → `air.py` → `dynamic.py` → `force68.py` → `test68.py`|
|[phase69](phase69/)|`states.py` → `compare.py` → `join69.py`|
|[phase70](phase70/)|`fuel70.py` → `tune.py` → `witness.py`|
|[phase71](phase71/)|`update.py` → `edge.py` → `split.py`|

### 公开研究、工作图和测线

|目录|脚本与参数，从左往右|
|---|---|
|[phase72](phase72/)|`archive72.py 9 22 38 17 10 87 103` → `source72.py` → `replicate.py`|
|[phase73](phase73/)|`mesh.py` → `tileproof.py`|
|[phase74](phase74/)|`targets.py` → `ranking.py` → `local74.py` → `domain.py` → `figure74.py`|
|[phase75](phase75/)|`extend.py` → `extend.py map` → `full75.py`|
|[phase76](phase76/)|`get76.py` → `cells76.py` → `rays76.py` → `path76.py` → `figure76.py`|
|[phase77](phase77/)|`register77.py` → `palette.py`|
|[phase78](phase78/)|`reverse.py` → `labels78.py`|
|[phase79](phase79/)|`strip79.py`|
|[phase80](phase80/)|`flat80.py` → `components80.py`|
|[phase81](phase81/)|`blue81.py` → `pairs81.py`|
|[phase82](phase82/)|`axis82.py` → `colour82.py` → `validation82.py` → `later82.py` → `export82.py` → `figure82.py` → `later82.py 4512875f38c228ead938cd136d628bc79d229bc7`|
|[phase83](phase83/)|`replay83.py` → `refit83.py` → `glide83.py` → `impulse83.py` → `capped83.py` → `check83.py`|
|[phase84](phase84/)|`scale84.py` → `overlay84.py`|
|[phase85](phase85/)|`get85.py` → `headers85.py` → `notes85.py` → `maps85.py` → `register85.py` → `local85.py` → `trace85.py`|
|[phase86](phase86/)|`register86.py` → `compare86.py` → `robust86.py` → `figure86.py`|

### 亮点、末段及波形复核

|目录|脚本与参数，从左往右|
|---|---|
|[phase87](phase87/)|`extract87.py` → `compare87.py` → `field87.py`|
|[phase88](phase88/)|`compare.py` → `masks.py`|
|[phase89](phase89/)|`replay89.py`|
|[phase90](phase90/)|`inspect90.py` → `prior90.py` → `entry90.py` → `grid90.py` → `verify90.py`|
|[phase91](phase91/)|`link91.py` → `altitude91.py` → `fine91.py` → `finish91.py` → `sight91.py`|
|[phase92](phase92/)|`initial92.py` → `fall92.py` → `check92.py` → `response92.py` → `trace92.py` → `figure92.py`|
|[phase93](phase93/)|`fetch93.py metadata` → `fetch93.py all` → `geometry93.py` → `wave93.py` → `coast93.py`|
|[phase94](phase94/)|`replay94.py` → `paired94.py 48 6` → `paired94.py 48 5.5` → `paired94.py 32 4` → `paired94.py 32 8` → `audit94.py` → `figure94.py`|
|[phase95](phase95/)|`physical95.py` → `audit95.py`|
|[phase96](phase96/)|`catalog96.py` → `fetch96.py` → `check96.py`|
|[phase97](phase97/)|`extra97.py` → `scan97.py` → `figure97.py`|

### 拼接检验、全图分类及离线浏览

|目录|脚本与参数，从左往右|
|---|---|
|[phase98](phase98/)|`swath98.py` → `core98.py`|
|[phase99](phase99/)|`seam99.py`|
|[phase100](phase100/)|`edge100.py` → `export100.py` → `figure100.py`|
|[line](line/)|`build.py` → `lookup.py` → `check.py`|
|[phase101](phase101/)|`ledger101.py` → `join101.py` → `compare101.py`|
|[phase102](phase102/)|`margins102.py` → `check102.py` → `charts102.py` → `archive102.py` → `export102.py` → `figure102.py`|

### 一亿次模拟、覆盖误差与同轨红外

|目录|脚本与参数，从左往右|
|---|---|
|[phase103](phase103/)|`grid103.py` → `draw103.py` → `integrate103.py`|
|[phase104](phase104/)|`ensemble104.py 4` → `match104.py` → `summary104.py` → `families104.py` → `figure104.py`|
|[phase105](phase105/)|`reassign105.py` → `loads105.py` → `verify105.py`|
|[phase106](phase106/)|`coverage106.py` → `locations106.py` → `domain106.py 100 50 25` → `evidence106.py` → `ship106.py` → `figure106.py`|
|[phase107](phase107/)|`site107.py` → `test107.py` → `figure107.py`|
|[phase108](phase108/)|`archive108.py` → `thermal108.py` → `stress108.py` → `gibs108.py` → `tiles108.py` → `figure108.py`|

# 如何复核这项研究

第 18–108 轮的环境、离线检查和数据处理顺序见[第二阶段复算手册](REPRODUCE2.md)。本页保留前十七轮的方法和数据说明。

[总览](RESEARCH.md) · [图集说明](atlas/README.md) · [数值检查源码](verify.py)

## 只读检查，约几秒

从 Git 仓库根目录执行。Python 3.10 以上，标准库即可。保留断言，请勿使用优化开关。没有 Python 也能在浏览器中打开 [atlas/index.html](atlas/index.html)，请保留同级文件和子目录。

```powershell
git branch --show-current
git log -1 --oneline
Set-Location MH370
python verify.py
```

看到 PASS 表示选定表格的数字、数据间关系、图集的 198 个距离及报告相对链接等通过检查。只测表格用 `python verify.py --tables`。检查不访问外部链接，不判断假设是否正确。读压缩表可用 pandas.read_csv 或标准库 gzip.open 配合 csv.DictReader。经纬度常用 lon 为东经、south 为南纬的正数，GeoJSON 按经度在前、南纬为负。时间通常为 UTC，引用原资料时须留意跨日。1 海里为 1,852 米。

## 用仓库已保存的中间量重算

下列脚本可能覆盖同名输出。适合在独立副本中执行。没有必要打包整个工作目录。以仓库根目录为起点，目标目录请使用新的空目录。

```powershell
git clone --local --no-hardlinks --single-branch --branch codex/mh370-research . ../Tryhard-replay
Set-Location ../Tryhard-replay/MH370
python verify.py
Set-Location phase17
python invert.py --control --step 5
python bridge_check.py
python impacts.py
python extend.py skip
python extended_match.py
Set-Location ../atlas
python build.py
python check.py
Set-Location ..
python verify.py
git status --short
```

- [位置逆算](phase17/invert.py)的 control 模式核验 16,200 组正逆闭合。[衔接检查](phase17/bridge_check.py)回放已经选出的解。[正推](phase17/impacts.py)从保存的拟合表开始生成 10,203,570 个例子，分批计算距离。扩展步骤中的 skip 跳过从原始滚动拟合重新选种和优化，沿用保存的粗、细解，再进行[方位与到时比较](phase17/extended_match.py)。
- [图集重建](atlas/build.py)和[离线浏览器测试](atlas/check.py)可单独执行。后者需要 Playwright 和可用的 Chromium。浏览无需这些工具。
- 本阶段在同机单独导出的 Git 文件中执行了上述核心计算。两份 closure.csv、bridge_check.csv、populations.csv、nearest.csv.gz、extended/denominators.csv、extended/arrivals.csv.gz、extended/matches.csv.gz 及 atlas/data.js 分别逐字节相同。换平台后压缩器、换行、浮点库或并列顺序可能改变文件字节，应先按键比较数值。此检查没有独立重建上游气象场或原始声呐。

## 从外部原件再做一遍

仓库保留了程序、来源、计划、提取结果、中间表与局部图像。大型原始文件、缓存、编译产物及浏览器环境不在 Git 中。没有一条命令可重放全部探索。各阶段的试验顺序、失败记录和参数以相应报告及程序为准。程序应在所在目录运行。先核对下载体积和来源，旧归档有时不可访问。

|工作|从哪里开始|需要额外恢复的资料|
|---|---|---|
|卫星、风场和航迹|[信号来源](phase8/SOURCES.md) · [滚动预测](phase8/ROLL.md) · [地磁检验](phase11/REPORT.md)|卫星参数、再分析气象切片及本地数值计算环境。部分加速程序用 MSVC。OpenAP 仅在油耗比较时加载|
|漂移与卫星图像|[温度](phase4/REPORT.md) · [残片](phase5/REPORT.md) · [卫星目标](phase7/REPORT.md) · [海面搜索](phase9/REPORT.md)|浮标、海流风场、搜索区逐日图形与原始资料|
|海底和作业边界|[5 米图](phase6/COVERAGE.md) · [面积](phase10/REPORT.md) · [周报](phase15/REPORT.md)|GA 多幅大型栅格、周报图和各自的地理配准。图集缩略图不能替代全幅栅格|
|水声|[五台记录器](phase16/REPORT.md) · [传播与对照](phase17/ACOUSTIC.md)|两份 IMOS 原始档案约 1.05 GB，部分检验另需海温盐度剖面、海岸线及地形|
|末段联合检查|[运动模型与完整运行次序](phase17/REPORT.md) · [水声次序](phase17/ACOUSTIC.md)|全量估计还依赖前述阶段的缓存。先重建上游，再重算衔接、交集及敏感性|

本机环境记录为 Windows、Python 3.14.2、NumPy 2.4.6、pandas 3.0.3、SciPy 1.18.1、pyproj 3.8.0、rasterio 1.5.2、Shapely 2.2.0、Matplotlib 3.11.2、Pillow 12.1.1、Playwright 1.58.0、gsw 3.6.23、pygeomag 1.1.0。这里只列主要版本，各阶段还使用了其他工具。未验证跨平台全流程。

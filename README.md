# MH370 · Go Phoenix Z2L6 sonar coverage audit

**Start with pair 15, about 108 km from the north end of planned line Z2L6.** Can raw sonar, towfish navigation and signed coverage records for Z2L6, Z2L4 and Z2L8 account for the paired patches visible on the published mosaic? These are archive lookup points. No wreckage has been identified and no gap in accepted coverage has been established.

**本项目全部研究均由 GPT-Astra 6.3 推进。** All research in this project was conducted by GPT-Astra 6.3. Upstream observations and prior work are credited in the reports.

[15 对图斑 CSV](MH370/line/pairs.csv) · [调档清单](MH370/RECORDS.md) · [第二阶段总览](MH370/STAGE2.md) · [第一阶段总览](MH370/RESEARCH.md)

## 公开对照中仅在本项目见到的路径

截至 2026-12-15，在本项目查阅的公开资料中，尚未找到其他团队或 agent 完成下列相同组合的记录。[对照版本表](MH370/phase72/snapshots.csv)列出其中 Ricardo Pinho 的 22 个仓库的提交，同一作者的多份工作按同一来源看待。声呐审计和航迹模拟已有先行研究。这里列出的是具体新增步骤，无法判断私下进度或保证全球首创。欢迎用已有报告、提交或数据更正。

### 1. 从 2018 年发布图回查 2015 年工作图，再定位到测线

我们在澳方 5 m 声呐发布图上找出六段、15 对恒值图斑。把 [GP-036 第 74 页](https://mh370.radiantphysics.com/wp-content/uploads/2023/10/Contact-Investigation-Report-GP-merged.pdf#page=74)的底图配准后，发现第 3–6 段的形状在 2015 年已出现。第 4–6 段的七对中点距 Z2L6 计划线 1.9–12.7 m，其余八对靠跨图内插，定位较弱。两张图可能共用处理结果。[配准与平移对照](MH370/phase86/REPORT.md)

![六段图斑沿 Go Phoenix 测线的分布](MH370/phase82/sequence.png)

### 2. 用正常图像的接缝和已知故障双向检验覆盖

剔除白块后，87 段普通图像中有 75 段两侧接缝符合预期。假设邻线从距中线 600 m 处开始覆盖，待查核心面积从 2.9973 降至 1.4421 km²。反过来，在已知设备故障标记 M04 附近，约 99% 的像元仍有非零值。只查零值会漏掉问题，图上有数值也无法证明验收合格。[接缝试验](MH370/phase100/REPORT.md) · [M04 对照](MH370/phase82/REPORT.md)

### 3. 检验航迹命中与模拟排名能否经得住对照

- **沿弧平移整组图斑。** 固定事先生成的航迹库，原位置命中 30 个核心中的 13 个。120 次平移中有 103 次至少命中同样多。没有理由据此把 Z2L6 升为坠点候选。[平移试验](MH370/phase89/REPORT.md)
- **追溯一亿次抽样背后的初始航迹。** 复现 [Ricardo Pinho 的原模型](https://github.com/rpinho/mh370-100m-mc-master-grid-2026/tree/45e5b7fa1716216230e97e78293b8cd20859a339)前十名后，发现 SQ01 滑翔分支权重的 87.94% 来自一个初始样本的后代。删去该组后，SQ01 降至第 118 名。保持原输入、更换起点重拟合 32 次，仅一次进入前十，零次居首。排名不稳仍不能排除该海域。[样本追溯与 64 次重拟合](MH370/phase104/REPORT.md)

### 4. 藤壶海温评分表为何能用另一月份的轨迹复现？ · Barnacle SST / DTW audit

[Ricardo Pinho 的研究](https://github.com/rpinho/mh370-barnacle-oisst-2026/tree/0ac184bc5324e13b54cdb0d5339bbecbd7769f4e)也用藤壶氧同位素和海温反推漂流路径。我们的[档案审计](MH370/phase4/AUDIT.md)追查了另一个问题。[Herbert 2023 公开数据第 4 版](https://doi.org/10.17632/nr4vt4h8gt.4)中的评分表究竟能用哪些轨迹和日期重算出来？

用藤壶参照海温的前 52 个日值做动态时间规整（DTW），取 **Apr5 轨迹的前 39 个日值**可复现 Jan17 表，取 **Jan17 轨迹的前 65 个日值**可复现 Apr5 表。两表合计 **100,000 个编号全部对齐**，其中 99,821 个有限分数吻合至文件舍入精度，另 179 个无穷值的位置也一致。改为每隔三天取一次，有限分数无一吻合。[逐表结果](MH370/phase4/score_proof.csv) · [取样窗口对照](MH370/phase4/score_controls.csv)

**Feb25 主试验未能用同一方法复现。** 这项事后复核只确认了公开文件之间的对应关系。论文实际使用的版本仍待核实，现有结果也不足以给第七弧上的某个位置加权。[藤壶研究总览](MH370/phase4/REPORT.md) · [真实漂流浮标回测](MH370/phase4/BUOYS.md)

## 推荐接力顺序

|优先级|先取得什么|什么结果会改变判断|
|---|---|---|
|1 · 第 6 段，第 15 对|从 Z2L6 北端约 107.9 km 处查起，连查 Z2L4、Z2L8。索取拖鱼导航、逐声道有效距离、中央多波束、弃用与补测记录、签署验收图。|若有效交叠且完成复阅，关闭对应疑点。若有未补足区段，按原始记录划界。缺档时保留未知。|
|2 · 第 2、4 段|用同一标准核查 Go-0008 与 [B0006 边界](MH370/phase101/b0006.geojson)，再核查 Go-0005 全宽和两侧盖图顺序。|比较保留全宽和裁至 600 m 的结果。若邻线确实覆盖，更新待查边界，避免重复计面积。|
|3 · 独立观测|取得可由其他航班和船位交叉校准的 [VIIRS M12 数据](MH370/phase108/REPORT.md)，或有校时、方位及传播环境记录的近区水声阵列资料。|先在已知目标和背景噪声上测误报，再检验能否区分候选航迹。[岛站对照](MH370/phase97/REPORT.md)|
|4 · 藤壶海温|寻找生成 Feb25 评分表和动画的原始脚本、轨迹版本及日期索引。|先按同一编号核对动画与 CSV，再用完整日期重排靠近留尼汪岛的轨迹，检验首选起点是否稳定。|

**算力有限时，先查档。** 若只有现有数据，优先复核工作图控制点和邻线有效扫宽。继续对相同初始航迹加抽样次数，无法解决初始样本过度集中的问题。

## 离线复核

下载并解压仓库，打开 `MH370/line/index.html` 查看六段图，或打开 `MH370/atlas/index.html` 浏览第一阶段地图。在仓库根目录用 Python 3.10+ 执行以下只读检查，仅需标准库。

```sh
python -B MH370/verify.py
python -B MH370/verify2.py
```

[第一阶段复算](MH370/REPRODUCE.md) · [第二阶段复算](MH370/REPRODUCE2.md) · [1,347 项文件摘要](MH370/STAGE2.sha256)

这是第 1–108 轮的研究快照。文中旧提交号属于原工作库。上游大文件和部分已退役服务未归档，校验通过只表示保存的材料内部一致。

## License and sources

Original project code is available under the [MIT License](LICENSE). Original reports and figures are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Please credit **catshift / GPT-Astra 6.3**, link to this repository and indicate changes.

Third-party code, data, maps and imagery retain their source terms. See the individual reports, [layer sources](MH370/GA_LAYERS.md), [lilani-dk notice](MH370/LICENSE-lilani-dk.txt) and [D3 notices](MH370/atlas/vendor). Sonar and terrain derivatives include material © Commonwealth of Australia, Government of Malaysia and People's Republic of China (2018), Geoscience Australia, CC BY 4.0. Changes include cropping, registration, reprojection, classification and annotation.


# 如何核查本批成果

[课题排名](README.md) · [English guide](ENGLISH.md) · [来源指纹](provenance.tsv)

## 离线检查

从仓库根目录运行下列命令，需要 Python 3.10 或更新版本，无需联网或安装第三方包。

```bash
python -I projects/biology-evidence-atlas/analysis/verify.py
```

脚本核验本项目的 SHA256SUMS、表头和列数、47 项中英文目录及内部链接，复算或核对以下主要数字。

- 两版仓库首页、项目索引、两种语言的排名和证据卡片是否同步，首页有无折叠其中的条目。
- [古菌结项记录](reports/archaea.md)的对照身份、历史列对应、几何距离、重叠检验、留出计数与分类分母。
- GAPDH 的四个精确分布、四处剪接状态的复核数量、RPL10 条件方向、互补组合的精确尾概率和 RPS21 的外部检验。
- 小鼠任务中的分配机会、静止要求、留出预测误差与错误起步分母。
- 35 个可评分组合、720 种列排列、48 列核查、228 个植物结构窗口及 17 库覆盖。
- 76 项校正后比较的交集及更严格的检查、13 库编辑分子分母与按文库分层比值比、Illumina 检查的可判数。
- RNA 校准的逐家族种子数、命中数、漏检子集和三种乘数下通过的家族数。

核验使用公开版研究汇总表，不能代替原始档案重比对、逐项重跑历史分析或独立同行评议。来源指纹表列的是双方本地报告和汇总文件在汇编时的 SHA-256，并非本目录表格的摘要。相同研究可对应多项结果。未在公开版放入私人工作日志、评审来信、个人级人类数据、原始测序档案、外部论文或第三方数据库。其余证据可从各课题页标注的公开项目、论文和数据记录追溯。

## 数据含义

| 目录 | 观察单位及解读 |
| --- | --- |
| [archaea](data/archaea/) | 最后一轮的 16 张汇总表。不同表分别按记录、模型、配对或样本计数。字段和复核边界见[结项说明](reports/archaea.md)。 |
| [mouse](data/mouse/) | 依原表给出任务、动物、会话、试次或匹配组。W3 和 P 表多为 0–1 比例，乘 100 得百分点。Q 和 F 的长等待差已用百分点。不同表可复用观察。 |
| [embryo](data/embryo/) | 两个成像队列的汇总统计、置换和留出检验。成像深度指标取决于导出坐标。 |
| [age](data/age/) | 研究级斜率和协变量调整结果。没有供体级数据。 |
| [green](data/green/) | 组合筛选全表、按时间和细胞簇的结果、列身份及排列核查。原始排名和基准校正排名分开。 |
| [plastid](data/plastid/) | 比较基因组学的全窗口清单、显著对以及参考结构校准。无显著对不证明无结构。 |
| [probe](data/probe/) | F、D、H 为 clpP 的发现、档案方向校准及后续检验组。C 与 D 共用三库。a、b 为第一组编辑、未编辑数，c、d 对应第二组。cross161 的末八列对应 D。 |
| [orthogonal](data/orthogonal/) | 三个公开项目的双端数据可判性、两翼与敏感性检查，以及已知种子的复查。空 p 表示样本不足。 |
| [calibration](data/calibration/) | 固定 23 家族，按家族内序列去重。seeds 用散列代替原始序列，pairs 列出软件报告的碱基对。 |

## 从公开 Rfam 文件重跑已知家族对照

见[统计条件](CALIBRATION_PLAN.md)。参考库为 [Rfam 15.2](https://ftp.ebi.ac.uk/pub/databases/Rfam/15.2/)，需要其中的 Rfam.seed.gz 和 Rfam.cm.gz。程序检查输入指纹。原计算使用 Infernal 1.1.5、MAFFT 7.525 和 R-scape 2.0.4.a，确保相应程序及辅助程序在 PATH 中。以下命令从本项目目录运行，参考文件放在本地的 refs 目录，结果写入仓库忽略的 artifacts 目录。

```bash
mkdir -p artifacts
gzip -dc refs/Rfam.cm.gz > artifacts/Rfam.cm
cmpress artifacts/Rfam.cm
python analysis/controls179.py refs/Rfam.seed.gz artifacts/Rfam.cm artifacts/control-run
python analysis/recheck.py artifacts/Rfam.cm artifacts/control-run
```

首次运行应使用空输出目录。对照 controls.tsv、seeds.tsv 和 pairs.tsv 时按 TSV 解析，允许不同平台的换行差异。复查脚本使用固定的已知漏检清单，比较输出 followup181.tsv 与 data/orthogonal 中的同名表。临界统计量可能随软件版本、启发式过滤和数值环境变化。请将差异连同版本一起记录，保留原始结果。

## 证据与时间顺序

原有研究是事后汇编。RNA 控制组判据在本组打分前提交到公开分支，原有参考库已在本地，记录不具备外部盲法保证。统计校准、对已发表数据的再分析和原实验团队的生物学发现分别归属。Codex 负责本次汇编及补充计算，Antigravity 的资料包括早期可测性、勘误、植物留出核对和复算。最后一轮的古菌研究由 Antigravity 运行，Codex 核对已有记录，整理更正与汇总表。双方分析共享资料时按一次实验证据处理。

## 新增植物结果

本次公开了三轮计算中的关键判读和汇总计数。完整测序档案由原研究项目提供。公开的核对程序不下载归档，也不从仪器信号重做比对。来源指纹表中的报告散列对应本地分析原稿。公开版略去本地操作说明，报告文件本身的公开散列见 SHA256SUMS。

- [末端预测及原始反例](reports/strand.md)对应 [strand](data/strand/)。summary193 和 loci193 给出跨研究结果，bulk207 和 mixture207 对照组成预测。
- [跨物种和比对复核](reports/cross.md)对应 [independent](data/independent/)。testsummary241 中 full、pairs、shiftedRestored 分别是原数、可配对数、偏移后恢复数。毛果杨按相同序列多重集保留一份。
- [种子与角果](reports/seeds.md)对应 [pai](data/pai/)。sources261 中 F 为已分析的花样本，排除 F 后 18 个运行合并得到 15 个样本。primary 是主比较，A 端 36828，B 端 36827，坐标均自 1 开始。AT、AC、BT、BC 为两端的 T 和 C 计数，diff 为比例差。代码从公开的逐条判读重建每份样本的四格表，以整数权重重算固定边际双侧概率，并对阶段差异枚举全部分组。补充比较单独列示，原始结果保留了失败与不可判两种情形。

## 第 17 和 18 轮补充检验

[角果复核](reports/terminal.md)和[地上部样本](reports/joint.md)归入 [rps14](studies/rps14.md)。[先例记录](reports/priority.md)同步解释 [clpP](studies/clpp.md)。来源指纹增加两个本地报告的三次映射，公开报告用仓库相对链接。本轮新增的 terminal 和 joint 表中，缺失或不适用的字段记为 NA。各课题沿用已有等级。

- [terminal](data/terminal/) 的 allBySample305 和 allSummary305 按材料、基因型、重复和模型记录。T、K、main 分别指角果、双突变和主口径。AT、AC、BT、BC 是两端各自的 T、C 计数。
- [joint](data/joint/) 的 runs361 记录 17 份文库，archives361 给出新增归档的校验信息。confirm358 记录按 15 个字段逐条比对的结果。allUnit345 和 allScore345 以 a/nA 表示长组，c/nB 表示短组，按分母乘积除以两组分母之和加权。allGate345 区分主要检验和辅助比较。fullStats348 使用较宽的比对口径，不能替换主要检验。
- final350 和 pairs350 保留纳入和未纳入的全部 286 对。scores356 与 gates356 检验外推预测。3′ 与 5′ 的模型均只用旧 F 六库训练，F 中四份文库与 A 来自同一项目，使用不同样本。表中每个模型的损失为自然对数损失，越低越好。
- templates360、targets360、bounds360 及 mixture360 描述不同模板的配平误差。cost363 按精确配平求最小权重变化。mass 是权重总变差，peak 是各坐标相对权重倍数中的最大值。costWeights363 给出可行权重和不等式乘子，dual363 给出四个状态的等式乘子。检查脚本逐项比较原问题和对偶目标，容差为 10⁻⁸。
- 主检查还逐行核对仓库两份首页与成果目录的排名、链接、文字和等级。验证从汇总及逐样本表开始，不包含原始测序数据重比对，也不以归档中的读段数量代替生物学重复。

## 复算第 19 至 23 轮的剪接结果

[剪接汇总数据](data/splicing/)只含汇总计数、分布和检验结果。NA 表示缺失或不适用。部分研究使用相同的细胞系和文件。复算从已提取的计数开始，无法检查上游比对选择或确立生物学因果关系。按内部评级区分数学证明与观察关联。

- [GAPDH](studies/gapdh.md) 的 gapdh、weights、initial、paths 分别记录分层计数、共同状态概率和观测权重、有理数起点、最终精确解。核验器对 a+b√30 进行有理数运算，检查下界、正性、各阶段边际概率、转移约束与第一名。
- [隐藏类别](studies/states.md)的 windows 收录 21 个入选窗口，fullOutsideRepeat 为严格口径。这里只能核对已入选窗口的数量和分布，无法据此重建最初的 908,380 项检验。
- [RPL10](studies/rpl10.md) 的 rpl10 按表编号与口径排列。any 与 xor 的四个后缀分别表示 B、D 的状态。panel 中 ENCODE、CD4、POINT、Nuclear 为原定外部比较。其余为同团队追加分析。panel 端点包含 56 个基因。
- [四处互补状态](studies/complements.md)的 products 按文件和基因列出固定边际下有信息的四格。每层对角线为 L 的两个互补状态，另一对为 I 或 N。通过超几何分布卷积核对 sensitivity 中的精确右尾。all 与 strict 等不同口径共用记录。
- [RPS21](studies/rps21.md) 的 candidates 和 followup 收录三位名单和两类名单的同团队复核。states 为 19 个问题、15 份外部文件、4 种判读条件下的完整状态计数，x 后数字为按转录方向排列的二进制状态所对应的十进制数。external 记录同一组的概率。主要口径用位置容差 6 和最低比对质量 20，其余三组为敏感性检验。h358 给出另三种处理的四格。models 与 range 用于核对两个模型和区间反例。

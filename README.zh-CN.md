# AI Biology Lab

定量发育生物学、计算生物学与数学生物学研究。各项目列明证据、适用条件和审阅状态。由 [Shawn Zeng（Zijian Zeng）](https://github.com/ArtificialZeng) 维护。

[English](README.md) · [完整项目索引](docs/PROJECT_INDEX.md) · [复现说明](docs/REPRODUCIBILITY.md) · [同行评阅指南](docs/VALIDATION.md)

## Codex 与 Antigravity 研究成果

[全部 36 项，按重要性排序](projects/biology-evidence-atlas/README.md) · [复算说明](projects/biology-evidence-atlas/REPRODUCTION.md) · [机器可读目录](projects/biology-evidence-atlas/catalog.tsv)

下表列出 2026 年 12 月 19–20 日本批研究的前五项。级别仅代表该批成果的内部证据评价。新增[玉米比对偏移](projects/biology-evidence-atlas/studies/maize-end.md)和[拟南芥 rps14 末端与编辑](projects/biology-evidence-atlas/studies/rps14.md)。[已知 RNA 家族漏检校准](projects/biology-evidence-atlas/studies/audit-rfam.md)和 [clpP 末端与编辑](projects/biology-evidence-atlas/studies/clpp.md)另列完整的筛选结果与反证。

| 排名 | 课题名 | 课题与创新概览 | 级别 |
| ---: | --- | --- | --- |
| 1 | [训练任务的刺激分配与选择反转](projects/biology-evidence-atlas/studies/allocation.md) | 在 12 个实验室的历史记录里，按刺激分配机会校正后，小鼠选择斜率从 +0.670 变为 −0.146。 | B+ |
| 2 | [随机静止要求与下一次等待](projects/biology-evidence-atlas/studies/waiting.md) | 同场比较中，本次实际耗时长时，下次长等待率高 3.32 个百分点。本次随机要求更长时，下次长等待率低 1.09 个百分点。 | B+ |
| 3 | [刺激前微动与下一次选择](projects/biology-evidence-atlas/studies/quiet.md) | 两批共 178 只小鼠的滚轮微动方向与下一次选择有关，留出实验室的预测误差仅改善约 0.07%。 | B+ |
| 4 | [奖励后的运动反转与选择重复](projects/biology-evidence-atlas/studies/reward.md) | 小鼠获奖后更常反向转轮，下一次却更常重复原方向。同类任务内的两种行为可以分离。 | B+ |
| 5 | [线虫胚胎的成像深度与体积分配](projects/biology-evidence-atlas/studies/embryo.md) | 两套成像资料显示，姐妹细胞在成像轴上的相对位置可以预测体积读数，混合不同朝向会影响跨代关联。 | B |

## 代表成果

按科学问题的影响范围和证据强度排序。独立实证验证和精确数学证明随对应结论列出。

### 1. 胚胎细胞分裂时序

在两套独立采集的秀丽隐杆线虫成像档案中，分裂标注的选取会改变估计出的时序关联。RIKEN 的 52 个胚胎中，一项匹配对照使平均斜率上移 **0.673**，95% 置信区间为 **0.277–1.070**。采用另一种端点定义时，区间跨过零。手稿还展示了同一份粗采样记录何时容许方向相反的斜率。这是供领域同行评阅的观察性研究稿。

[项目说明](projects/embryo-division-timing/README.md) · [v7 主文](projects/embryo-division-timing/v7/manuscript_main.pdf) · [补充材料](projects/embryo-division-timing/v7/supplementary_info.pdf) · [主图](projects/embryo-division-timing/v7/figures/Fig1_optical_boundary_control.pdf)

### 2. BioXArena-Pro 单细胞评测

包含预注册留出检验、校准分析和原生基线比较。比较结果随指标及评测设置变化，预印本与审计台账同时记录正向结果和反向证据。

[预印本 v2.2](projects/bioxarena-pro-scaffold/docs/preprint/BioXArena_xatlas_preprint_v2.2.pdf) · [审计台账](projects/bioxarena-pro-scaffold/reports/AUDIT_LEDGER.csv)

### 3. 混合机制磷酸化

在指定的已发表模型速率下，精确代数证明给出平衡点失稳的充分界，覆盖该界以上的全部有限激酶总量。另有区间认证和持续性论证，给出充分大激酶总量下的吸引周期分支，以及严格为正的一阶周期修正。原猜想的完整结论和成果优先权仍待确认。

[项目与精确证明](projects/mixed-phosphorylation/README.md) · [周期分支与周期修正](projects/mixed-phosphorylation/validated-cycle/README.md)

## 其他数学结果

| 成果 | 结论范围 |
| --- | --- |
| [泄漏树的传感器布置](projects/tree-sensor-linkages/README.md) | 给出任意已知非空泄漏集合下的精确秩与泛型局部可辨识性判据。 |
| [正则图上的固定概率界](projects/two-graph-moran-matching/README.md) | 对连通非完全正则图证明两种类型方向的精确界。 |
| [周期输入下的适应](projects/periodic-adaptation/README.md) | 给出特定可逆反应模型中的吸引周期响应和带符号的平均差恒等式。 |
| [更多证明与反例](docs/PROJECT_INDEX.md) | 各研究包收录问题、精确检查和未决情形。 |

## 软件与数据审计

[论文代码审计](projects/paper-code-auditor/README.md) · [ORD 数据审计](projects/ord-data-auditor/README.md) · [蛋白质指标审计](projects/protein-metric-auditor/README.md) · [MEMOTE 方向审计](projects/memote-direction-auditor/README.md) · [完整索引](docs/PROJECT_INDEX.md)

各项目记录复现的具体问题、验证方法及上游审核状态。

## 仓库导航

| 目录 | 内容 |
| --- | --- |
| [projects](projects/) | 研究手稿、数学证明、评测与审计 |
| [docs](docs/) | 完整索引、复现、评阅说明与研究历史 |
| [scripts](scripts/) | 磷酸化项目的复现入口 |
| [.github/workflows](.github/workflows/) | 托管验证流程 |

各项目说明区分观察性成果、数学证书和评测结果。[AI 使用与溯源](docs/AI_USE.md) · [引用信息](CITATION.cff) · [许可证](LICENSE)

# AI Biology Lab

定量发育生物学、计算生物学与数学生物学研究。各项目列明证据、适用条件和审阅状态。由 [Shawn Zeng（Zijian Zeng）](https://github.com/ArtificialZeng) 维护。

[English](README.md) · [完整项目索引](docs/PROJECT_INDEX.md) · [复现说明](docs/REPRODUCIBILITY.md) · [同行评阅指南](docs/VALIDATION.md)

[证据更正](projects/assembly-count-note/README.zh-CN.md) · 某历史候选在 38 个组装中的 4 个各有两条命中，功能仍未确定。

## Codex 与 Antigravity 的 47 项研究成果

[完整证据目录](projects/biology-evidence-atlas/README.md) · [古菌研究结项记录](projects/biology-evidence-atlas/reports/archaea.md) · [复算指南](projects/biology-evidence-atlas/REPRODUCTION.md) · [下载 TSV](projects/biology-evidence-atlas/catalog.tsv)

**本轮研究于 2026 年 12 月 21 日结项。** 下表按创新贡献排序，优先看结果是否改变科学判断，再看适用范围和独立证据。等级记录证据强度，最高内部评级为 **B+**。核查、撤回和封存项目均保留在表内。

**为什么前三项排在最前面？** [GAPDH 反例](projects/biology-evidence-atlas/studies/gapdh.md)精确说明同一组观测为何容许两种剪接顺序各自排第一。[小鼠选择研究](projects/biology-evidence-atlas/studies/allocation.md)发现校正刺激分配机会后，斜率由正转负。[随机静止要求研究](projects/biology-evidence-atlas/studies/waiting.md)区分了任务要求和动物实际等待时间，两者对应的后续行为方向相反。

**本次新增六项古菌研究与复核。** 34 项标作复现的记录中，[29 项在留出组单独计数也达标](projects/biology-evidence-atlas/studies/heldout-audit.md)。最终保留的 [5 个候选模型](projects/biology-evidence-atlas/studies/archaea.md)合为一项探索性课题，尚无独立功能验证。

| 排名 | 课题名 | 课题与创新概览 | 级别 |
| ---: | --- | --- | --- |
| 1 | [GAPDH 的最常见剪接顺序能否唯一确定](projects/biology-evidence-atlas/studies/gapdh.md) | 同一组计数和观测权重能支持两种不同的首位顺序。四套精确解均覆盖全部 24 种顺序，细胞内的真实顺序仍未知。 | B+ |
| 2 | [训练任务的刺激分配与选择反转](projects/biology-evidence-atlas/studies/allocation.md) | 在 12 个实验室的历史记录里，按刺激分配机会校正后，小鼠选择斜率从 +0.670 变为 −0.146。 | B+ |
| 3 | [随机静止要求与下一次等待](projects/biology-evidence-atlas/studies/waiting.md) | 同场比较中，本次实际耗时长时，下次长等待率高 3.32 个百分点。本次随机要求更长时，下次长等待率低 1.09 个百分点。 | B+ |
| 4 | [玉米 rps14 末端比对偏移](projects/biology-evidence-atlas/studies/maize-end.md) | 玉米两库长端群中可配对的 662 条记录在保留接头时都偏移一位，去接头后全部恢复。三个对照组合中为 0/7,388。 | B |
| 5 | [线虫胚胎的成像深度与体积分配](projects/biology-evidence-atlas/studies/embryo.md) | 两套成像资料显示，姐妹细胞在成像轴上的相对位置可以预测体积读数，混合不同朝向会影响跨代关联。 | B |
| 6 | [奖励后的运动反转与选择重复](projects/biology-evidence-atlas/studies/reward.md) | 小鼠获奖后更常反向转轮，下一次却更常重复原方向。同类任务内的两种行为可以分离。 | B+ |
| 7 | [刺激前微动与下一次选择](projects/biology-evidence-atlas/studies/quiet.md) | 两批共 178 只小鼠的滚轮微动方向与下一次选择有关，留出实验室的预测误差仅改善约 0.07%。 | B+ |
| 8 | [已知 RNA 家族的漏检校准](projects/biology-evidence-atlas/studies/audit-rfam.md) | 23 组已知家族的 687 条去重抽样种子有 28 条未达到自身模型阈值。只有 3 组通过两对共变主判据。 | 方法核查 |
| 9 | [强刺激下的错误起步与纠正](projects/biology-evidence-atlas/studies/denominator.md) | 186 只小鼠、417,764 条可比试次中，强刺激下先转错的概率更低。只看先转错者会高估总体纠正收益。 | B |
| 10 | [毛果杨归档重复与长读段独立性](projects/biology-evidence-atlas/studies/archive-identity.md) | 毛果杨 16 个运行形成 8 对完全相同的序列多重集。另一项研究的两个 PacBio 归档均显示相邻行高度反向相似。 | 数据核查 |
| 11 | [拟南芥 rps14 相邻末端与编辑状态](projects/biology-evidence-atlas/studies/rps14.md) | 15 个野生型样本中，短端群在两个已知位置的编辑样比例合计高 4.24 和 8.56 个百分点。非平局样本分别有 11/13、13/14 同向。 | B |
| 12 | [阳性对照里的 RNA 身份错配](projects/biology-evidence-atlas/studies/control-identity.md) | 原先标作 RNase P 和 SRP 的 38 行受检片段均未覆盖目标。10 对显著信号实际落在 5S rRNA 或 tRNA 内。 | 方法核查 |
| 13 | [玉米汇总表与拟南芥样本对应](projects/biology-evidence-atlas/studies/audit-matrix.md) | 按行键重建玉米数据后，对比值由 2.932 改为 1.570。另有 GSE147962 的 48 列对应冲突及 PRJNA817005 的六列排列分歧。 | 数据核查 |
| 14 | [clpP 两个 3′ 末端与编辑状态](projects/biology-evidence-atlas/studies/clpp.md) | 预先指定的外部四库均同向，69,942 位点的编辑读数为 751/791 对 734/1,181，合并差 32.8 个百分点。 | C+ |
| 15 | [陆生植物 psaC 末端与共变](projects/biology-evidence-atlas/studies/plastid.md) | 11,691 条被子植物参考记录进入筛查。六库 1,579 条长读段同时覆盖既定两端，777 条满足更严接头条件。 | B |
| 16 | [RPS21 的剪接状态反转与两种路径解释](projects/biology-evidence-atlas/studies/rps21.md) | 285 项外部检验仅 H358 的 RPS21 通过校正。相邻两处的单剪计数从 0 对 18 反转为 33 对 5。合并相同端点后未达标。 | C+ |
| 17 | [四内含子状态能否由两类隐藏因素解释](projects/biology-evidence-atlas/studies/states.md) | 21 个窗口在多个样本中出现两类模型难以解释的模式。严格筛选后保留 3 个基因的 5 个窗口。 | C+ |
| 18 | [四个内含子的互补状态与位点倾向](projects/biology-evidence-atlas/studies/complements.md) | K562 两项互补状态比较的校正 p 为 0.0058 和 0.0045。每项只有 9 个基因提供信息。 | C+ |
| 19 | [22 个叶绿体编辑位置的跨研究预测](projects/biology-evidence-atlas/studies/edit-prediction.md) | 22 个已知位置中 16 个提供判别信息，14 个 AUC 高于 0.5。位点等权均值为 0.660，更严格匹配后为 0.494。 | C+ |
| 20 | [恒光下 LHCA2 与 LHCA4 排序](projects/biology-evidence-atlas/studies/antenna.md) | 叶肉细胞核中，两种天线基因的相对读数在早晚换位。另一实验室 8 库的合计比值晚晨比为 3.211。 | B |
| 21 | [RNase P 家族信号与成员定位](projects/biology-evidence-atlas/studies/rnase-register.md) | 同一组 24 对共变在两个成员上分别有 24 对和 16 对与参考一致。8 处分歧在两个公开结构中均更接近参考映射。 | 内部标定 |
| 22 | [RPL10 条件反转与 56 基因检验](projects/biology-evidence-atlas/studies/rpl10.md) | RPL10 两处剪接状态在 16 份表里均由总体正关联变为条件负关联。8 项外部检验均未达标。 | C+ |
| 23 | [单个细胞标签下的短间隔交换聚集](projects/biology-evidence-atlas/studies/crossover.md) | 同一项研究预留的 10 位供体中，2.62% 的受评交换记录所在组涵盖 71.16% 的紧密三联中心。 | 单研究 |
| 24 | [训练阶段与刺激历史](projects/biology-evidence-atlas/studies/training.md) | 230 只小鼠的纵向记录显示，训练后期清晰目标与随后 1 至 3 次选择的关联更强。 | B |
| 25 | [视听冲突中的动作重复](projects/biology-evidence-atlas/studies/modality.md) | 视听线索左右交换后，获奖小鼠更常选择刚才作答的方向。 | B |
| 26 | [tRNA 归属与入选名单的敏感性](projects/biology-evidence-atlas/studies/overlap-audit.md) | 6 份档案的 8 行受检记录中，29 个行与主结构配对的组合都落在已知 tRNA 内。首批名单变动一席就明显改变组间比较。 | 数据核查 |
| 27 | [核仁 RNA 注释区间和多拷贝归属](projects/biology-evidence-atlas/studies/audit-sno.md) | 13 项提名没有一项通过共同条件。六库核查区分注释扩展规则、MIR4221 邻近信号和 SnoR80 多处归属。 | 数据核查 |
| 28 | [合并分析与留出组独立计数](projects/biology-evidence-atlas/studies/heldout-audit.md) | 34 项被标作复现，29 项在留出组单独计数也达标。另 5 项中，3 项缺值、1 项为零、1 项仅有一对。 | 方法核查 |
| 29 | [古菌结构化 RNA 候选的证据范围](projects/biology-evidence-atlas/studies/archaea.md) | 50 个冻结模型经复核留下 5 个候选模型，部分模型共享记录。未证实这批候选的直接表达、独立功能或首创性。 | 探索，未确认 |
| 30 | [年龄与内含子长度的条件关联](projects/biology-evidence-atlas/studies/aging.md) | 在肌肉样本加入核糖体占比后，条件斜率从 +0.01488 降至 +0.01023，名义 p 从 0.0302 变为 0.1574。 | B− |
| 31 | [强光下 LHCB4 三成员的相对变化](projects/biology-evidence-atlas/studies/light.md) | 幼苗强光响应在多项研究中可复算，LHCB4.3 相对于 LHCB4.2 的蛋白丰度也有同向观察。 | C+ |
| 32 | [恢复阶段与持续强光的交互](projects/biology-evidence-atlas/studies/recovery.md) | 强光后恢复和持续强光的 LHCB4.3/4.2 比值，在对照及抑制条件下分别为 1.444 和 0.828，相除约 1.744。 | C+ |
| 33 | [水稻 rps14 编辑与跨物种外推](projects/biology-evidence-atlas/studies/rice-edit.md) | 水稻 C80 严格读法为 251/275 对 85/97，差 3.64 个百分点，分层 p = 0.310。第三库的两种辅助判读出现同向差异。 | C+ |
| 34 | [ABCI11 的远端剪接与 83 nt 外显子](projects/biology-evidence-atlas/studies/abci11.md) | 三类远端连接在两项后续研究中有 6、2、2 条新记录。83 nt 形式还有跨物种支持。 | B，注释 |
| 35 | [U36a 与 U38 间的长 RNA](projects/biology-evidence-atlas/studies/u36.md) | 七个档案共 11 条读段满足原比对要求，严格接头两侧连续匹配的有 6 条。 | B，注释 |
| 36 | [ndhD 起始位点与上游边界](projects/biology-evidence-atlas/studies/ndhd.md) | 原先预测内部窗口编辑较多。六库反向，119/342 对 253/457，后续三库为 27/67 对 69/95。 | 探索 |
| 37 | [PsbQ 丰度与光照时段](projects/biology-evidence-atlas/studies/psbq.md) | 比较了 PsbQ1 与 PsbQ2 在幼叶和光照变化下的相对读数，并复核了恒温与升温条件。 | C+ |
| 38 | [水稻叶片的共同迁移与拷贝归属](projects/biology-evidence-atlas/studies/rice.md) | 在两个候选组合中，修订分析找回组合 11，组合 19 在一项水稻研究中有共同变化。 | C+ |
| 39 | [PPD5 与 PsbP1 的类囊体分布](projects/biology-evidence-atlas/studies/lumen.md) | 组合 16 的分布差可以重算。纳入同家族成员后，类似差别也见于其他蛋白。 | C+ |
| 40 | [已知 sR-h45 的再观察与端点更正](projects/biology-evidence-atlas/studies/sr-h45.md) | 三项公开研究中再次观察到已发表的 sR-h45。原先用作边界精度参照的区间来自删除实验，不能校准天然转录本末端。 | 已知再观察 |
| 41 | [其他天然 RNA 接头与 SnoR92](projects/biology-evidence-atlas/studies/native.md) | 长短两种剪接形式已有先例。SnoR92 在 6,800 万对中有 13 对符合筛查，新增叶片 2,800 万对没有补充支持。 | 探索 |
| 42 | [盐背景下的光热交互](projects/biology-evidence-atlas/studies/saltheat.md) | 原比值 10.22 在追加资料中降至 1.35，另一个团队还出现反向。100 个基因的对照将分歧定位到特定条件。 | 撤回解释 |
| 43 | [分裂间隔的跨代记忆](projects/biology-evidence-atlas/studies/division.md) | 核对四批单细胞谱系资料的树深、删失及可用的时间错位比较。 | 未区分 |
| 44 | [拟南芥交换模式的可辨性](projects/biology-evidence-atlas/studies/exchange.md) | 分析干涉模型、位置分辨率及植株聚类。更正替入比例为 6/250，即 2.4%。 | 未区分 |
| 45 | [翻译停顿与周转资料的可比性](projects/biology-evidence-atlas/studies/translation.md) | 核对公开样本的物种、测量类型及实验室复用，纠正跨数据集配对。 | 停止 |
| 46 | [tRNA 修饰与片段分布](projects/biology-evidence-atlas/studies/trna.md) | 全长 tRNA 与切割片段来自不同记录，原有说法超出测量能力。 | 停止 |
| 47 | [HARP-GExY 邻近关联](projects/biology-evidence-atlas/studies/harp.md) | 初报混用 630,814 和 615,253 两个分母。严格口径为 6/8 下游，候选未进入统一排名。 | 封存，未过 M2 |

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

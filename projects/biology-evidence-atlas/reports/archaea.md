# 古菌 RNA 研究结项记录 · Archaeal RNA closeout

[全表](../README.md) · [English index](../ENGLISH.md) · [核查说明](../REPRODUCTION.md) · [来源指纹](../provenance.tsv)

**2026 年 12 月 21 日停项。** 本页汇总项目已有观察和更正。原报告自评 B−，外审保留探索性结论。五个模型未获独立功能验证，没有主张已发现新酶或五个新家族。

**Closed December 21, 2026.** Six entries describe one investigation. The original B− assessment applied to a computational report. The archive treats the five remaining models as exploratory. Some shared records. Direct expression, independent function and discovery priority remain unresolved.

## 从阳性对照到结项

最初两份对照都有显著共变。逐行回查时，38 条实际送检片段中没有一条保留目标区间。直接取回已知目标后，测量又能观察到显著共变。两次结果合起来说明，原来的通过判定漏掉了一个问题，系统到底测了哪一种 RNA？

|问题|可复核的结果|结论范围|
|---|---|---|
|[阳性对照测到了什么](../studies/control-identity.md)|原样本中的 6 对和 4 对信号分别落在 5S rRNA 和 tRNA 内。定向取回的 953 条记录与输入逐条相符。|撤回原先导流程通过的认定。|
|[家族信号能否定位单个成员](../studies/rnase-register.md)|两个成员分别有 24/24 和 16/24 对符合参考。早于结构发表的两个版本已含全部争议参考列对。|内部标定，保留家族层面的支持。|
|[入选名单是否改变归属估计](../studies/overlap-audit.md)|在同一批档案中更换一个入选名额，组间比较的名义 p 值从 0.0154 变成 0.1386。|撤回稳定八倍富集的说法。|
|[复现标签覆盖哪些观察](../studies/heldout-audit.md)|34 个标签中，29 项也达到留出组单独计数条件，其中 6 项为原定方法对照。|23 项是两种计数同时达标的探索模型。|
|[最终还剩多少候选](../studies/archaea.md)|原先冻结 50 项，复查后 20 项进入终审，其中 5 项保留候选身份。|模型数不能换算成发现数。|
|[有表达信号能否证明首创](../studies/sr-h45.md)|一个表达清晰的对象早有文献记录。论文所述删除范围曾被误作天然端点参照。|保留再观察，撤下精度解释。|

## 三个分母

The 50 frozen models were a subset of 187 initial records. Among the 50, the combined analysis assigned 34 replication labels. Of those 34, a separate count reached the stated threshold for 29, including six original controls. The remaining five labeled records had three missing counts, one zero and one count of one. The five models in the final candidate category come from a different classification. **The two counts of five must not be equated.**

1. **输入范围**　发现清单 3,982 个物种，其中包含 300 个先导物种。留出清单 933 个物种，未取得 17 个，处理 916 个。合计 4,898 个，不能再把先导 300 个加上。物种标签无交集，留出组涉及的 239 个科已在发现组出现。
2. **统计范围**　原始 1,604 个未归类簇中有 1,445 项进入测量，两个分支的输出完整性不同。187 项中有 156 项在第一分支达标、69 项在第二分支达标，只有 29 项在两分支共享至少两对相同坐标。这里的 29 与上文留出组的 29 也属于不同计数。
3. **证据范围**　冻结前的 50 项含 10 项指定对照。最终分类按归属重新分组。留出组有匹配、合并后显著、同一结构位置得到支持、直接表达和独立功能验证各需不同证据。不能从此前任一计数跳到最后一项。

## 版本与结论如何变化

以下为本地记录时间，均为 UTC+8。版本号指研究工作区，与本公开仓库的提交历史分开。指纹支持核对文件版本，不能证明历史上从未接触数据。

|时间或版本|记录及影响|
|---|---|
|先导登记与补正|初次分类表仅 1,978,368 字节，补正后为 19,721,671 字节。文件与早期清单相符仍可能不完整。|
|先导报告 3b534e4|保留 4/4 核心与 15/18 基准家族检出数。第 28 号复查撤回第 25 号对另两项共变对照的认可。|
|候选复核|原 1,604 个未归类登记号与目录均逐项对应。两个单列的阳性对照不在这 1,604 个登记号中。不能把对照选择偏差直接外推到所有模型。|
|18:28，0e36e99|50 项模型冻结。清单、顺序和文件指纹一致。先导对照身份问题未解决。|
|18:54 至 18:57|已取得 916 项，随后出现留出计算记录。19:00 的外审暂缓意见晚于计算启动，没有程序强制执行。|
|19:13|留出分析已启动后执行方式改变，尚无全体等效证明。该时间顺序不能证明有人查看结果后调参。|
|20:50，22363d8|留出结果提交。正式快照缺少能够区分全部故障和有效零的逐项状态。|
|22:18，8adf9c6|最终报告提交。关联、注释再观察与未验证模型分开归档。|
|22:28|研究停止。公开汇编仅整理既有记录，未恢复研究。|

## What can be checked offline

The original control labels failed a coordinate audit. Direct checks of known intervals tested the measurement step only. The held-out analysis was already running when its implementation changed. The archive does not assume equivalence or deliberate tuning. A separate literature check found that the coordinates used for an endpoint comparison refer to a [published deletion](https://pmc.ncbi.nlm.nih.gov/articles/PMC7075261/). That comparison estimates no native endpoint error.

The public tables support arithmetic and provenance checks. They contain no raw reads, candidate sequences, executable discovery workflow or experimental protocol. The [source manifest](../provenance.tsv) identifies the historical material by digest. The [file manifest](../SHA256SUMS) covers the public files.

## 16 张表如何阅读

- [原对照](../data/archaea/controls.tsv)中的 source_label 表示原区段有目标注释，target_overlap 表示送检片段与目标相交。other_label 可包含多个参考家族。[区间复核](../data/archaea/reference-checks.tsv)中的 public_match 只计可比且吻合的条目，0 不代表发生冲突。[测量汇总](../data/archaea/readout.tsv)的 A、B、全体和代表记录有交集，不能相加。
- [参考版本](../data/archaea/releases.tsv)、[版本摘要](../data/archaea/history.tsv)、[逐对记录](../data/archaea/historical-pairs.tsv)中的 35_reference 表示原结构核查使用的参考。[成员映射](../data/archaea/contacts.tsv)按结构、链、配对列列出两种映射的碱基距离。[5S 对照](../data/archaea/five-s.tsv)为另一分子的 C1′ 距离。NA 表示无法测量或无值。
- [注释重叠](../data/archaea/attribution.tsv)只含重叠的 8 行，primary_inside 计主结构。[分组敏感性](../data/archaea/overlap.tsv)按簇比较，保留四种口径。
- [清单](../data/archaea/cohorts.tsv)按登记减去缺失项。[交叉表](../data/archaea/holdout.tsv)保留正式快照的标签，study 和 control 来自冻结时的分工。[合成记录](../data/archaea/simulated-labels.tsv)只用于重放判定问题，不能计入实测结果。[终审分类](../data/archaea/accounting.tsv)来自报告各阶段的分类计数。
- [已知 RNA 的区间](../data/archaea/known-rna.tsv)和[两个文库](../data/archaea/paired-libraries.tsv)来自同一项再观察。区间端点相减和归一化读数之比可复算。

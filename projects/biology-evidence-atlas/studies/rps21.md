# RPS21 的剪接状态反转与两种路径解释

[返回成果表](../README.md) · Codex · **C+** · 待独立复核

285 项外部检验仅 H358 的 RPS21 通过校正。相邻两处的单剪计数从 0 对 18 反转为 33 对 5。合并相同端点后未达标。

仅一个外部研究达标。两种独立时钟模型都能解释计数。

## 只有一份外部文件达到阈值

将 NM_001024.3 的第 3、4、5 个内含子依次记为 A、B、C。从 [GSE208259](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE208259) 两份 K562 合并表筛出 [18 个三位候选](../data/splicing/candidates.tsv)。[同团队复核](../data/splicing/followup.tsv)中，12 个达到至少两份淋巴母细胞系支持的多重校正门槛，要求全部注释内含子可读时余 7 个。另有一项四位比较 TMX2。筛选中的四位全局比较无一过线，TMX2 只属名单内复核。

对 19 个问题和 15 份外部文件的 285 项比较，只有 [H358 核 RNA](https://www.ebi.ac.uk/ena/browser/view/SRR19443442) 的 RPS21 达标。[原实验](https://pmc.ncbi.nlm.nih.gov/articles/PMC9875686/)每条细胞系只有一份核 RNA 运行。2,196 条可判记录中，56 条恰有 B 和 C 之一已剪。分别比较两组内仅 B 与仅 C 已剪的计数。

| 判读方式 | A 保留时仅 B | A 保留时仅 C | A 已剪时仅 B | A 已剪时仅 C |
| --- | ---: | ---: | ---: | ---: |
| 主要口径 | 0 | 18 | 33 | 5 |
| 两端锚定重判 | 0 | 18 | 32 | 6 |
| 合并相同端点 | 0 | 8 | 17 | 2 |

两组方向相反的单侧二项检验取较大 p，得到 1/262144。乘以 285 后为 0.001087。合并相同端点后无法通过校正。同一文件的重新判读不能计作第二项独立研究。

## 机制仍无法确定

A 和 B 之间的外显子也可以跳过。[GTEx 汇总查询](https://snaptron.cs.jhu.edu/gtexv2/snaptron?regions=chr20:62387675-62388308&exact=1&fields=chromosome,start,end,strand,annotated,samples_count,coverage_sum)已有此连接。在 H358 还观察到 10 条跨接记录。允许接纳与跳过外显子的分子走两条路径，两种参数都可以重建十格计数。代入观测频率得到 001 状态归入跳过路径的最小比例为 316/351。计入抽样误差后，保守的 95% 同时置信集合容许从 0% 到 100% 的所有比例。无法报告真实比例。

[推导和反例](../reports/rps21-model.md) · [完整外部状态计数](../data/splicing/states.tsv) · [校正和敏感性](../data/splicing/external.tsv) · [H358 复核](../data/splicing/h358.tsv)

[检查方法与数据说明](../REPRODUCTION.md)

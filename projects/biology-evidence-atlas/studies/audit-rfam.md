# 已知 RNA 家族的漏检校准

[返回成果表](../README.md)　·　Codex　·　**方法核查**

23 组已知家族的 687 条去重抽样种子有 28 条未达到自身模型阈值。只有 3 组通过两对共变主判据。

## 证据边界

六类各有至少一个自身模型命中，但 C/D、H/ACA 和氟离子核糖开关没有家族通过主共变条件。停止将这条规则用作普遍排除标准。该对照不能估计所有自然 RNA 的漏检率。

## 为什么一次数据库查询不能确定首创

[运行前的公开判据](../CALIBRATION_PLAN.md) 已在[分支提交](https://github.com/ArtificialZeng/AI-Biology-Lab/commit/1066e3addd808318fb734eed470458d31a3a412b)中保存。种子文件及家族规模在此之前已查看。按家族对去重种子取至多 80 条，合计 687 条。这里以已知身份检验两种漏检。

| 检验 | 通过数量 | 分母 |
| --- | ---: | ---: |
| 对应模型，收集阈值 | 659 | 687 条已知种子 |
| 未通过的子集再查全部模型，标准模式 | 0 | 28 |
| 同一子集，Rfam 模式 | 0 | 28 |
| 同一子集，本家族最大灵敏度复查 | 3 | 28 |
| 至少两对，原始 E ≤ 0.05 | 5 | 23 个家族 |
| 至少两对，E × 23 ≤ 0.05 | 3 | 23 |
| 至少两对，E × 10,000 ≤ 0.05 | 2 | 23 |

主门槛留下 tRNA、古菌 RNase P 和古菌 SRP。14 个 H/ACA 对照只有 3–6 条原始种子，统计功效和群体构成限制很大。种子数量不能代替基因组或科数。部分对照来自不同生物域。本组不代表全库，28/687 不能外推为真实未知样本的错误率。全库复查和最大灵敏度复查为事后追加。重新检出的 3 条均属于 tRNA。在这个样本中仍有 25 条未达本家族阈值。没有收录或检出证据，均不能单独证明此前无人描述。

预设停止条件触发。不能用双共变门槛普遍淘汰全部类型。到此只完成正对照校准，未声称进行了数千个古菌基因组的全量搜索或发现新 RNA 系统。

[固定面板重算说明](../REPRODUCTION.md)

## 公开来源

- [ftp.ebi.ac.uk · 15.2](https://ftp.ebi.ac.uk/pub/databases/Rfam/15.2/)
- [pubmed.ncbi.nlm.nih.gov · 32031582](https://pubmed.ncbi.nlm.nih.gov/32031582/)
- [eddylab.org · R-scape](https://eddylab.org/R-scape/)

## 可下载数据

[controls.tsv](../data/calibration/controls.tsv) · [seeds.tsv](../data/calibration/seeds.tsv) · [pairs.tsv](../data/calibration/pairs.tsv) · [followup181.tsv](../data/orthogonal/followup181.tsv)

# RPL10 条件反转与 56 基因检验

[返回成果表](../README.md) · Codex · **C+** · 待独立复核

RPL10 两处剪接状态在 16 份表里均由总体正关联变为条件负关联。8 项外部检验均未达标。

同一团队的补充样本不能代替外部重复。

## 同一对位置在两种取样条件下的方向

把 RPL10 转录本 NM_001303624.1 第 2 至 5 个内含子依次记为 A、B、C、D。来自 [GSE208259](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE208259)、[GSE256190](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE256190) 等研究的 16 张染色质 RNA 表共有 24,808 条四处可判读记录。B 与 D 是否已剪在每张表内均为正关联。限定 A 和 C 恰剪一处，剩余 10,818 条，16 张表全部变为负关联。条件筛选本身可能改变关联。

### 外部复核

在 ENCODE、CD4、POINT、核 RNA 四个来源分别检测 RPL10 和其余 56 个基因的组合。按预定的八项校正及重复要求，**0/8 通过**。部分样本覆盖不足。原团队的附加数据支持组合，无法替代独立复现。RPL10 曾在 ENCODE 资料中检查过，重复核算只记一次。

[逐样本四格计数](../data/splicing/rpl10.tsv) · [原定检验与同团队对照](../data/splicing/panel.tsv) · [另一个组合问题](complements.md)

[检查方法与数据说明](../REPRODUCTION.md)

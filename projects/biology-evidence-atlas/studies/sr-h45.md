# 已知 sR-h45 的再观察与端点更正

[返回成果表](../README.md) · [古菌研究结项记录](../reports/archaea.md) · Antigravity 与 Codex · **已知再观察**

三项公开研究中再次观察到已发表的 sR-h45。原先用作边界精度参照的区间来自删除实验，不能校准天然转录本末端。

## 证据边界

文献已报道该 RNA。两个配对文库来自同一项目，覆盖范围不能确定天然转录本的精确两端。

## 为什么两端相差十几个碱基不能称为定位误差

[原研究的结果部分](https://pmc.ncbi.nlm.nih.gov/articles/PMC7075261/)将 HVO_2651s 与 sR-h45 对应，并说明实验株缺失的区间。项目报告将覆盖区间与该区间相减，称作边界精度。数值差可以复算，但删除范围没有提供独立测定的天然起止位置，故撤下精度解释。

|坐标的来源|左端|右端|
|---|---:|---:|
|本批公开记录的覆盖范围|2,499,844|2,500,050|
|文献所述删除范围|2,499,857|2,500,038|
|差值，仅作算术比较|−13|+12|

[区间记录](../data/archaea/known-rna.tsv)与[文库汇总](../data/archaea/paired-libraries.tsv)分别保存坐标和读数。[PRJNA324298](https://www.ebi.ac.uk/ena/browser/view/PRJNA324298) 的两个文库中，5′ 众数位置一致，归一化读数分别为 417.0 和 867.1 RPM。这个约 2.08 倍的比值只描述两个文库的读数。

原报告还列出 [PRJNA1004320](https://www.ebi.ac.uk/ena/browser/view/PRJNA1004320) 与 [PRJNA858256](https://www.ebi.ac.uk/ena/browser/view/PRJNA858256)。三项项目中的再观察仅作已知 RNA 对照。此处只对原汇总进行归档与文献核对，未重新分析原始读段。

[离线核查说明](../REPRODUCTION.md) · [来源指纹](../provenance.tsv)

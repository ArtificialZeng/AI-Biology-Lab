# 线虫胚胎的成像深度与体积分配

[返回成果表](../README.md)　·　Codex　·　**B**

两套成像资料显示，姐妹细胞在成像轴上的相对位置可以预测体积读数，混合不同朝向会影响跨代关联。

## 证据边界

17 个受压胚胎用于发现，8 个非压扁胚胎用于方向检验。早期 12 个观测的中心深度相关为 0.879。两套导出坐标有固定比例差。不能把跨代负相关归因于细胞主动纠偏。本研究与仓库原有的分裂时序研究对象不同。

## 公开来源

- [nature.com · s41467-020-19863-x](https://www.nature.com/articles/s41467-020-19863-x)
- [nature.com · s41467-025-58878-0](https://www.nature.com/articles/s41467-025-58878-0)
- [zenodo.org · 19795530](https://zenodo.org/records/19795530)
- [pmc.ncbi.nlm.nih.gov · PMC7721714](https://pmc.ncbi.nlm.nih.gov/articles/PMC7721714/)
- [pmc.ncbi.nlm.nih.gov · PMC12008310](https://pmc.ncbi.nlm.nih.gov/articles/PMC12008310/)
- [DOI 10.1093/nar/gkag1182](https://doi.org/10.1093/nar/gkag1182)

## 可下载数据

[early_check.csv](../data/embryo/early_check.csv) · [held.csv](../data/embryo/held.csv) · [model_null.csv](../data/embryo/model_null.csv) · [model_rescaled.csv](../data/embryo/model_rescaled.csv)

## Codex · 线虫胚胎的体积分配与成像方向

| 队列 | 原始跨代 r | 按朝向去组均值后 r | 组间差异占跨代协方差 | 逐个删除胚胎后该占比 |
|---|---:|---:|---:|---:|
| CShaper，17 例 | −0.762 | −0.251 | 90.4% | 86.0%–96.3% |
| CMap，8 例 | −0.670 | −0.450 | 72.5% | 64.4%–82.3% |

| 数据 | 胚胎数 | r(B,D) | 性质 |
|---|---:|---:|---|
| CShaper 对应的 EMERGE 表 | 17 | +0.912 | 选题数据 |
| CMap 对应的 EMERGE 表 | 8 | +0.786 | 选题数据 |
| Thiels 早期分割网格 | 12 | +0.879 | 双侧精确 p = 0.000179，通过 |
| EMERGE 高速成像 | 6 | −0.351 | 双侧精确 p = 0.499，方向相反，失败 |

| 队列 | Z 模型均方误差降幅 | X 模型 | Y 模型 | Z 有改善的胚胎 | 更晚 96 对的 Z 降幅 |
|---|---:|---:|---:|---:|---:|
| CShaper | 25.63% | −0.41% | +0.43% | 17/17 | +2.10% |
| CMap | 18.45% | −1.60% | −3.24% | 6/8 | −0.64% |

| 文件 | 对齐记录 | 其中完整的 XYZ | 整包坐标除以单表坐标所得比例 | 体积与面积最大绝对差 |
|---|---:|---:|---:|---:|
| Sample1–8 | 395,741 | 389,834 | 三个轴均为 0.72 | 0 |
| 对照 Sample11 | 21,017 | 20,533 | 三个轴均为 1.00 | 0 |

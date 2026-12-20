# rps14 和 clpP 的先例与计数口径

**保留观测，收窄首创性主张。** 已有工作研究了两个编辑事件的共同出现，也已按单个事件的状态分析转录本末端。能单独评估的增量是固定分组、跨材料预测和误差检查。未确认这些具体比较享有首创权。

## 原始研究和程序记录

- [2021 年研究，图 5 和结果部分](https://doi.org/10.3390/ijms222011297)明示 rps14 两处编辑事件有部分依赖性。原作者已用同一条长读段计数。[CT 汇总表](https://forge.inrae.fr/guillem.rigaill/nanopore_chloro/-/blob/3d8068a64e5cc48f3686bb9492442a83e7f554fb/first_draft/output_analysis/CT_All_rep_Fisher_simple_new.csv#L6)和[逐库合并程序](https://forge.inrae.fr/guillem.rigaill/nanopore_chloro/-/blob/3d8068a64e5cc48f3686bb9492442a83e7f554fb/first_draft/Code_extract_new.R#L61-76)提供可核对的已有计算。
- [原作者 2022 年的分析程序](https://forge.inrae.fr/guillem.rigaill/nanopore_chloro/-/blob/3d8068a64e5cc48f3686bb9492442a83e7f554fb/Benjamin_Debut_Stage/extremities.R#L109-125)遍历 3′ 与 5′ 末端，按[单一成熟事件的状态分组](https://forge.inrae.fr/guillem.rigaill/nanopore_chloro/-/blob/3d8068a64e5cc48f3686bb9492442a83e7f554fb/Benjamin_Debut_Stage/extremities_utils.R#L521-530)，还写有[按基因型分图](https://forge.inrae.fr/guillem.rigaill/nanopore_chloro/-/blob/3d8068a64e5cc48f3686bb9492442a83e7f554fb/Benjamin_Debut_Stage/extremities.R#L387-400)的代码。这证明分析思路已有先例，不能单凭代码认定每张图都已运行并发表。[JOBIM 2022 会议摘要 T7.14](https://jobim2022.sciencesconf.org/data/pages/JOBIM2022_proceedings_posters_demos.pdf#page=170)也记录了相关工作。
- [clpP 的已选峰](https://forge.inrae.fr/guillem.rigaill/nanopore_chloro/-/blob/3d8068a64e5cc48f3686bb9492442a83e7f554fb/Benjamin_Debut_Stage/extremities.R#L539-546)包括 69,743 和 69,794，分别落在本项目此前比较的 69,745±3 和 69,795±3 窗内。程序还列出了 atpF 的末端。撤回将这些峰或按末端对照编辑读数视为首创的解释。原四库计数和技术局限保留。
- [原作者的处理脚本](https://forge.inrae.fr/guillem.rigaill/nanopore_chloro/-/blob/3d8068a64e5cc48f3686bb9492442a83e7f554fb/fastq_processing.sh#L134-140)有去除 3′ 接头和四个随机碱基、再去除 5′ 接头的步骤。论文与代码中的固定片段长度也有差异。本次三份旧叶片归档未回收到合格的完整端标记，不能凭比对端代替。仅凭这段脚本无法证明提交到数据库的每条记录都经过相同步骤。

## 四格计数的分母

两位次序为拟南芥叶绿体参考坐标 37,092、37,161，对应编码序列第 149 位和第 80 位。T 指转录方向的编辑样读数，C 为参考样读数。原表 TT、TF、FT、FF 在下表中记为 TT、TC、CT、CC。只计两中心均可判的记录。

| 来源 | TT | TC | CT | CC | 可判总数 |
| --- | ---: | ---: | ---: | ---: | ---: |
| 作者 CT 合并表 | 3,955 | 191 | 335 | 161 | 4,642 |
| 本次 C 三库重新比对，按旧筛选 | 3,939 | 188 | 332 | 159 | 4,618 |
| [作者另一份汇总表第 130 行](https://forge.inrae.fr/guillem.rigaill/nanopore_chloro/-/blob/3d8068a64e5cc48f3686bb9492442a83e7f554fb/first_draft/Analyses_ED.csv#L130) | 4,250 | 206 | 368 | 180 | 5,004 |
| [作者 PT 合并表](https://forge.inrae.fr/guillem.rigaill/nanopore_chloro/-/blob/3d8068a64e5cc48f3686bb9492442a83e7f554fb/first_draft/output_analysis/PT_All_rep_Fisher_simple_new.csv#L4) | 4,926 | 282 | 1,344 | 495 | 7,047 |

CT 与 PT 各自的三张分库表相加，都与对应合并表完全相等。本次重新比对的净差为 −24 条，不能说明只是遗漏 24 条。另一份汇总表的输入与筛选方式尚未核准，保留各自分母。PT 是作者的文件组名，未核实其样本身份，不作具体干预解释。

本次未在这些记录中确认原作者已实行同样的 0–2 位对 3–16 位双 C 比较。这仅限定检索所见。数据来自原研究者，本次工作属于公开资料二次分析。

[两位点分析](joint.md) · [clpP 结果](../studies/clpp.md) · [已核对的文件和版本](../data/joint/lineage361.tsv)

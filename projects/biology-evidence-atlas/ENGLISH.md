# Research atlas · December 2026

[中文成果表](README.md) · [Evidence and reproduction](REPRODUCTION.md) · [Catalog TSV](catalog.tsv) · [Source fingerprints](provenance.tsv)

The December 19–21 investigation is closed. These 47 questions include reanalyses, checks on measurement and claims that were withdrawn. Several studies use the same records. The highest internal grade is B+.

## How to read the ranking

Rank reflects our editorial assessment of the contribution. We gave priority to results that change what can be inferred from data, then considered scope and independent support. Grade describes evidence strength. A tightly documented artifact can rank ahead of a repeatable association with little predictive gain. None of the entries establishes discovery priority.

B+ denotes repeatable findings within related tasks or an exact counterexample that changes the interpretation of the data. B covers bounded observations or confirmation of prior annotations, B− denotes a sensitive local result and C+ denotes a candidate association. These internal grades carry no external review or discovery priority. No result reached the project's top tier.

Rounds 17 and 18 extend the existing studies. See the [silique analysis](reports/terminal.md), [joint RNA measurements](reports/joint.md) and [prior work](reports/priority.md). Earlier grades are unchanged.

Rounds 19–23 add five analyses by Codex, pending independent review. The [GAPDH example](studies/gapdh.md) gives a limit on what can be learned from static counts. Only one external file met the [RPS21 criterion](studies/rps21.md). None met the [original RPL10 and panel criteria](studies/rpl10.md).

## Final additions

The [archaeal review](reports/archaea.md) adds six linked questions. They concern [control identity](studies/control-identity.md), [residue mapping](studies/rnase-register.md), [annotation overlap](studies/overlap-audit.md), [replication labels](studies/heldout-audit.md), [candidate accounting](studies/archaea.md) and [a published RNA](studies/sr-h45.md). Five remaining models share one entry. Their expression and function remain unconfirmed. Topic pages give detailed evidence in Chinese.

| Rank | Topic | Finding and limits | Evidence |
| ---: | --- | --- | --- |
| 1 | [GAPDH and the limits of splice-order inference](studies/gapdh.md) | Four exact distributions fit the same intermediate counts. Either of two orders can rank first under the same observation weights. | B+ |
| 2 | [Stimulus allocation and choice history](studies/allocation.md) | In 17,677 matched groups the choice slope changed from +0.670 to −0.146 after standardizing allocation opportunities. | B+ |
| 3 | [Random hold requirements and waiting](studies/waiting.md) | A longer required hold predicted fewer long waits on the next trial. The effect recurred in a further 71 mice. | B+ |
| 4 | [One-base alignment shift in maize](studies/maize-end.md) | All 662 paired observations in one end class shifted by one base with the adapter and returned after trimming. Controls showed 0/7,388. | B |
| 5 | [Depth and embryo volume estimates](studies/embryo.md) | Two imaging datasets show how embryo orientation affects apparent compensation across divisions. | B |
| 6 | [Wheel reversal and choice repetition](studies/reward.md) | Movement and choice diverged within related tasks. A joint test in a different task failed. | B+ |
| 7 | [Small wheel movements before the stimulus](studies/quiet.md) | A directional association in 178 mice yielded only a 0.07% relative reduction in prediction error. | B+ |
| 8 | [Known RNA calibration](studies/audit-rfam.md) | 28 of 687 sampled seeds failed their own model threshold. Only 3 of 23 families passed the two-pair criterion. | Method audit |
| 9 | [Direction errors and recovery](studies/denominator.md) | Across 417,764 comparable trials, improving conditional accuracy did not raise the overall frequency of corrections. | B |
| 10 | [Archive identity and dependence](studies/archive-identity.md) | Sixteen poplar runs form eight pairs with identical sequence multisets. Adjacent records were dependent in a separate long-read study. | 数据核查 |
| 11 | [Arabidopsis rps14 ends and editing](studies/rps14.md) | Shorter-end records showed 4.24 and 8.56 percentage points more editing at two sites. The sample-level signs agreed in 11/13 and 13/14 informative comparisons. Transfer across stages is uncertain. | B |
| 12 | [When positive controls measure another RNA](studies/control-identity.md) | None of 38 tested segments retained the named target. All ten significant pairs mapped to 5S rRNA or tRNA. | Methods audit |
| 13 | [Workbook and column identity](studies/audit-matrix.md) | Three checks locate discrepancies without inferring experimental assignments. | Data audit |
| 14 | [clpP transcript ends and editing](studies/clpp.md) | Four held-out libraries supported the direction. Paired Illumina fragments were too sparse to test both windows. | C+ |
| 15 | [Plastid psaC transcript ends](studies/plastid.md) | Six libraries contained 1,579 reads with both specified boundaries. The structural screen had no two-pair hits after correction. | B |
| 16 | [RPS21 and two possible processing routes](studies/rps21.md) | Only one of 285 comparisons passed correction, in H358. Merging repeated endpoints removed significance. Two models fit the counts. | C+ |
| 17 | [Can two hidden classes explain four introns?](studies/states.md) | Of 21 windows with repeated evidence against a two-class model, five across three genes survived stricter checks. A continuous hidden factor remains possible. | C+ |
| 18 | [Complementary states of four introns](studies/complements.md) | Two comparisons in an external K562 study gave adjusted p values of 0.0058 and 0.0045. Only nine genes informed each comparison. | C+ |
| 19 | [Predicting known chloroplast editing states](studies/edit-prediction.md) | Sixteen sites were informative. Mean AUC fell from 0.660 to 0.494 after selection and matching. | C+ |
| 20 | [LHCA2 and LHCA4 in constant light](studies/antenna.md) | Two antenna transcripts changed relative rank. A separate eight-library study supported the relative change. | B |
| 21 | [Family signal and member-level alignment](studies/rnase-register.md) | Two members agreed with the reference at 24/24 and 16/24 pairs. All eight disputed mappings favored the reference in both structures. | Internal calibration |
| 22 | [Conditional association in RPL10 and a 56-gene panel](studies/rpl10.md) | An association changed sign in all 16 tables after conditioning on two other introns. None of eight external tests met the criteria. | C+ |
| 23 | [Clustering within gamete labels](studies/crossover.md) | Short crossover intervals clustered in one dataset. Label mixtures remain plausible. | One study |
| 24 | [Choice history across training](studies/training.md) | Longitudinal observations in 230 mice differ by training stage. Two predictions in another task failed. | B |
| 25 | [Audiovisual conflict](studies/modality.md) | Reward predicted action repetition more clearly than reuse of a sensory modality. | B |
| 26 | [tRNA attribution and selection sensitivity](studies/overlap-audit.md) | All 29 row–pair observations from eight overlapping rows fell in annotated tRNAs. Changing one list member materially changed the comparison. | Data audit |
| 27 | [Small RNA annotations](studies/audit-sno.md) | Interval rules and copy ambiguity affect reproducibility. | Data audit |
| 28 | [What the replication label counted](studies/heldout-audit.md) | Of 34 combined positives, 29 also met the count in held-out data alone. Three had no separate value, one had zero and one had one pair. | Methods audit |
| 29 | [What survived the archaeal RNA review](studies/archaea.md) | Five of 50 models remained exploratory. Some shared observations. Direct expression, function and novelty remain unconfirmed. | Exploratory |
| 30 | [Age and transcript length](studies/aging.md) | The conditional slope weakened after adjustment for ribosomal fraction. | B− |
| 31 | [LHCB4 under high light](studies/light.md) | The relative response depends on the member, time and dataset. | C+ |
| 32 | [Recovery versus continued light](studies/recovery.md) | A four-group interaction awaits a comparable independent study. | C+ |
| 33 | [Rice rps14 and transfer across species](studies/rice-edit.md) | The strict test missed in rice. Auxiliary readouts were positive, while four adequately covered poplar libraries went the other way at site 149. | C+ |
| 34 | [Distal ABCI11 splicing](studies/abci11.md) | Three local forms recurred. The 83-nt exon had annotation precedent and the genotype comparison failed. | B · annotation |
| 35 | [U36a and U38](studies/u36.md) | Long reads support two known junctions. The archive provides additional observations. | B · annotation |
| 36 | [ndhD boundaries](studies/ndhd.md) | The original directional prediction failed. Broadening the windows changes the interpretation. | Exploratory |
| 37 | [PsbQ abundance](studies/psbq.md) | A time-specific contrast survived a held-out check with a correction to the protein identifier. | C+ |
| 38 | [Co-migration of rice proteins](studies/rice.md) | Cross-species evidence weakened after revised protein attribution and workbook joins. | C+ |
| 39 | [PPD5 and PsbP1](studies/lumen.md) | Related proteins and migration profiles argue against a specific stable complex. | C+ |
| 40 | [sR-h45 and the wrong endpoint reference](studies/sr-h45.md) | Three public studies showed signal at a known RNA. The cited deletion interval cannot establish native transcript-end accuracy. | Known RNA |
| 41 | [Other RNA junctions](studies/native.md) | A further 28 million read pairs did not add support for the SnoR92 junction. | Exploratory |
| 42 | [Light, salt and temperature](studies/saltheat.md) | Sample identity conflicts led to withdrawal of the physiological interpretation. | Withdrawn |
| 43 | [Cell division memory](studies/division.md) | Available lineages did not distinguish the competing models. | Inconclusive |
| 44 | [Crossover models](studies/exchange.md) | Spatial resolution and biological clustering limit separation of mechanisms. | Inconclusive |
| 45 | [Translation and turnover](studies/translation.md) | The candidate datasets lack comparable measurements. | Closed |
| 46 | [tRNA modification and fragments](studies/trna.md) | Full-length and fragment reads cannot establish the prior state of one molecule. | Closed |
| 47 | [HARP-GExY](studies/harp.md) | Inconsistent denominators and non-independent observations invalidate the original novelty claim. | Archived |

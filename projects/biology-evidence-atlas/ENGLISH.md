# Research atlas · December 2026

[中文成果表](README.md) · [Evidence and reproduction](REPRODUCTION.md) · [Catalog TSV](catalog.tsv) · [Source fingerprints](provenance.tsv)

Codex and Antigravity analyzed published data from other research groups. Results from overlapping records and computational rechecks share an evidence base. The topic pages are in Chinese and link to quantitative tables, public studies and limitations. The ordering reflects how much each result changes the scientific interpretation, the independence of the observations and the strength of evidence.

B+ denotes repeatable findings within related tasks or an exact counterexample that changes the interpretation of the data. B covers bounded observations or confirmation of prior annotations, B− denotes a sensitive local result and C+ denotes a candidate association. These internal grades carry no external review or discovery priority. No result reached the project's top tier.

Rounds 17 and 18 extend the existing studies. See the [silique analysis](reports/terminal.md), [joint RNA measurements](reports/joint.md) and [prior work](reports/priority.md). Earlier grades are unchanged.

Rounds 19–23 add five analyses by Codex, pending independent review. The [GAPDH example](studies/gapdh.md) gives a limit on what can be learned from static counts. Only one external file met the [RPS21 criterion](studies/rps21.md). None met the [original RPL10 and panel criteria](studies/rpl10.md).

| Rank | Topic | Finding and limits | Evidence |
| ---: | --- | --- | --- |
| 1 | [Stimulus allocation and choice history](studies/allocation.md) | In 17,677 matched groups the choice slope changed from +0.670 to −0.146 after standardizing allocation opportunities. | B+ |
| 2 | [Random hold requirements and waiting](studies/waiting.md) | A longer required hold predicted less long waiting on the next trial. The effect recurred in a further 71 mice. | B+ |
| 3 | [Small wheel movements before the stimulus](studies/quiet.md) | A directional association in 178 mice yielded only a 0.07% relative reduction in prediction error. | B+ |
| 4 | [Wheel reversal and choice repetition](studies/reward.md) | Movement and choice diverged within related tasks. A joint test in a different task failed. | B+ |
| 5 | [GAPDH and the limits of splice-order inference](studies/gapdh.md) | Four exact distributions fit the same intermediate counts. Either of two orders can rank first under the same observation weights. | B+ |
| 6 | [Depth and embryo volume estimates](studies/embryo.md) | Two imaging datasets show how embryo orientation affects apparent compensation across divisions. | B |
| 7 | [Direction errors and recovery](studies/denominator.md) | Across 417,764 comparable trials, improving conditional accuracy did not raise the overall frequency of corrections. | B |
| 8 | [One-base alignment shift in maize](studies/maize-end.md) | All 662 paired observations in one end class shifted by one base with the adapter and returned after trimming. Controls showed 0/7,388. | B |
| 9 | [Arabidopsis rps14 ends and editing](studies/rps14.md) | Shorter-end records showed 4.24 and 8.56 percentage points more editing at two sites. The sample-level signs agreed in 11/13 and 13/14 informative comparisons. Transfer across stages is uncertain. | B |
| 10 | [Plastid psaC transcript ends](studies/plastid.md) | Six libraries contained 1,579 reads with both specified boundaries. The structural screen had no two-pair hits after correction. | B |
| 11 | [LHCA2 and LHCA4 in constant light](studies/antenna.md) | Two antenna transcripts changed relative rank. A separate eight-library study supported the relative change. | B |
| 12 | [Choice history across training](studies/training.md) | Longitudinal observations in 230 mice differ by training stage. Two predictions in another task failed. | B |
| 13 | [Audiovisual conflict](studies/modality.md) | Reward predicted action repetition more clearly than reuse of a sensory modality. | B |
| 14 | [Distal ABCI11 splicing](studies/abci11.md) | Three local forms recurred. The 83-nt exon had annotation precedent and the genotype comparison failed. | B · annotation |
| 15 | [U36a and U38](studies/u36.md) | Long reads support two known junctions. The archive provides additional observations. | B · annotation |
| 16 | [Age and transcript length](studies/aging.md) | The conditional slope weakened after adjustment for ribosomal fraction. | B− |
| 17 | [RPS21 and two possible processing routes](studies/rps21.md) | Only one of 285 comparisons passed correction, in H358. Merging repeated endpoints removed significance. Two models fit the counts. | C+ |
| 18 | [Complementary states of four introns](studies/complements.md) | Two comparisons in an external K562 study gave adjusted p values of 0.0058 and 0.0045. Only nine genes informed each comparison. | C+ |
| 19 | [Can two hidden classes explain four introns?](studies/states.md) | Of 21 windows with repeated evidence against a two-class model, five across three genes survived stricter checks. A continuous hidden factor remains possible. | C+ |
| 20 | [Conditional association in RPL10 and a 56-gene panel](studies/rpl10.md) | An association changed sign in all 16 tables after conditioning on two other introns. None of eight external tests met the criteria. | C+ |
| 21 | [Rice rps14 and transfer across species](studies/rice-edit.md) | The strict test missed in rice. Auxiliary readouts were positive, while four adequately covered poplar libraries went the other way at site 149. | C+ |
| 22 | [Predicting known chloroplast editing states](studies/edit-prediction.md) | Sixteen sites were informative. Mean AUC fell from 0.660 to 0.494 after selection and matching. | C+ |
| 23 | [clpP transcript ends and editing](studies/clpp.md) | Four held-out libraries supported the direction. Paired Illumina fragments were too sparse to test both windows. | C+ |
| 24 | [LHCB4 under high light](studies/light.md) | The relative response depends on the member, time and dataset. | C+ |
| 25 | [Recovery versus continued light](studies/recovery.md) | A four-group interaction awaits a comparable independent study. | C+ |
| 26 | [PsbQ abundance](studies/psbq.md) | A time-specific contrast survived a held-out check with a correction to the protein identifier. | C+ |
| 27 | [Co-migration of rice proteins](studies/rice.md) | Cross-species evidence weakened after revised protein attribution and workbook joins. | C+ |
| 28 | [PPD5 and PsbP1](studies/lumen.md) | Related proteins and migration profiles argue against a specific stable complex. | C+ |
| 29 | [ndhD boundaries](studies/ndhd.md) | The original directional prediction failed. Broadening the windows changes the interpretation. | Exploratory |
| 30 | [Clustering within gamete labels](studies/crossover.md) | Short crossover intervals clustered in one dataset. Label mixtures remain plausible. | One study |
| 31 | [Other RNA junctions](studies/native.md) | A further 28 million read pairs did not add support for the SnoR92 junction. | Exploratory |
| 32 | [Known RNA calibration](studies/audit-rfam.md) | 28 of 687 sampled seeds failed their own model threshold. Only 3 of 23 families passed the two-pair criterion. | Method audit |
| 33 | [Archive identity and dependence](studies/archive-identity.md) | Sixteen poplar runs form eight pairs with identical sequence multisets. Adjacent records were dependent in a separate long-read study. | 数据核查 |
| 34 | [Workbook and column identity](studies/audit-matrix.md) | Three checks locate discrepancies without inferring experimental assignments. | Data audit |
| 35 | [Small RNA annotations](studies/audit-sno.md) | Interval rules and copy ambiguity affect reproducibility. | Data audit |
| 36 | [Light, salt and temperature](studies/saltheat.md) | Sample identity conflicts led to withdrawal of the physiological interpretation. | Withdrawn |
| 37 | [Cell division memory](studies/division.md) | Available lineages did not distinguish the competing models. | Inconclusive |
| 38 | [Translation and turnover](studies/translation.md) | The candidate datasets lack comparable measurements. | Closed |
| 39 | [tRNA modification and fragments](studies/trna.md) | Full-length and fragment reads cannot establish the prior state of one molecule. | Closed |
| 40 | [Crossover models](studies/exchange.md) | Spatial resolution and biological clustering limit separation of mechanisms. | Inconclusive |
| 41 | [HARP-GExY](studies/harp.md) | Inconsistent denominators and non-independent observations invalidate the original novelty claim. | Archived |

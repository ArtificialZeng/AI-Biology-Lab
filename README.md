# AI Biology Lab

Research in quantitative developmental biology, computational biology and mathematical biology. Each project records its evidence, assumptions and review status. Maintained by [Shawn Zeng (Zijian Zeng)](https://github.com/ArtificialZeng).

[中文](README.zh-CN.md) · [All projects](docs/PROJECT_INDEX.md) · [Reproduction](docs/REPRODUCIBILITY.md) · [Reviewer guide](docs/VALIDATION.md)

[Evidence note](projects/assembly-count-note/README.md) · Four of 38 assemblies had two recorded hits for one historical candidate. Its function remains unresolved.

## Codex and Antigravity · 47 ranked studies

[Evidence atlas](projects/biology-evidence-atlas/ENGLISH.md) · [中文成果表](projects/biology-evidence-atlas/README.md) · [Archaeal review](projects/biology-evidence-atlas/reports/archaea.md) · [Reproduction](projects/biology-evidence-atlas/REPRODUCTION.md) · [TSV](projects/biology-evidence-atlas/catalog.tsv)

**December 21, 2026 · This research series is closed.** We ranked these studies by how much they change a scientific interpretation, then by scope and independent support. Grades describe the evidence. The highest internal grade is **B+**. The table includes audits and withdrawn interpretations.

**Why these three rank highest** The [GAPDH counterexample](projects/biology-evidence-atlas/studies/gapdh.md) shows that identical counts and observation weights allow two different splicing orders to rank first. In [mouse behavior](projects/biology-evidence-atlas/studies/allocation.md), adjusting for stimulus allocation reverses a choice slope. A [randomly assigned hold time](projects/biology-evidence-atlas/studies/waiting.md) and the animal’s actual elapsed time predict opposite changes in subsequent waiting.

**Final update** · Six entries cover the archaeal analysis and its checks. Of 34 models labeled replicated, [29 also met the count in the held-out group alone](projects/biology-evidence-atlas/studies/heldout-audit.md). The [five model records retained after review](projects/biology-evidence-atlas/studies/archaea.md) share one exploratory entry. No independent functional validation was obtained.

| Rank | Topic | Finding and limits | Grade |
| ---: | --- | --- | --- |
| 1 | [GAPDH and the limits of splice-order inference](projects/biology-evidence-atlas/studies/gapdh.md) | Four exact distributions fit the same intermediate counts. Either of two orders can rank first under the same observation weights. | B+ |
| 2 | [Stimulus allocation and choice history](projects/biology-evidence-atlas/studies/allocation.md) | In 17,677 matched groups the choice slope changed from +0.670 to −0.146 after standardizing allocation opportunities. | B+ |
| 3 | [Random hold requirements and waiting](projects/biology-evidence-atlas/studies/waiting.md) | A longer required hold predicted fewer long waits on the next trial. The effect recurred in a further 71 mice. | B+ |
| 4 | [One-base alignment shift in maize](projects/biology-evidence-atlas/studies/maize-end.md) | All 662 paired observations in one end class shifted by one base with the adapter and returned after trimming. Controls showed 0/7,388. | B |
| 5 | [Depth and embryo volume estimates](projects/biology-evidence-atlas/studies/embryo.md) | Two imaging datasets show how embryo orientation affects apparent compensation across divisions. | B |
| 6 | [Wheel reversal and choice repetition](projects/biology-evidence-atlas/studies/reward.md) | Movement and choice diverged within related tasks. A joint test in a different task failed. | B+ |
| 7 | [Small wheel movements before the stimulus](projects/biology-evidence-atlas/studies/quiet.md) | A directional association in 178 mice yielded only a 0.07% relative reduction in prediction error. | B+ |
| 8 | [Known RNA calibration](projects/biology-evidence-atlas/studies/audit-rfam.md) | 28 of 687 sampled seeds failed their own model threshold. Only 3 of 23 families passed the two-pair criterion. | Method audit |
| 9 | [Direction errors and recovery](projects/biology-evidence-atlas/studies/denominator.md) | Across 417,764 comparable trials, improving conditional accuracy did not raise the overall frequency of corrections. | B |
| 10 | [Archive identity and dependence](projects/biology-evidence-atlas/studies/archive-identity.md) | Sixteen poplar runs form eight pairs with identical sequence multisets. Adjacent records were dependent in a separate long-read study. | 数据核查 |
| 11 | [Arabidopsis rps14 ends and editing](projects/biology-evidence-atlas/studies/rps14.md) | Shorter-end records showed 4.24 and 8.56 percentage points more editing at two sites. The sample-level signs agreed in 11/13 and 13/14 informative comparisons. Transfer across stages is uncertain. | B |
| 12 | [When positive controls measure another RNA](projects/biology-evidence-atlas/studies/control-identity.md) | None of 38 tested segments retained the named target. All ten significant pairs mapped to 5S rRNA or tRNA. | Methods audit |
| 13 | [Workbook and column identity](projects/biology-evidence-atlas/studies/audit-matrix.md) | Three checks locate discrepancies without inferring experimental assignments. | Data audit |
| 14 | [clpP transcript ends and editing](projects/biology-evidence-atlas/studies/clpp.md) | Four held-out libraries supported the direction. Paired Illumina fragments were too sparse to test both windows. | C+ |
| 15 | [Plastid psaC transcript ends](projects/biology-evidence-atlas/studies/plastid.md) | Six libraries contained 1,579 reads with both specified boundaries. The structural screen had no two-pair hits after correction. | B |
| 16 | [RPS21 and two possible processing routes](projects/biology-evidence-atlas/studies/rps21.md) | Only one of 285 comparisons passed correction, in H358. Merging repeated endpoints removed significance. Two models fit the counts. | C+ |
| 17 | [Can two hidden classes explain four introns?](projects/biology-evidence-atlas/studies/states.md) | Of 21 windows with repeated evidence against a two-class model, five across three genes survived stricter checks. A continuous hidden factor remains possible. | C+ |
| 18 | [Complementary states of four introns](projects/biology-evidence-atlas/studies/complements.md) | Two comparisons in an external K562 study gave adjusted p values of 0.0058 and 0.0045. Only nine genes informed each comparison. | C+ |
| 19 | [Predicting known chloroplast editing states](projects/biology-evidence-atlas/studies/edit-prediction.md) | Sixteen sites were informative. Mean AUC fell from 0.660 to 0.494 after selection and matching. | C+ |
| 20 | [LHCA2 and LHCA4 in constant light](projects/biology-evidence-atlas/studies/antenna.md) | Two antenna transcripts changed relative rank. A separate eight-library study supported the relative change. | B |
| 21 | [Family signal and member-level alignment](projects/biology-evidence-atlas/studies/rnase-register.md) | Two members agreed with the reference at 24/24 and 16/24 pairs. All eight disputed mappings favored the reference in both structures. | Internal calibration |
| 22 | [Conditional association in RPL10 and a 56-gene panel](projects/biology-evidence-atlas/studies/rpl10.md) | An association changed sign in all 16 tables after conditioning on two other introns. None of eight external tests met the criteria. | C+ |
| 23 | [Clustering within gamete labels](projects/biology-evidence-atlas/studies/crossover.md) | Short crossover intervals clustered in one dataset. Label mixtures remain plausible. | One study |
| 24 | [Choice history across training](projects/biology-evidence-atlas/studies/training.md) | Longitudinal observations in 230 mice differ by training stage. Two predictions in another task failed. | B |
| 25 | [Audiovisual conflict](projects/biology-evidence-atlas/studies/modality.md) | Reward predicted action repetition more clearly than reuse of a sensory modality. | B |
| 26 | [tRNA attribution and selection sensitivity](projects/biology-evidence-atlas/studies/overlap-audit.md) | All 29 row–pair observations from eight overlapping rows fell in annotated tRNAs. Changing one list member materially changed the comparison. | Data audit |
| 27 | [Small RNA annotations](projects/biology-evidence-atlas/studies/audit-sno.md) | Interval rules and copy ambiguity affect reproducibility. | Data audit |
| 28 | [What the replication label counted](projects/biology-evidence-atlas/studies/heldout-audit.md) | Of 34 combined positives, 29 also met the count in held-out data alone. Three had no separate value, one had zero and one had one pair. | Methods audit |
| 29 | [What survived the archaeal RNA review](projects/biology-evidence-atlas/studies/archaea.md) | Five of 50 models remained exploratory. Some shared observations. Direct expression, function and novelty remain unconfirmed. | Exploratory |
| 30 | [Age and transcript length](projects/biology-evidence-atlas/studies/aging.md) | The conditional slope weakened after adjustment for ribosomal fraction. | B− |
| 31 | [LHCB4 under high light](projects/biology-evidence-atlas/studies/light.md) | The relative response depends on the member, time and dataset. | C+ |
| 32 | [Recovery versus continued light](projects/biology-evidence-atlas/studies/recovery.md) | A four-group interaction awaits a comparable independent study. | C+ |
| 33 | [Rice rps14 and transfer across species](projects/biology-evidence-atlas/studies/rice-edit.md) | The strict test missed in rice. Auxiliary readouts were positive, while four adequately covered poplar libraries went the other way at site 149. | C+ |
| 34 | [Distal ABCI11 splicing](projects/biology-evidence-atlas/studies/abci11.md) | Three local forms recurred. The 83-nt exon had annotation precedent and the genotype comparison failed. | B · annotation |
| 35 | [U36a and U38](projects/biology-evidence-atlas/studies/u36.md) | Long reads support two known junctions. The archive provides additional observations. | B · annotation |
| 36 | [ndhD boundaries](projects/biology-evidence-atlas/studies/ndhd.md) | The original directional prediction failed. Broadening the windows changes the interpretation. | Exploratory |
| 37 | [PsbQ abundance](projects/biology-evidence-atlas/studies/psbq.md) | A time-specific contrast survived a held-out check with a correction to the protein identifier. | C+ |
| 38 | [Co-migration of rice proteins](projects/biology-evidence-atlas/studies/rice.md) | Cross-species evidence weakened after revised protein attribution and workbook joins. | C+ |
| 39 | [PPD5 and PsbP1](projects/biology-evidence-atlas/studies/lumen.md) | Related proteins and migration profiles argue against a specific stable complex. | C+ |
| 40 | [sR-h45 and the wrong endpoint reference](projects/biology-evidence-atlas/studies/sr-h45.md) | Three public studies showed signal at a known RNA. The cited deletion interval cannot establish native transcript-end accuracy. | Known RNA |
| 41 | [Other RNA junctions](projects/biology-evidence-atlas/studies/native.md) | A further 28 million read pairs did not add support for the SnoR92 junction. | Exploratory |
| 42 | [Light, salt and temperature](projects/biology-evidence-atlas/studies/saltheat.md) | Sample identity conflicts led to withdrawal of the physiological interpretation. | Withdrawn |
| 43 | [Cell division memory](projects/biology-evidence-atlas/studies/division.md) | Available lineages did not distinguish the competing models. | Inconclusive |
| 44 | [Crossover models](projects/biology-evidence-atlas/studies/exchange.md) | Spatial resolution and biological clustering limit separation of mechanisms. | Inconclusive |
| 45 | [Translation and turnover](projects/biology-evidence-atlas/studies/translation.md) | The candidate datasets lack comparable measurements. | Closed |
| 46 | [tRNA modification and fragments](projects/biology-evidence-atlas/studies/trna.md) | Full-length and fragment reads cannot establish the prior state of one molecule. | Closed |
| 47 | [HARP-GExY](projects/biology-evidence-atlas/studies/harp.md) | Inconsistent denominators and non-independent observations invalidate the original novelty claim. | Archived |

## Featured results

Scientific scope and strength of evidence determine the order. Independent empirical checks and exact proofs are identified alongside the claims they support.

### 1. Division timing in developing embryos

In public lineages from two independently acquired *Caenorhabditis elegans* imaging archives, the choice of division label changes estimated timing associations. In the 52-embryo RIKEN archive, one matched swap changes the mean slope by **+0.673** (95% CI **0.277 to 1.070**). Another endpoint definition yields an interval spanning zero. The manuscript also shows when the same coarse timing record permits opposite slopes. This is an observational manuscript prepared for specialist review.

[Project](projects/embryo-division-timing/README.md) · [Manuscript v7](projects/embryo-division-timing/v7/manuscript_main.pdf) · [Supplement](projects/embryo-division-timing/v7/supplementary_info.pdf) · [Main figure](projects/embryo-division-timing/v7/figures/Fig1_optical_boundary_control.pdf)

### 2. BioXArena-Pro single-cell benchmark

A computational benchmark with preregistered held-out analyses, calibration checks and comparisons with native baselines. The comparison depends on the metric and evaluation regime. The preprint and audit ledger report both gains and counterevidence.

[Preprint v2.2](projects/bioxarena-pro-scaffold/docs/preprint/BioXArena_xatlas_preprint_v2.2.pdf) · [Audit ledger](projects/bioxarena-pro-scaffold/reports/AUDIT_LEDGER.csv)

### 3. Mixed-mechanism phosphorylation

For specified published model rates, exact algebra certifies equilibrium instability for all finite kinase totals at or above a sufficient bound. A separate interval certificate and persistence argument give an attracting periodic branch for sufficiently large totals and a strictly positive leading correction to its period. The full source conjecture and priority remain open.

[Project and exact proof](projects/mixed-phosphorylation/README.md) · [Periodic branch and period correction](projects/mixed-phosphorylation/validated-cycle/README.md)

## Selected mathematical results

| Result | Scope |
| --- | --- |
| [Sensor placement on leaking trees](projects/tree-sensor-linkages/README.md) | Exact rank and a criterion for generic local identifiability for any nonempty known leak set. |
| [Fixation bounds on regular graphs](projects/two-graph-moran-matching/README.md) | Exact bounds in both type orientations for connected noncomplete regular graphs. |
| [Periodic adaptation](projects/periodic-adaptation/README.md) | An attracting periodic response and a signed mean-deficit identity for a published reversible motif. |
| [Other proofs and counterexamples](docs/PROJECT_INDEX.md) | Project-level statements, exact checks and unresolved cases. |

## Software and data audits

[Paper-Code Auditor](projects/paper-code-auditor/README.md) · [ORD Data Auditor](projects/ord-data-auditor/README.md) · [Protein Metric Auditor](projects/protein-metric-auditor/README.md) · [MEMOTE direction audit](projects/memote-direction-auditor/README.md) · [Full index](docs/PROJECT_INDEX.md)

Project records identify the tested failure, verification method and upstream review status.

## Repository guide

| Directory | Use |
| --- | --- |
| [projects](projects/) | Individual manuscripts, proofs, benchmarks and audit packets |
| [docs](docs/) | Full index, reproduction notes, reviewer guidance and research history |
| [scripts](scripts/) | Reproduction entry points for the phosphorylation study |
| [.github/workflows](.github/workflows/) | Hosted verification workflows |

Project documentation distinguishes observational results, mathematical certificates and benchmark comparisons. [AI use and provenance](docs/AI_USE.md) · [Citation metadata](CITATION.cff) · [License](LICENSE)

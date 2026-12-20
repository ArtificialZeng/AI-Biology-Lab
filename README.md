# AI Biology Lab

Research in quantitative developmental biology, computational biology and mathematical biology. Each project records its evidence, assumptions and review status. Maintained by [Shawn Zeng (Zijian Zeng)](https://github.com/ArtificialZeng).

[中文](README.zh-CN.md) · [All projects](docs/PROJECT_INDEX.md) · [Reproduction](docs/REPRODUCIBILITY.md) · [Reviewer guide](docs/VALIDATION.md)

## Codex and Antigravity research atlas

[All 36 topics, ranked](projects/biology-evidence-atlas/ENGLISH.md) · [中文成果表](projects/biology-evidence-atlas/README.md) · [Reproduction](projects/biology-evidence-atlas/REPRODUCTION.md)

The five highest-ranked findings in the December 19–20, 2026 analysis appear below. Grades describe the strength of evidence within this series. New results cover [maize alignment bias](projects/biology-evidence-atlas/studies/maize-end.md) and [chloroplast RNA editing](projects/biology-evidence-atlas/studies/rps14.md). The [RNA control panel](projects/biology-evidence-atlas/studies/audit-rfam.md) and [clpP follow-up](projects/biology-evidence-atlas/studies/clpp.md) include failed checks and sensitivity analyses.

| Rank | Topic | Finding | Grade |
| ---: | --- | --- | --- |
| 1 | [Stimulus allocation and choice history](projects/biology-evidence-atlas/studies/allocation.md) | In 17,677 matched groups the choice slope changed from +0.670 to −0.146 after standardizing allocation opportunities. | B+ |
| 2 | [Random hold requirements and waiting](projects/biology-evidence-atlas/studies/waiting.md) | A longer required hold predicted less long waiting on the next trial. The effect recurred in a further 71 mice. | B+ |
| 3 | [Small wheel movements before the stimulus](projects/biology-evidence-atlas/studies/quiet.md) | A directional association in 178 mice yielded only a 0.07% relative reduction in prediction error. | B+ |
| 4 | [Wheel reversal and choice repetition](projects/biology-evidence-atlas/studies/reward.md) | Movement and choice diverged within related tasks. A joint test in a different task failed. | B+ |
| 5 | [Depth and embryo volume estimates](projects/biology-evidence-atlas/studies/embryo.md) | Two imaging datasets show how embryo orientation affects apparent compensation across divisions. | B |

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

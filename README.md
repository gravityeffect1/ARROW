# ARROW
### Automated RNA Reconstruction and Reliability-Oriented Workflow

**Thermodynamic RNA secondary-structure benchmarking · Ensemble uncertainty · Reproducible scientific software**

ARROW compares three RNA secondary-structure estimators under an identical reference-based evaluation protocol and investigates whether thermodynamic ensemble diversity is informative about reconstruction accuracy. The framework integrates ViennaRNA with a modular Python evaluation engine, explicit dataset filtering, paired estimator comparisons and organism-cluster bootstrap analysis.

## Results at a glance

**2,393 RNA records · 4 RNA families · 7,179 predictions · ViennaRNA 2.8.0**

| Estimator | Macro F1 | Micro F1 | Pooled precision | Pooled recall |
|:--|--:|--:|--:|--:|
| Minimum free energy (MFE) | 0.6191 | 0.6152 | 0.5827 | 0.6516 |
| Centroid | 0.6286 | **0.6362** | **0.6385** | 0.6339 |
| Maximum expected accuracy (MEA) | **0.6293** | 0.6309 | 0.6078 | **0.6559** |

Centroid estimation improved pooled base-pair F1 by **0.0210** relative to MFE and reduced false-positive pairs from **42,848 to 32,959 (23.1%)**. MEA achieved the highest mean per-record F1. Normalised ensemble diversity was negatively associated with MFE reconstruction accuracy in all four RNA families (Spearman ρ = −0.227 to −0.519).

![Comparative structural accuracy](figures/fig2_accuracy.png)

## Research question

RNA secondary-structure prediction is an inference problem over a thermodynamic ensemble: the structure of minimum predicted free energy is not necessarily the structure with the greatest agreement to a biological reference. ARROW examines two related questions:

1. How do minimum-energy, ensemble-representative and expected-accuracy estimators differ in exact base-pair reconstruction across RNA families?
2. Does normalised thermodynamic ensemble diversity track reconstruction error within individual families?

ARROW benchmarks established folding algorithms; it does not propose a new thermodynamic folding algorithm or train a machine-learning predictor.

## Dataset and protocol

The input is the [MultiMolecule distribution of ArchiveII](https://huggingface.co/datasets/multimolecule/archiveii), containing 3,975 records. Four selected families, canonical A/C/G/U sequences, a maximum length of 512 nt and balanced nested dot-bracket reference notation define the benchmark. Exact sequence–reference–family triples are deduplicated. The exclusions are mutually exclusive first-failure reasons: 753 outside selected families, 417 unsupported reference notations, 402 duplicate triples, and 10 above the length limit.

| RNA family | Retained records | MFE F1 | Centroid F1 | MEA F1 |
|:--|--:|--:|--:|--:|
| 5S rRNA | 1,149 | 0.6084 | 0.6285 | **0.6300** |
| SRP RNA | 717 | 0.5962 | 0.5966 | **0.5982** |
| tRNA | 493 | **0.6806** | 0.6765 | 0.6748 |
| RNase P RNA | 34 | 0.5714 | **0.6148** | 0.6017 |

Family F1 values are means across individual records. Each estimator is evaluated on the same sequences and references.

![Benchmark workflow](figures/fig1_workflow.png)

### Estimation and evaluation

- **MFE:** select the structure minimising predicted Gibbs free energy.
- **Centroid:** minimise expected base-pair distance under the thermodynamic ensemble.
- **MEA:** maximise expected accuracy of paired and unpaired nucleotides, with γ = 1.
- **Evaluation:** represent each reference and prediction as a set of nucleotide-index pairs; score exact matches without positional tolerance. Structural F1 = 2TP / (2TP + FP + FN); base-pair distance = FP + FN. Undefined ratios are missing rather than artificially perfect. Macro F1 averages defined record-level F1; micro F1 pools base-pair counts.
- **Uncertainty:** calculate ViennaRNA mean ensemble base-pair distance divided by sequence length; compare it with MFE F1 using within-family Spearman correlation. Paired F1 differences and family-level accuracy intervals use 4,000 organism-proxy cluster bootstrap draws; correlation intervals use 2,000 draws. Seed: 20261201.

## Paired estimator trade-offs

![Paired differences relative to MFE](figures/fig3_paired.png)

For 5S rRNA, centroid and MEA increased mean F1 by 0.0201 and 0.0216, respectively. Their descriptive cluster-bootstrap intervals exclude zero. The corresponding intervals for SRP RNA and tRNA include zero. RNase P shows the largest centroid gain (+0.0433), but its restricted 34-record subset warrants caution. The pooled centroid gain reflects fewer false positives at a modest recall cost; it is not uniform superiority across families.

## Ensemble uncertainty and reconstruction reliability

![Ensemble diversity and MFE accuracy](figures/fig4_uncertainty.png)

| RNA family | Spearman ρ (diversity vs MFE F1) | 95% cluster-bootstrap interval |
|:--|--:|--:|
| 5S rRNA | −0.485 | [−0.538, −0.427] |
| SRP RNA | −0.495 | [−0.565, −0.422] |
| tRNA | −0.227 | [−0.321, −0.137] |
| RNase P RNA | −0.519 | [−0.759, −0.191] |

The consistent inverse association supports ensemble diversity as a candidate intrinsic reliability indicator in the evaluated dataset. This is a descriptive association, not a calibrated or independently validated error predictor. The organism clusters are inferred from record identifiers and do not account for homology across organisms or all shared ancestry. The analysis does not adjust for sequence length or GC content beyond normalising diversity by length. Reference filters also restrict the biological scope, particularly for RNase P and pseudoknotted structures.

## Reproduce the experiment

Python 3.11 is recommended. Run from the repository root:

```bash
python -m pip install -e ".[dev]"
python -m pytest -q
arrowrna examples/toy.tsv --out results/demo
python -m pip install -r requirements-benchmark.txt
python scripts/download_archiveii.py
python scripts/run_archiveii.py
python scripts/plot_archiveii.py
python figures_src/make_all.py
```

The evaluation core has eight unit tests. The synthetic CLI example is a software fixture, not a biological result. The biological benchmark uses ViennaRNA 2.8.0. Figure library versions are specified in `figures_src/requirements.txt`; the dataset client and tqdm were not version-pinned in the original run. The acquisition script verifies the exact CSV SHA-256 against the saved manifest and refuses a changed snapshot by default; the original upstream revision was not captured. Use `--revision` to specify a verified upstream commit when known. A changed input is a new benchmark, not an exact reproduction.

## Repository structure

```text
src/arrowrna/          exact pair metrics, table evaluator and CLI
tests/                 unit tests
scripts/               data acquisition, ViennaRNA benchmark, summary plots
figures_src/           publication-quality figure code and cluster bootstrap
figures/               rendered PNG/SVG/PDF figures and plotted statistics
results/archiveii/     public aggregate results and input manifest
data/                  dataset acquisition notes (raw data excluded)
examples/              synthetic CLI fixture
.github/workflows/     automated core tests
```

The original per-record tables (`predictions.csv`, `exclusions.csv`, `paired_differences.csv`) are generated locally. Aggregate tables and plotted statistics are committed; the raw dataset and per-record tables containing reference structures or identifiers are not redistributed. The upstream dataset card lists AGPL-3.0; consult its terms for redistribution. [Input provenance](results/archiveii/manifest.json) · [Overall results](results/archiveii/overall_summary.csv) · [Family metrics](results/archiveii/family_summary.csv) · [Paired statistics](figures/stats/fig3_paired.csv) · [Uncertainty statistics](figures/stats/fig4_uncertainty.csv).

## References

- Lorenz et al. ViennaRNA Package 2.0. *Algorithms for Molecular Biology* (2011). [DOI: 10.1186/1748-7188-6-26](https://doi.org/10.1186/1748-7188-6-26).
- Reuter & Mathews. RNAstructure: software for RNA secondary structure prediction and analysis. *BMC Bioinformatics* (2010). [DOI: 10.1186/1471-2105-11-129](https://doi.org/10.1186/1471-2105-11-129).
- [How to Benchmark RNA Secondary Structure Prediction Accuracy](https://pmc.ncbi.nlm.nih.gov/articles/PMC7202366/).
- [ArchiveII dataset card and attribution](https://huggingface.co/datasets/multimolecule/archiveii).

ARROW 2.0 is a structural-bioinformatics rewrite of the historical ARROW prototype; the evaluation package retains version 0.1.0. Research software, not a clinical or therapeutic design tool.

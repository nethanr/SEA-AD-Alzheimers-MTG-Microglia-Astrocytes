# Alzheimer's Risk Gene Expression in Microglia and Astrocytes

Single-nucleus RNA-seq analysis of 84 donors from the Seattle Alzheimer's Disease Brain Cell Atlas (SEA-AD), asking whether the expression of known Alzheimer's risk genes in glial cells of the middle temporal gyrus tracks disease severity.

**Short answer: it doesn't.** Risk genes are expressed far more strongly in microglia than astrocytes, and a handful shift individually with severity — but as a set they predict severity no better than random genes matched for expression level.

---

## Key findings

1. **Microglia carry the genetic risk signal.** 69 of 88 risk genes passed the detection filter in microglia versus 60 of 88 in astrocytes, and per-donor risk-gene scores were significantly higher in microglia (paired Wilcoxon signed-rank).

2. **A few individual genes track severity.** `GRN`, `ABCA7`, `CTSH`, `BIN1` and `PTK2B` were significantly associated with CPS in microglia (padj ≤ 0.1); 13 risk genes were significant in astrocytes.

3. **The set as a whole does not.** Donor risk-gene score showed essentially zero correlation with severity (microglia ρ = −0.05, p = 0.63; astrocytes ρ = 0.02, p = 0.86). An elastic net trained on risk-gene expression reached R² = 0.12 — but 44% of matched random gene sets did as well or better in microglia, and 20% in astrocytes.

4. **Astrocytes are the more transcriptionally responsive cell type.** 6.8% of tested astrocyte genes were severity-associated versus 2.2% in microglia — roughly three times as many — even though astrocytes express the risk genes less.

The combination matters: the cell type that carries the genetic risk is not the cell type whose transcriptome moves most with disease progression. Several risk genes also move in **opposite directions** with severity (`ABCA7`, `GRN`, `CTSH` up; `BIN1`, `FERMT2`, `COX7C` down), which is why collapsing them into a single score destroys the signal. Risk genes may shape disease *onset* without sustaining or amplifying its *progression*.

---

## Background

Alzheimer's disease is characterized by neuritic plaques — extracellular deposits of the insoluble 42-amino-acid amyloid-β fragment of APP — and neurofibrillary tangles of hyperphosphorylated tau, concentrated in the medial temporal lobe and neocortical structures.

Two glial types are implicated. Astrocytes are a major site of ApoE synthesis, and some *APOE* alleles increase Aβ accumulation, driving senile plaques and cerebral amyloid angiopathy. Microglia may contribute to Aβ accumulation and reduced tau degradation by disrupting IRS-1 and intracellular insulin signaling.

Bellenguez et al. (2022) found that among brain cell types, only microglia showed a significant association with risk-locus gene expression. This analysis asks a follow-up question: granting that microglia carry the risk signal, does that signal scale with how far the disease has actually progressed in a given donor?

---

## Data

All data is open-access, downloaded from the SEA-AD AWS Open Data bucket. **None of it is committed to this repository** — see [`data/README.md`](data/README.md) for retrieval instructions.

| Source | Shape | Size |
|---|---|---|
| Microglia / immune nuclei (10 regions) | 240,651 nuclei × 36,601 genes | 3 GB |
| Astrocyte nuclei (10 regions) | 511,124 nuclei × 36,601 genes | 9 GB |
| Donor metadata | 84 donors × 66 factors | — |
| Continuous Pseudoprogression Score (CPS) | 84 donors | — |

CPS is a continuous per-donor measure of Alzheimer's severity, used here as the response variable throughout rather than a binary case/control label.

**Risk gene set.** Supplementary Table 5 of Bellenguez et al. (2022) lists 84 lead variants across 75 loci. For each variant I took the nearest gene, and for previously known loci also included the established gene name for that locus, since the two sometimes differ (e.g. `EED` vs `PICALM`). After dropping labels that are not single genes (the IGH cluster, HLA, MS4A), 88 candidate genes remained — all present in the SEA-AD annotation.

---

## Pipeline

### 1. Subsetting and annotation
Both datasets subset to the **middle temporal gyrus**; the immune dataset further restricted to microglia. Donor metadata and CPS attached to every nucleus.

Post-filter the cell types are unbalanced: ~65k astrocyte nuclei versus ~36k microglia nuclei, with a median of 668 astrocyte nuclei per donor against 376 for microglia.

**Detection filter:** genes retained if they had at least 1 UMI in ≥5% of nuclei, applied per cell type. This left 69/88 risk genes in microglia and 60/88 in astrocytes (union: 73) — the first indication that these genes are more actively expressed in microglia.

### 2. Cell-type comparison
Each nucleus scored for the risk-gene set against background genes matched for expression level. Scores averaged within donor so every donor contributes once, then microglia and astrocyte averages compared with a **paired Wilcoxon signed-rank test**.

### 3. Differential expression against severity
Raw counts summed per donor within each cell type (**pseudobulk**) — nuclei from one donor are not independent samples. This yields 84 independent samples per cell type.

**Gene filter:** ≥10 total pseudobulk counts across all 84 donors, for statistical power. Microglia: 36,601 → 28,384 genes. Astrocytes: 36,601 → 31,289 genes.

**PyDESeq2** fits a negative binomial GLM per gene with a Wald test, modeling expression against continuous CPS and adjusting for age and sex.

### 4. Enrichment testing
**Fisher's exact test** asks whether risk genes are over-represented among severity-associated genes. Because Fisher's depends on where the padj cutoff falls, a cutoff-free **Mann–Whitney U** test compares the full p-value distribution of risk genes against all other genes.

**Spearman correlation** between each donor's risk-gene score and their CPS tests whether the set shifts coherently with severity.

### 5. Predictive modeling
**Elastic net regression** (scikit-learn) predicting donor CPS from pseudobulk log-CPM of expressed risk genes. Elastic net suits this problem because the number of predictors is close to the number of donors (84) and the genes are correlated with one another — it shrinks weak predictors toward zero while keeping the useful ones.

Evaluated with **5-fold cross-validation repeated 5 times**, so every donor's CPS is predicted by a model that never saw that donor.

**The control is the point of the analysis.** The identical procedure runs on **100 random sets of non-risk genes**, each matched to the risk set for size and expression level. The empirical p-value is the fraction of random sets predicting CPS as well as or better than the risk genes. Without this, R² = 0.12 would look like a modest positive result; with it, the result is a null.

Genes selected in ≥80% of cross-validation fits are reported as candidate biomarkers.

---

## Results

### Severity-associated genes

| | Microglia | Astrocytes |
|---|---|---|
| Genes tested | 28,384 | 31,289 |
| Significant (BH FDR 0.1) | 634 (2.2%) | 2,137 (6.8%) |
| — positively associated | 359 | 1,113 |
| — negatively associated | 275 | 1,024 |
| Risk genes among significant | 5 | 13 |

### Enrichment

| Test | Microglia | Astrocytes |
|---|---|---|
| Fisher's: risk genes significant | 5 of 78 (2.9 expected) | 13 of 76 (7.7 expected) |
| Odds ratio | 1.76 | 1.82 |
| Fisher's p | 0.17 | 0.04 |
| Mann–Whitney U p | 0.24 | 0.19 |

A risk gene is about 1.8× as likely as a random gene to change with severity — but this is non-significant in microglia and only borderline in astrocytes, and the cutoff-free Mann–Whitney test clears it in both. The apparent enrichment does not hold up.

### Risk-gene score vs severity

| | ρ | p |
|---|---|---|
| Microglia | −0.05 | 0.63 |
| Astrocytes | 0.02 | 0.86 |

### Elastic net prediction

| | Microglia | Astrocytes |
|---|---|---|
| Genes in model | 69 | 60 |
| R² (cross-validated) | 0.12 | 0.12 |
| Spearman (predicted vs true) | ~0.4 | ~0.4 |
| Random sets performing ≥ risk genes | 44% | 20% |

Predictions compress into a narrow band around 0.4–0.7 rather than following the diagonal. There is a slight upward trend — the model ranks donors roughly in the right order (Spearman ~0.4) while failing to estimate *how* severe any given donor is (R² = 0.12). And risk-gene expression carries no more severity information than any comparably expressed gene set does. Astrocytes sit toward the upper end of their null distribution not because risk genes perform better there, but because the random astrocyte sets perform worse.

---

## Limitations

- **Single region.** MTG only. Severity-linked expression may behave differently in the entorhinal cortex or elsewhere.
- **Two cell types.** Oligodendrocytes are also implicated in Alzheimer's and are not examined here.
- **n = 84 donors.** Small for a predictive model with ~60–70 correlated predictors, even with repeated cross-validation. A true null and an underpowered model are hard to separate at this sample size.
- **Nearest-gene assignment.** Mapping GWAS lead variants to genes by proximity is a heuristic; the causal gene at a locus is not always the nearest one.
- **Cell-type imbalance.** Roughly 1.8× more astrocyte nuclei than microglia per donor, which affects pseudobulk precision asymmetrically between the two.

### Future work
Repeat in the entorhinal cortex and other affected cortical regions; extend to oligodendrocytes; test whether severity-associated genes outside the risk set form a coherent progression signature.

---

## Repository structure

```
.
├── data/
│   └── README.md              # retrieval instructions — data is not committed
├── notebooks/
│   ├── 01_subset_mtg.ipynb    # subsetting, metadata join, detection filter
│   ├── 02_celltype_score.ipynb# risk score + paired Wilcoxon
│   ├── 03_pseudobulk_de.ipynb # pseudobulk + PyDESeq2 against CPS
│   ├── 04_enrichment.ipynb    # Fisher's, Mann-Whitney, Spearman
│   └── 05_elastic_net.ipynb   # elastic net + 100 matched null sets
├── src/
├── results/
│   └── figures/
└── requirements.txt
```

## Setup

```bash
git clone https://github.com/<USERNAME>/<REPO>.git
cd <REPO>
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
```

Then follow [`data/README.md`](data/README.md) to download the SEA-AD files, and run the notebooks in numbered order.

Core dependencies: `scanpy`, `anndata`, `pydeseq2`, `scikit-learn`, `scipy`, `pandas`, `numpy`, `matplotlib`, `seaborn`.

---

## References

Bellenguez, C., Küçükali, F., Jansen, I. E., et al. (2022). New insights into the genetic etiology of Alzheimer's disease and related dementias. *Nature Genetics, 54*(4), 412–436. https://doi.org/10.1038/s41588-022-01024-z

Breijyeh, Z., & Karaman, R. (2020). Comprehensive review on Alzheimer's disease: Causes and treatment. *Molecules, 25*(24), 5789. https://doi.org/10.3390/molecules25245789

Gabitto, M. I., Travaglini, K. J., Rachleff, V. M., et al. (2024). Integrated multimodal cell atlas of Alzheimer's disease. *Nature Neuroscience, 27*, 2366–2383. https://doi.org/10.1038/s41593-024-01774-5

Love, M. I., Huber, W., & Anders, S. (2014). Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology, 15*, 550. https://doi.org/10.1186/s13059-014-0550-8

Muzellec, B., Teleńczuk, M., Cabeli, V., & Andreux, M. (2023). PyDESeq2: A Python package for bulk RNA-seq differential expression analysis. *Bioinformatics, 39*(9), btad547. https://doi.org/10.1093/bioinformatics/btad547

Pedregosa, F., Varoquaux, G., Gramfort, A., et al. (2011). Scikit-learn: Machine learning in Python. *Journal of Machine Learning Research, 12*, 2825–2830.

Travaglini, K. J., Gabitto, M. I., Ding, Y., et al. (2026). Multiregional single-cell profiling reveals shared and specialized cellular vulnerability in Alzheimer's disease. *bioRxiv*. https://doi.org/10.64898/2026.07.01.734821

**Data citation.** Allen Institute for Brain Science (2026). *Seattle Alzheimer's Disease Brain Cell Atlas (SEA-AD): Multiregion dataset* [Data set]. https://portal.brain-map.org/explore/seattle-alzheimers-disease

---

## License

Code in this repository is released under the MIT License. SEA-AD data is subject to the Allen Institute's own terms of use and is not redistributed here.

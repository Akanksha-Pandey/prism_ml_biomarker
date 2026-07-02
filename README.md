# What genomic features inform AZ-628 sensitivity?

**A feature-discovery pipeline on DepMap/PRISM that separates real drug-response biomarkers from tissue-of-origin proxies — and validates the approach across three drugs.**

---

## The 60-second version

AZ-628 is a RAF inhibitor. Across ~700 cancer cell lines, some respond and most don't. This project asks **which genomic features inform that response**, and — the part that makes it more than a Kaggle exercise — **which of those features are genuine biology versus artifacts of which tissue happens to respond.**

1. **Assemble & screen.** Pull expression, mutation, and lineage features from DepMap 24Q4; screen each against AZ-628 AUC on training data only. (NB01)
2. **Understand the signal before modelling.** A thorough EDA shows response is organised by tissue — **melanoma is the most sensitive lineage (median AUC 0.66 vs 0.88 overall)** — and that the top sensitivity-correlated genes are a mix of MAPK-pathway output (SPRY4, ETV4) and melanocyte-identity markers (SOX10, TYR, MLANA). (NB02)
3. **Positive control passes.** BRAF-mutant lines are markedly more sensitive (**Cohen's d = −1.5, p = 1.5×10⁻⁹**), confirming the readout is trustworthy. BRAF is a *check*, not the goal.
4. **Model & confirm real signal.** A spread of regressors, compared by repeated CV; the signal clears a permutation null and is largely linear (ElasticNet leads, R² ≈ 0.33 CV). Random forest is kept for clean interpretability. (NB03)
5. **The headline result — deconfound lineage.** The model's top features are MAPK-output genes (ETV4, DUSP6, SPRY4). Removing *all* tissue-of-origin signal, **these retain ~72–75% of their association with sensitivity — while melanocyte markers collapse to near-zero.** The multivariate model already demotes the tissue proxies on its own (they fall to importance ranks ~150–230). (NB04)
6. **It generalizes.** The identical pipeline, with no per-drug tuning, recovers **BRAF for a second RAF inhibitor (Dabrafenib) and TP53 for an MDM2 inhibitor (Idasanutlin)** — biomarker recovery across mechanisms it never saw during design. (NB05)

**The point:** naive feature importance would have called melanocyte markers "biomarkers." Deconfounding lineage is what turns a ranked list into a claim that would survive peer review — *here are the features that inform sensitivity independent of tissue, and here is how we know the rest are proxies.*

---

## Key figures

| | |
|---|---|
| **Response is organised by tissue** — melanoma separates from every other lineage | `notebooks/figures/02_response_by_lineage.png` |
| **The central tension** — top genes mix MAPK output with melanocyte identity | `notebooks/figures/02_top_expression.png` |
| **Deconfounding (EDA preview)** — melanocyte markers lose ~90% of signal controlling for melanoma | `notebooks/figures/02_deconfounding.png` |
| **Deconfounding (full)** — MAPK output survives removing *all* lineage; proxies collapse | `notebooks/figures/04_lineage_deconfounding.png` |
| **The model already knew** — it demotes tissue proxies vs their univariate rank | `notebooks/figures/04_implicit_deconfounding.png` |
| **Mechanism recovery** — flag vs pathway, all three drugs recover in the top 3 | `notebooks/figures/05_mechanism_recovery.png` |
| **Per-drug importances** — the mechanism surfaces in every drug's top features | `notebooks/figures/05_per_drug_importance.png` |
| **Generalization** — held-out R² with bootstrap CI + flag recovery | `notebooks/figures/05_multi_drug.png` |

---

## Pipeline

```
notebooks/
  01_data_preparation.ipynb        Assemble & screen multi-omic features; BRAF positive control
  02_exploratory_analysis.ipynb    EDA: response landscape, lineage structure, the confound
  03_model_selection_and_tuning.ipynb   Model comparison, permutation test, nested CV
  04_model_interpretation.ipynb    Consensus importance + full-lineage deconfounding  ← headline
  05_multi_drug_validation.ipynb   Generalization to Dabrafenib & Idasanutlin
```

Run them in order. Each notebook is committed with its outputs executed. `PROJECT_OBJECTIVE.md` states the framing in full, and `ANALYSIS_REPORT.md` is the full written findings report.

## Data

DepMap 24Q4 expression, mutation (damaging + hotspot), and copy-number matrices, plus PRISM Repurposing secondary-screen AUC. Place the DepMap CSVs under `data/` (see `data/README` for the exact filenames). Copy-number screening is wired up and runs automatically if `OmicsCNGene.csv` is present.

## Reproducing

```bash
pip install -r requirements.txt          # pinned; needs scikit-learn >= 1.4
jupyter lab                               # run notebooks/ in order 01 -> 05
```

Every figure and statistic in this repository is computed from the real data; nothing is hand-entered or simulated.

## Method notes

- **Train/test split precedes all feature selection** — the test set never influences the screen.
- **Mutations combine damaging + hotspot** (OR), so gain-of-function hotspots like BRAF V600E are retained.
- **Expression screen** uses an FDR cutoff plus an effect-size floor rather than a fixed gene count.
- **Deconfounding** uses OLS residualization against the full lineage design; a feature must track sensitivity *within* tissue to survive.
- **Multi-drug validation** reports a permutation p-value (200 shuffles) and a bootstrap 95% CI on held-out R².

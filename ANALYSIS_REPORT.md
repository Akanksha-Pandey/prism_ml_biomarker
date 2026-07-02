---
output:
  pdf_document: default
  html_document: default
---
# AZ-628 Sensitivity Analysis: Genomic Features that Inform Drug Response, Separated from Tissue-of-Origin Proxies

A machine-learning feature-discovery study on 706 cancer cell lines, asking which genomic features inform sensitivity to the RAF inhibitor AZ-628 — and, critically, which of those features are genuine mechanism-linked biology rather than artifacts of which tissue happens to respond.

- **Drug:** AZ-628 (small-molecule RAF/pan-RAF inhibitor)
- **Lines:** 706 with complete multi-omic data → 494 train / 212 test
- **Data:** DepMap 24Q4 (expression, mutation, lineage) + PRISM Repurposing secondary-screen AUC
- **Positive control:** BRAF mutation, the textbook RAF-inhibitor biomarker — used as a *check*, never as the endpoint

---

## Background

AZ-628 is a RAF inhibitor. Across a large panel of cancer cell lines, a minority respond strongly and most do not. The obvious machine-learning task — "predict AZ-628 sensitivity from genomics" — has a known and uninteresting answer (BRAF V600E) and a low accuracy ceiling. The question worth asking is different: **which genomic features inform AZ-628 sensitivity, and which of them are real biology versus proxies for the responsive tissue?**

This distinction matters because sensitivity is confounded with tissue of origin. Melanoma is both the most BRAF-mutant and the most RAF-inhibitor-sensitive cancer type, so any gene that simply marks "this cell line is a melanoma" will correlate with sensitivity — without informing anything about drug mechanism. A naive feature-importance ranking cannot tell a mechanism-linked biomarker apart from a melanocyte-identity marker. Separating the two is the analytical contribution of this project, and BRAF is used only to confirm that the sensitivity readout is trustworthy in the first place.

**Analysis scope:**
1. **Data assembly & screening:** Load DepMap expression, mutation, and lineage; screen each feature against AZ-628 AUC on training data only; confirm the BRAF positive control. *(NB01)*
2. **Exploratory analysis:** Characterise the response distribution, its tissue structure, effect sizes, and the correlation landscape — surfacing the confound explicitly before any modelling. *(NB02)*
3. **Model selection:** Compare regressors by cross-validation, test the signal against a permutation null, and decide linear-vs-nonlinear. *(NB03)*
4. **Interpretation & deconfounding:** Rank features by consensus importance, then residualise out all tissue-of-origin signal to separate real biomarkers from proxies. *(NB04)*
5. **Generalization:** Run the identical pipeline, untuned, on two additional drugs to test whether it recovers known mechanisms across drugs it was not built around. *(NB05)*

---

## Key Findings

Results from the **feature-discovery pipeline** (screen → random-forest model → consensus importance → full-lineage deconfounding), AZ-628, N = 706 lines:

| Rank | Feature | Type | Consensus rank | Signal retained after removing all lineage | Interpretation |
|------|---------|------|----------------|--------------------------------------------|----------------|
| 1 | **ETV4** | MAPK output | 1 | 71% | genuine, mechanism-linked |
| 2 | **DUSP6** | MAPK output | 2 | 72% | genuine, mechanism-linked |
| 3 | **SPRY4** | MAPK output | 3 | 75% | genuine, mechanism-linked |
| — | SOX10, TYR, MLANA … | melanocyte identity | ~150–230 | ~8% (median) | tissue-of-origin proxy |

**Biological interpretation:** The three top features are transcriptional readouts of active RAF→MEK→ERK signalling — exactly the pathway AZ-628 inhibits. They retain ~72% of their association with sensitivity even after *every* tissue-of-origin effect is removed, the signature of biomarkers that would generalise to a BRAF-mutant tumour of a different lineage. The melanocyte-identity genes, which look equally strong in a naive univariate ranking, collapse to a median 8% — they marked melanoma, and melanoma is the responsive lineage. The multivariate model already demotes these proxies to importance ranks ~150–230 on its own, implicitly performing the deconfounding that the explicit test confirms.

**Positive control:** BRAF-mutant lines are markedly more sensitive than wild-type (median AUC 0.690 vs 0.881; Mann–Whitney p = 1.5×10⁻⁹; Cohen's d = −1.47; rank-biserial = 0.569). The readout is trustworthy. BRAF sits mid-pack in the multivariate model not because it is unimportant but because the continuous MAPK-output genes already encode its downstream effect.

**Generalization:** Run unchanged on two more drugs, the pipeline recovers each one's known mechanism in the **top three features** — BRAF for a second RAF inhibitor (Dabrafenib, rank 3) and the p53 program for an MDM2 inhibitor (Idasanutlin, TP53 rank 1, with 9 of the top 12 features being core p53 targets). Every real cross-validated R² lies outside its 200-shuffle permutation null (p = 0.005).

---

## Analytical Approach

My general approach was to first pin down the question. This is not a prediction competition — single-drug, single-omics-layer sensitivity prediction has a low accuracy ceiling, and the "best" biomarker (BRAF V600E) is already known. The valuable question is feature discovery under confounding: which features inform sensitivity, and which merely track the responsive tissue. I therefore built the pipeline around a thorough exploratory stage that surfaces the tissue confound explicitly, and an interpretation stage whose headline is a deconfounding test, not an accuracy number. BRAF is used throughout as a positive control — a check that the readout is real — rather than as the thing to be predicted.

For the model, I compared a spread of linear and non-linear regressors by repeated cross-validation and confirmed the signal against a shuffled-label permutation null. The signal turned out to be largely linear (ElasticNet leads), but I retained a random forest as the interpretation model because it gives clean per-feature importances and transfers to other drugs without re-tuning. Feature screening is done on the training split only, before any model sees the data, so the held-out set never influences selection.

### Notebook 1: Data preparation and screening

I assembled a multi-omic feature matrix from DepMap 24Q4 and screened each feature against AZ-628 AUC on the training split only.

**Key observations:**
- 706 cell lines have complete expression, mutation, and PRISM AUC data; split 70/30 (494 train / 212 test), stratified by lineage
- Mutations combine the damaging and hotspot matrices with an OR, so gain-of-function hotspots such as BRAF V600E are retained rather than filtered as "non-damaging"
- Expression screened by Benjamini–Hochberg FDR q < 0.05 *and* an effect-size floor |r| ≥ 0.20 — the floor, not an arbitrary top-N cap, is the operative control; mutation by Mann–Whitney p ≤ 0.05 with ≥ 5 mutated lines; lineage dummies for lineages with ≥ 10 lines
- Final matrix: 326 expression + 106 mutation + 17 lineage = 449 features
- BRAF positive control confirmed at this stage before any modelling: mutant lines clearly more sensitive
- All thresholds are constants at the top of the notebook (`FDR_Q`, `R_FLOOR`, `MIN_MUTATED`, `MIN_LINEAGE`, `TEST_SIZE`, `SEED`), so the whole screen is reproducible and tunable from one place

### Notebook 2: Exploratory analysis

Before modelling, I characterised the response and its structure to understand what the eventual model would be learning from — and to surface the tissue confound explicitly.

**Key observations:**
- AZ-628 AUC has a median of 0.876 (range 0.446–1.000); most lines are insensitive, a minority respond strongly
- Response is strongly organised by tissue: **Skin (melanoma) is the standout sensitive lineage at median AUC 0.665**, followed by Soft Tissue (0.795) and Myeloid (0.813); Kidney is least sensitive (0.989)
- The positive control is decisive: BRAF-mutant vs wild-type median AUC 0.690 vs 0.881, Mann–Whitney p = 1.5×10⁻⁹, Cohen's d = −1.47, rank-biserial = 0.569 (n = 41 mutant, 453 wild-type)
- **74% of BRAF-mutant lines are melanoma** — the co-occurrence that seeds the confound between drug mechanism and tissue of origin
- Signal lives overwhelmingly in expression: median |r with AUC| is 0.236 for expression, 0.092 for mutation, 0.046 for lineage
- The strongest expression correlates split into two biologically distinct groups that are indistinguishable univariately: MAPK-pathway output (SPRY4, ETV4, DUSP6) and melanocyte identity (SOX10, TYR, MLANA, DCT)
- A preview deconfounding (controlling for a single melanoma indicator) already shows the melanocyte markers losing ~90% of their signal while the MAPK genes largely survive — the full version is deferred to NB04

![Figure 1](notebooks/figures/02_response_by_lineage.png)
**Figure 1.** AZ-628 sensitivity by lineage (n ≥ 10 lines). Melanoma (Skin) separates from every other tissue as the most sensitive lineage. Lower AUC = more sensitive.

![Figure 2](notebooks/figures/02_braf_control.png)
**Figure 2.** Positive control. BRAF-mutant cell lines are markedly more sensitive than wild-type (median AUC 0.690 vs 0.881; Mann–Whitney p = 1.5×10⁻⁹; Cohen's d = −1.47), confirming the sensitivity readout is trustworthy.

![Figure 3](notebooks/figures/02_top_expression.png)
**Figure 3.** The central tension. The strongest expression correlates with sensitivity are a mix of MAPK-pathway output genes (mechanism-linked) and melanocyte-identity markers (tissue proxies), indistinguishable by univariate correlation alone.

### Notebook 3: Model selection and tuning

I compared eight regressors by repeated cross-validation, tested the signal against a permutation null, and decided the linear-vs-nonlinear question before committing to an interpretation model.

**Key observations:**
- ElasticNet leads (CV R² = 0.334, RMSE = 0.083), narrowly ahead of SVR (0.323); tree ensembles trail (RandomForest 0.291, GradientBoosting 0.283); the Dummy baseline is negative (−0.036)
- Every real model beats the dummy and the best clears a shuffled-label permutation null — the signal is real, not overfitting
- The Ridge → ElasticNet gap (0.153 → 0.334) shows that **sparsity (feature selection) matters more than nonlinearity** — the signal is largely linear
- Held-out random-forest R² = 0.192; the modest value is the honest ceiling for single-drug omics prediction and is not the deliverable
- I retained the random forest as the interpretation model — not for peak accuracy, but for clean per-feature importances and clean transfer to other drugs without re-tuning

![Figure 4](notebooks/figures/03_model_comparison.png)
**Figure 4.** Cross-validated performance of eight regressors (RepeatedKFold). ElasticNet and SVR lead; the negative Dummy anchors the null. The linear leader indicates the signal is largely additive.

![Figure 5](notebooks/figures/03_permutation_test.png)
**Figure 5.** Permutation test. The real cross-validated R² lies well outside the distribution of R² from shuffled-label models, confirming the association is not an artifact of overfitting.

### Notebook 4: Interpretation and deconfounding

This is the headline analysis. I ranked features by a consensus of three importance methods, then ran the deconfounding test that separates real biomarkers from tissue proxies.

**Key observations:**
- SHAP, bootstrapped Gini, and permutation importance **agree** on the top features: the MAPK-output genes ETV4, DUSP6, SPRY4 take consensus ranks 1–3
- BRAF sits mid-pack multivariately — not because it is unimportant, but because those continuous pathway-output genes already encode its downstream effect, making the binary flag partly redundant
- **Full-lineage deconfounding** (regress every lineage dummy out of both AUC and each feature): MAPK-output genes retain a median **72%** of their association with sensitivity; melanocyte-identity genes collapse to a median **8%**
- The melanocyte markers' apparent signal was almost entirely "this line is a melanoma"; the MAPK genes track sensitivity *within* tissues, the signature of a generalisable biomarker
- **The model already performs the deconfounding on its own:** genes that look strong univariately (melanocyte markers) fall to consensus ranks ~150–230, while the MAPK-output genes rise to the top three — given the pathway genes, the melanocyte block is redundant
- Feature importance *plus* lineage deconfounding, together, is what turns a ranked list into a defensible biological claim

![Figure 6](notebooks/figures/04_lineage_deconfounding.png)
**Figure 6.** Full-lineage deconfounding. Each gene's association with sensitivity before (light) and after (dark) removing *all* tissue-of-origin signal. MAPK-output genes (blue) retain ~72% of their signal; melanocyte-identity markers (red) collapse toward zero. This is the central result of the project.

![Figure 7](notebooks/figures/04_implicit_deconfounding.png)
**Figure 7.** The model already knows. Univariate rank (how strong a gene looks in isolation) versus the model's consensus-importance rank. The multivariate model demotes the melanocyte markers and promotes the MAPK-output genes — implicitly performing the deconfounding that Figure 6 confirms.

![Figure 8](notebooks/figures/04_shap_beeswarm.png)
**Figure 8.** SHAP summary. Direction and magnitude of each top feature's contribution to predicted sensitivity, confirming the MAPK-output genes as the dominant, mechanism-consistent drivers.

### Notebook 5: Multi-drug generalization

I ran the identical pipeline — same screen, same model, same thresholds, no per-drug tuning — on two additional drugs with known biology, to test whether it recovers the correct mechanism on drugs it was never built around.

**Key observations:**
- Held-out R² with bootstrap 95% CI: AZ-628 0.196 (0.06–0.31), Dabrafenib 0.244 (0.01–0.44), Idasanutlin 0.439 (0.33–0.54); all three clear a 200-shuffle permutation null (p = 0.005)
- **Scoring recovery by the mutation flag alone is misleading:** AZ-628's BRAF flag ranks ~107, which would wrongly read as a failure
- A binary `BRAF_Mut` flag and the continuous MAPK-output genes encode the same information; the model leans on whichever is more informative — for AZ-628 the pathway genes win (ETV4 #1), for Dabrafenib the flag wins (rank 3). **Same mechanism, different feature carrying it**
- Idasanutlin (MDM2 inhibitor, a different mechanism entirely) recovers the p53 program: 9 of its top 12 features are core p53 targets (CDKN1A, MDM2, FDXR, ZMAT3, BAX, DDB2, …), with the TP53 flag at rank 1
- Measured at the level of **mechanism** — flag *or* pathway signature — every drug recovers its known biology in the **top three**, the correct way to score a feature-discovery method

![Figure 9](notebooks/figures/05_mechanism_recovery.png)
**Figure 9.** Mechanism recovery across three drugs. For each drug, the rank of its mutation flag (grey) versus its best pathway-output gene (blue). The mechanism is recovered in the top three every time — through the flag, the pathway, or both. Scoring by the flag alone would have undersold AZ-628.

![Figure 10](notebooks/figures/05_per_drug_importance.png)
**Figure 10.** Per-drug top-12 feature importances, coloured by role (biomarker flag, pathway-output gene, lineage, other). AZ-628 leads with the MAPK triad; Dabrafenib carries the signal on the BRAF flag; Idasanutlin's top features are dominated by the p53 transcriptional program.

![Figure 11](notebooks/figures/05_multi_drug.png)
**Figure 11.** Held-out R² with bootstrap 95% CI (left) and biomarker-flag recovery (right). The wide intervals are the honest reality of single-drug omics prediction; what generalises is the recovery of the correct mechanism, not a high accuracy number.

---

## Limitations

- **No independent replication.** All findings are from the DepMap/PRISM discovery panel; the specific feature ranks would benefit from confirmation in an external cell-line or patient dataset.
- **Prediction accuracy is modest** (~0.3 CV R², wide held-out bootstrap intervals). This is inherent to single-drug, single-omics-layer prediction and is why the project is framed around feature discovery, not predictive performance.
- **Deconfounding is linear.** Full-lineage residualization removes additive tissue effects; a feature whose tissue-confounding is strongly non-linear could partially survive. The convergence of the explicit test with the model's own implicit ranking is reassurance against this, not a proof.
- **Copy-number is not yet included.** The CNA screening step is implemented but the DepMap gene-level copy-number matrix was not present at run time; adding it would complete the multi-omic picture.
- **Mechanism gene sets are fixed a priori.** MAPK-output and p53-target sets are literature-defined (Pratilas 2009; Fischer 2017) and chosen before inspecting the ranks, but the recovery metric is sensitive to their exact membership.
- **AUC is a curve summary**, not a direct potency measure; extremely resistant lines saturate near AUC = 1, compressing the top of the response range.

---

## Reproducibility

```bash
# Create environment (needs scikit-learn >= 1.4; NB04 needs shap)
pip install -r requirements.txt

# Run notebooks sequentially
jupyter lab   # open notebooks/ and run 01 -> 05 in order
```

| Step | Notebook | Description | Time |
|------|----------|-------------|------|
| 1 | `01_data_preparation.ipynb` | Assemble & screen multi-omic features; lineage-stratified split; BRAF positive control | ~1 min |
| 2 | `02_exploratory_analysis.ipynb` | Response distribution, tissue structure, effect sizes, correlation landscape, deconfounding preview | ~1 min |
| 3 | `03_model_selection_and_tuning.ipynb` | Eight-model CV comparison, permutation test, nested-CV + bootstrap RF tuning | ~15 min |
| 4 | `04_model_interpretation.ipynb` | SHAP + Gini + permutation consensus; full-lineage deconfounding | ~3 min |
| 5 | `05_multi_drug_validation.ipynb` | Same pipeline across three drugs; mechanism-recovery; bootstrap CIs | ~15 min |

Every figure and statistic in this report is regenerated by running the notebooks in order; nothing is hand-entered or simulated. Data files (DepMap 24Q4 / PRISM) are not tracked in git — see `data/README.md` for download instructions. See `README.md` for the 60-second version and `PROJECT_OBJECTIVE.md` for the full framing.

**Requirements:** Python ≥ 3.10, scikit-learn ≥ 1.4, pandas, numpy, scipy, matplotlib, joblib, shap, jupyter.

---

## References

1. Corsello SM, Nagari RT, Spangler RD, et al. Discovering the anticancer potential of non-oncology drugs by systematic viability profiling. *Nat Cancer*. 2020;1(2):235–248. doi:10.1038/s43018-019-0018-6

2. Pratilas CA, Taylor BS, Ye Q, et al. (V600E)BRAF is associated with disabled feedback inhibition of RAF–MEK signaling and elevated transcriptional output of the pathway. *Proc Natl Acad Sci USA*. 2009;106(11):4519–4524. doi:10.1073/pnas.0900780106

3. Fischer M. Census and evaluation of p53 target genes. *Oncogene*. 2017;36(28):3943–3956. doi:10.1038/onc.2016.502

4. Lundberg SM, Lee S-I. A unified approach to interpreting model predictions. *Advances in Neural Information Processing Systems (NeurIPS)*. 2017;30:4765–4774. arXiv:1705.07874

5. Breiman L. Random forests. *Machine Learning*. 2001;45(1):5–32. doi:10.1023/A:1010933404324

**Data and software:**
- DepMap 24Q4 release: https://depmap.org/portal/
- PRISM Repurposing resource: https://depmap.org/repurposing
- scikit-learn: https://scikit-learn.org/ · SHAP: https://github.com/shap/shap

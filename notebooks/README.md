# Pipeline notebooks

The AZ-628 feature-discovery pipeline. Run in order; each notebook is committed with its outputs executed.

1. **`01_data_preparation.ipynb`** — Load DepMap 24Q4 expression/mutation/lineage + PRISM AUC; screen features on training data only; 70/30 split stratified by lineage. Saves `../data/processed/{az628_train,az628_test,feature_metadata}.csv`. BRAF positive control checked here.
2. **`02_exploratory_analysis.ipynb`** — EDA: response distribution, response-by-lineage, BRAF effect size, transcriptome correlation landscape, and a deconfounding preview. This is where the central tension (real biology vs tissue proxy) is set up.
3. **`03_model_selection_and_tuning.ipynb`** — Compare regressors by repeated CV; permutation (shuffled-label) test; linear baseline vs trees; nested-CV + bootstrap tuning of the random forest. Saves `../models/best_model_rf.joblib`.
4. **`04_model_interpretation.ipynb`** — SHAP + bootstrapped Gini + permutation consensus importance, then **full-lineage deconfounding** to separate real biomarkers from tissue proxies. The headline analysis.
5. **`05_multi_drug_validation.ipynb`** — Same pipeline, no per-drug tuning, across AZ-628 / Dabrafenib / Idasanutlin. Permutation p-value (200 shuffles) + bootstrap 95% CI on held-out R².

## Design decisions

- **No GSVA pathway features** — no gain in early testing; retained as a documented ablation in NB03.
- **FDR gene screen with an effect-size floor** (BH q<0.05 & |r|>=0.20) rather than a fixed gene count.
- **Mutations combine damaging + hotspot** (OR) so BRAF V600E is retained.
- **Copy-number** screening is wired up as a guarded step; it activates automatically if `../data/OmicsCNGene.csv` is present.
- All thresholds are constants at the top of NB01 (`FDR_Q`, `R_FLOOR`, `MIN_MUTATED`, `COLLINEAR_R`, `MIN_LINEAGE`, `TEST_SIZE`, `SEED`).

## Requirements

See `../requirements.txt` (`scikit-learn >= 1.4`; NB04 needs `shap`).

## Data dependencies

All under `../data/` (DepMap 24Q4 / PRISM):

- `PRISM_Repurposing_Secondary_AUC.csv` (target + `lineage_1`)
- `OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv`
- `OmicsSomaticMutationsMatrixDamaging.csv`, `OmicsSomaticMutationsMatrixHotspot.csv`
- `OmicsCNGene.csv` (optional — activates the copy-number step)

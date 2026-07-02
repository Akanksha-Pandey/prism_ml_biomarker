# Project objective

**Question:** Which genomic features inform sensitivity to AZ-628 (a RAF inhibitor) across cancer cell lines — and can we tell genuinely informative biology apart from tissue-of-origin proxies?

**Approach:** Screen multi-omic DepMap features (expression, mutation, lineage) against AZ-628 AUC, model sensitivity from the assembled feature set, and interpret which features drive the prediction using a consensus of three importance methods, then explicitly test whether the top features are lineage-independent biology or melanoma-lineage confounds.

**The role of BRAF:** BRAF V600E is AZ-628's textbook sensitivity marker. Here it is a **positive control**, not the endpoint. If the pipeline is measuring something real, BRAF-mutant lines should be visibly more sensitive and BRAF should surface as the strongest single mutation on its own — a check that the readout is trustworthy before we ask the actual question. The deliverable is the *set of informative features and the biology they implicate*, with BRAF confirming the method works.

**Why this framing is stronger than "recover BRAF":** Recovering a known answer demonstrates the machinery runs; identifying which features inform sensitivity — and separating real signal (MAPK transcriptional output: ETV4, DUSP6, SPRY4) from tissue proxies (melanocyte markers: SOX10, MLANA, and candidates like PLAT, SH3TC2) — is the scientific contribution. The central tension the analysis resolves: melanoma lines are both BRAF-enriched and transcriptionally distinct, so naive feature importance conflates "predicts sensitivity" with "marks melanoma." Deconfounding lineage is therefore not a footnote but the crux.

## Structure

- **`notebooks/`** is the pipeline: NB01 (data prep) → NB02 (EDA) → NB03 (modelling) → NB04 (interpretation + lineage deconfounding) → NB05 (multi-drug generalization). Run in order.
- `data/processed/` holds the assembled feature matrix and result tables; `models/` holds the trained random forest; `results/` holds exported importance/EDA tables; `src/` holds shared feature/evaluation helpers.

*No figure or statistic in this project is fabricated; every number is computed from the real DepMap 24Q4 / PRISM data under `data/`.*

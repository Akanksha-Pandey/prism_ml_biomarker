"""
Feature engineering utilities for the PRISM ML biomarker pipeline.

Functions for filtering, selecting, and combining multi-omic features
(expression, mutation, lineage, pathway scores) for drug sensitivity prediction.
"""

import pandas as pd
import numpy as np
from scipy import stats
from sklearn.feature_selection import VarianceThreshold


def variance_filter(X, threshold=0.425):
    """Remove low-variance features.

    Genes that are near-constant across cell lines cannot be predictive.

    Parameters
    ----------
    X : pd.DataFrame
        Feature matrix (cell lines x genes).
    threshold : float
        Minimum variance to keep a feature.

    Returns
    -------
    X_filtered : pd.DataFrame
        Filtered feature matrix.
    """
    vt = VarianceThreshold(threshold=threshold)
    vt.fit(X)
    kept = X.columns[vt.get_support()]
    print(f'Variance filter (>{threshold}): {X.shape[1]} -> {len(kept)} features')
    return X[kept]


def compute_gsva_scores(expr_matrix, gene_set_libraries=None, kcdf='Gaussian',
                        min_size=15, max_size=1000, threads=4):
    """Compute GSVA pathway activity scores from expression data.

    Uses Gene Set Variation Analysis (GSVA) to estimate per-sample pathway
    activity from gene expression. GSVA uses kernel density estimation of
    gene-level statistics followed by a KS-like enrichment step, producing
    scores in [-1, 1] centered near 0.

    Parameters
    ----------
    expr_matrix : pd.DataFrame
        Expression matrix (cell lines x genes). Column names should contain
        gene symbols, optionally with Entrez IDs like 'SYMBOL (ENTREZ)'.
    gene_set_libraries : list of str, optional
        Gene set library names for gseapy. Defaults to MSigDB Hallmark,
        KEGG, and Reactome.
    kcdf : str
        Kernel for CDF estimation: 'Gaussian' for log-TPM/microarray,
        'Poisson' for raw counts.
    min_size : int
        Minimum genes in a set to include.
    max_size : int
        Maximum genes in a set to include.
    threads : int
        Number of threads for parallel computation.

    Returns
    -------
    gsva_scores : pd.DataFrame
        Pathway activity scores (cell lines x pathways).
    pathway_metadata : pd.DataFrame
        Metadata for each pathway: library, n_genes, mean/std of scores.
    """
    import gseapy

    if gene_set_libraries is None:
        gene_set_libraries = [
            'MSigDB_Hallmark_2020',
            'KEGG_2021_Human',
            'Reactome_Pathways_2024'
        ]

    # Extract gene symbols from 'SYMBOL (ENTREZ)' format if needed
    gene_symbols = []
    for col in expr_matrix.columns:
        symbol = col.split(' (')[0] if ' (' in col else col
        gene_symbols.append(symbol)

    # Handle duplicate symbols: keep the one with higher variance
    expr_renamed = expr_matrix.copy()
    expr_renamed.columns = gene_symbols

    if expr_renamed.columns.duplicated().any():
        variances = expr_renamed.var()
        keep_idx = variances.groupby(variances.index).idxmax()
        # Since groupby on a non-unique index returns groups, handle differently
        seen = {}
        cols_to_keep = []
        for i, sym in enumerate(gene_symbols):
            var_val = expr_matrix.iloc[:, i].var()
            if sym not in seen or var_val > seen[sym][1]:
                seen[sym] = (i, var_val)
        keep_positions = [v[0] for v in seen.values()]
        expr_renamed = expr_matrix.iloc[:, keep_positions]
        expr_renamed.columns = [gene_symbols[i] for i in keep_positions]
        print(f'Deduplicated gene symbols: {len(gene_symbols)} -> {expr_renamed.shape[1]}')

    # Transpose to genes x samples for GSVA (gseapy expects this orientation)
    expr_t = expr_renamed.T

    # Run GSVA for each library
    all_scores = []
    metadata_rows = []
    library_prefixes = {
        'MSigDB_Hallmark_2020': 'Hallmark',
        'KEGG_2021_Human': 'KEGG',
        'Reactome_Pathways_2024': 'Reactome'
    }

    for lib in gene_set_libraries:
        prefix = library_prefixes.get(lib, lib.split('_')[0])
        print(f'  Running GSVA on {lib}...')

        try:
            result = gseapy.gsva(
                data=expr_t,
                gene_sets=lib,
                kcdf=kcdf,
                min_size=min_size,
                max_size=max_size,
                threads=threads,
                verbose=False
            )

            # Extract scores from result
            scores_df = result.res2d.copy()
            scores_df['ES'] = pd.to_numeric(scores_df['ES'])

            # Pivot to samples x pathways
            pivot = scores_df.pivot(index='Name', columns='Term', values='ES')

            # Add library prefix to pathway names
            pivot.columns = [f'{prefix}_{col}' for col in pivot.columns]

            n_pathways = pivot.shape[1]
            print(f'    {lib}: {n_pathways} pathways scored')

            all_scores.append(pivot)

            # Collect metadata
            for col in pivot.columns:
                metadata_rows.append({
                    'pathway': col,
                    'library': lib,
                    'n_samples': pivot[col].notna().sum(),
                    'mean_score': pivot[col].mean(),
                    'std_score': pivot[col].std()
                })

        except Exception as e:
            print(f'    WARNING: {lib} failed: {e}')
            continue

    if not all_scores:
        raise RuntimeError('All GSVA libraries failed. Check gene symbol format.')

    # Combine all libraries
    gsva_scores = pd.concat(all_scores, axis=1)
    pathway_metadata = pd.DataFrame(metadata_rows)

    print(f'GSVA complete: {gsva_scores.shape[1]} total pathways across '
          f'{len(gene_set_libraries)} libraries, {gsva_scores.shape[0]} samples')

    return gsva_scores, pathway_metadata


def correlation_screen(X, y, r_thresh=0.09, p_thresh=0.05, top_n=500):
    """Select features by Pearson correlation with target.

    Two-stage filter: first keep features passing significance and effect
    size thresholds, then take the top N by absolute correlation. Using
    top_n=500 naturally balances positive and negative correlations.

    Parameters
    ----------
    X : pd.DataFrame
        Feature matrix (cell lines x genes). Index must align with y.
    y : pd.Series
        Target variable (e.g., AUC).
    r_thresh : float
        Minimum absolute Pearson r to keep.
    p_thresh : float
        Maximum p-value to keep.
    top_n : int
        Number of top features to return.

    Returns
    -------
    X_selected : pd.DataFrame
        Selected feature matrix.
    corr_df : pd.DataFrame
        Full correlation results for all features tested.
    """
    # Align indices to prevent positional mismatch (scipy ignores pandas index)
    common = X.index.intersection(y.index)
    X = X.loc[common]
    y = y.loc[common]

    correlations = []
    for gene in X.columns:
        r, p = stats.pearsonr(X[gene], y)
        correlations.append({'gene': gene, 'r': r, 'p': p, 'abs_r': abs(r)})

    corr_df = pd.DataFrame(correlations)
    significant = corr_df[(corr_df['abs_r'] >= r_thresh) & (corr_df['p'] <= p_thresh)]
    top = significant.nlargest(top_n, 'abs_r')

    print(f'Correlation screen: {X.shape[1]} -> {len(significant)} significant '
          f'(|r|>={r_thresh}, p<={p_thresh}) -> top {len(top)}')

    return X[top['gene'].tolist()], corr_df


def mannwhitney_screen(X, y, min_mutated=5, p_thresh=0.05):
    """Select binary mutation features by Mann-Whitney U test.

    For each mutation, compares target values between mutated vs wild-type
    groups. More appropriate than correlation for binary features.

    Parameters
    ----------
    X : pd.DataFrame
        Binary mutation matrix (cell lines x genes). Index must align with y.
    y : pd.Series
        Target variable (e.g., AUC).
    min_mutated : int
        Minimum mutated cell lines required to test a gene.
    p_thresh : float
        Maximum p-value to keep.

    Returns
    -------
    X_selected : pd.DataFrame
        Significant mutation features.
    mw_df : pd.DataFrame
        Full test results for all features tested.
    """
    # Align indices
    common = X.index.intersection(y.index)
    X = X.loc[common]
    y = y.loc[common]

    results = []
    for gene in X.columns:
        mutated = y[X[gene] > 0]
        wildtype = y[X[gene] == 0]
        if len(mutated) >= min_mutated and len(wildtype) >= min_mutated:
            stat, p = stats.mannwhitneyu(mutated, wildtype, alternative='two-sided')
            results.append({
                'gene': gene,
                'p_value': p,
                'n_mutated': len(mutated),
                'n_wildtype': len(wildtype),
                'median_mut': mutated.median(),
                'median_wt': wildtype.median(),
                'delta_median': mutated.median() - wildtype.median()
            })

    mw_df = pd.DataFrame(results)
    significant = mw_df[mw_df['p_value'] <= p_thresh].sort_values('p_value')

    print(f'Mann-Whitney screen: {X.shape[1]} tested -> {len(significant)} '
          f'significant (p<={p_thresh})')

    return X[significant['gene'].tolist()], mw_df


def merge_mutation_matrices(mut_damaging, mut_hotspot):
    """Merge damaging and hotspot mutation matrices with OR logic.

    For genes present in both matrices, a cell line is considered mutated
    if it has EITHER a damaging or hotspot mutation. This is critical for
    capturing gain-of-function hotspot mutations like BRAF V600E.

    Parameters
    ----------
    mut_damaging : pd.DataFrame
        Binary damaging mutation matrix (ModelID index).
    mut_hotspot : pd.DataFrame
        Binary hotspot mutation matrix (ModelID index).

    Returns
    -------
    mut_combined : pd.DataFrame
        Merged binary mutation matrix.
    """
    shared_models = mut_damaging.index.intersection(mut_hotspot.index)
    shared_genes = mut_damaging.columns.intersection(mut_hotspot.columns)
    dam_only = mut_damaging.columns.difference(mut_hotspot.columns)
    hot_only = mut_hotspot.columns.difference(mut_damaging.columns)

    # OR logic for shared genes
    mut_shared = (
        (mut_damaging.loc[shared_models, shared_genes] > 0) |
        (mut_hotspot.loc[shared_models, shared_genes] > 0)
    ).astype(int)

    mut_combined = pd.concat([
        mut_shared,
        mut_damaging.loc[shared_models, dam_only],
        mut_hotspot.loc[shared_models, hot_only]
    ], axis=1)

    print(f'Mutation merge: {len(shared_genes)} shared (OR), '
          f'{len(dam_only)} damaging-only, {len(hot_only)} hotspot-only '
          f'-> {mut_combined.shape[1]} total')

    return mut_combined


def encode_lineage(lineage_series, min_count=10):
    """One-hot encode lineage, dropping rare categories.

    Parameters
    ----------
    lineage_series : pd.Series
        Lineage labels with ModelID index.
    min_count : int
        Minimum cell lines for a lineage to be kept.

    Returns
    -------
    lineage_dummies : pd.DataFrame
        One-hot encoded lineage matrix.
    """
    dummies = pd.get_dummies(lineage_series, prefix='lineage')
    counts = dummies.sum()
    keep = counts[counts >= min_count].index
    dropped = counts[counts < min_count]

    print(f'Lineage encoding: {dummies.shape[1]} -> {len(keep)} '
          f'(dropped {len(dropped)} with <{min_count} cell lines)')

    return dummies[keep]


def remove_collinear(X, threshold=0.95):
    """Remove one feature from each pair with |r| >= threshold.

    Keeps the feature with higher variance from each collinear pair.

    Parameters
    ----------
    X : pd.DataFrame
        Feature matrix.
    threshold : float
        Correlation threshold for dropping.

    Returns
    -------
    X_clean : pd.DataFrame
        Feature matrix with collinear features removed.
    """
    corr_matrix = X.corr().abs()
    upper = corr_matrix.where(
        np.triu(np.ones(corr_matrix.shape), k=1).astype(bool)
    )

    to_drop = set()
    for col in upper.columns:
        for row in upper.index[upper[col] >= threshold]:
            if X[col].var() >= X[row].var():
                to_drop.add(row)
            else:
                to_drop.add(col)

    X_clean = X.drop(columns=list(to_drop))
    print(f'Collinearity removal (|r|>={threshold}): dropped {len(to_drop)}, '
          f'{X_clean.shape[1]} features remaining')

    return X_clean

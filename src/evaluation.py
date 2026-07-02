"""
Model evaluation utilities for the PRISM ML biomarker pipeline.

Nested cross-validation framework for comparing regressors with proper
hyperparameter tuning and unbiased performance estimation.
"""

import numpy as np
import pandas as pd
from sklearn.base import clone
from sklearn.model_selection import KFold, GridSearchCV
from sklearn.metrics import mean_squared_error, r2_score, mean_absolute_error
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import Pipeline
from joblib import Parallel, delayed


def _run_single_fold(model, param_grid, X, y, train_idx, test_idx,
                     inner_splits, seed, scoring):
    """Run a single outer fold of nested CV (helper for parallelization)."""
    model = clone(model)

    if isinstance(X, pd.DataFrame):
        X_tr, X_te = X.iloc[train_idx], X.iloc[test_idx]
        y_tr, y_te = y.iloc[train_idx], y.iloc[test_idx]
    else:
        X_tr, X_te = X[train_idx], X[test_idx]
        y_tr, y_te = y[train_idx], y[test_idx]

    cv_inner = KFold(n_splits=inner_splits, shuffle=True, random_state=seed)

    if param_grid:
        search = GridSearchCV(
            model, param_grid, scoring=scoring,
            cv=cv_inner, refit=True, n_jobs=1  # single-thread inner CV
        )
        search.fit(X_tr, y_tr)
        best_model = search.best_estimator_
        best_params = search.best_params_
    else:
        best_model = model
        best_model.fit(X_tr, y_tr)
        best_params = {}

    y_pred = best_model.predict(X_te)
    return {
        'rmse': np.sqrt(mean_squared_error(y_te, y_pred)),
        'r2': r2_score(y_te, y_pred),
        'mae': mean_absolute_error(y_te, y_pred),
        'best_params': best_params
    }


def nested_cv(model, param_grid, X, y, outer_splits=10, inner_splits=10,
              n_seeds=5, scoring='neg_mean_squared_error', n_jobs=-1):
    """Run nested cross-validation with multiple random seeds.

    Outer loop estimates generalization performance. Inner loop tunes
    hyperparameters via GridSearchCV. Repeating with different seeds
    gives a stability estimate.

    The outer folds are parallelized across CPU cores using joblib.
    Each outer fold runs its inner GridSearchCV single-threaded to
    avoid over-subscription (e.g. on 8-core M1, 8 outer folds run
    in parallel, each using 1 core).

    Parameters
    ----------
    model : sklearn estimator
        Base model to evaluate.
    param_grid : dict
        Hyperparameter grid for GridSearchCV.
    X : pd.DataFrame or np.ndarray
        Feature matrix.
    y : pd.Series or np.ndarray
        Target variable.
    outer_splits : int
        Number of folds in the outer CV loop.
    inner_splits : int
        Number of folds in the inner CV loop (GridSearchCV).
    n_seeds : int
        Number of random seeds to repeat the outer loop.
    scoring : str
        Scoring metric for GridSearchCV.
    n_jobs : int
        Number of parallel jobs for outer folds. -1 uses all cores.
        Set to 1 for sequential execution (original behavior).

    Returns
    -------
    results : dict
        Keys: 'rmse', 'r2', 'mae' -- each a list of per-fold scores
        across all seeds. Also 'best_params' with the best params per fold.
    """
    seeds = np.random.RandomState(42).randint(0, 10000, size=n_seeds)

    # Collect all (seed, fold) jobs
    jobs = []
    for seed in seeds:
        cv_outer = KFold(n_splits=outer_splits, shuffle=True, random_state=seed)
        for train_idx, test_idx in cv_outer.split(X):
            jobs.append((train_idx, test_idx, seed))

    # Run all outer folds in parallel
    fold_results = Parallel(n_jobs=n_jobs, verbose=0)(
        delayed(_run_single_fold)(
            model, param_grid, X, y, train_idx, test_idx,
            inner_splits, seed, scoring
        )
        for train_idx, test_idx, seed in jobs
    )

    # Aggregate
    results = {'rmse': [], 'r2': [], 'mae': [], 'best_params': []}
    for r in fold_results:
        results['rmse'].append(r['rmse'])
        results['r2'].append(r['r2'])
        results['mae'].append(r['mae'])
        results['best_params'].append(r['best_params'])

    return results


def evaluate_holdout(model, X_test, y_test):
    """Evaluate a trained model on the held-out test set.

    Parameters
    ----------
    model : sklearn estimator (fitted)
        Trained model.
    X_test : pd.DataFrame
        Test features.
    y_test : pd.Series
        Test target.

    Returns
    -------
    metrics : dict
        RMSE, R-squared, and MAE on the test set.
    """
    y_pred = model.predict(X_test)
    return {
        'rmse': np.sqrt(mean_squared_error(y_test, y_pred)),
        'r2': r2_score(y_test, y_pred),
        'mae': mean_absolute_error(y_test, y_pred),
        'y_pred': y_pred
    }


def summarize_cv_results(all_results):
    """Create a summary table from nested CV results for multiple models.

    Parameters
    ----------
    all_results : dict
        Keys are model names, values are results dicts from nested_cv().

    Returns
    -------
    summary : pd.DataFrame
        Summary table with mean +/- std for each metric and model.
    """
    rows = []
    for name, res in all_results.items():
        rows.append({
            'Model': name,
            'RMSE (mean)': np.mean(res['rmse']),
            'RMSE (std)': np.std(res['rmse']),
            'R2 (mean)': np.mean(res['r2']),
            'R2 (std)': np.std(res['r2']),
            'MAE (mean)': np.mean(res['mae']),
            'MAE (std)': np.std(res['mae']),
            'n_folds': len(res['rmse'])
        })

    summary = pd.DataFrame(rows).sort_values('RMSE (mean)')
    return summary

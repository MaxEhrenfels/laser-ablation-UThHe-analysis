#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
LA-(U-Th)/He overdispersion model
============================================

This script:

- reads one Excel worksheet with one analysis per row;
- defines the target as ``measured age - reference age``;
- excludes the age, age uncertainty, identifiers, and specified parent/daughter
  concentrations from the predictors;
- calculates repeated K-fold out-of-fold (OOF) predictions and performance;
- reports permutation importance, bootstrap stability, optional OOF SHAP values,
  leave-one-group-out (LOGO) results, and a shuffled-target null model;
- writes a compact results workbook plus an OOF plot, a SHAP plot, a correlation
  plot, and partial-dependence plots for the strongest predictors.

How to run
----------
1. Install dependencies:
   ``pip install numpy pandas matplotlib scipy scikit-learn openpyxl shap``
   SHAP is optional; all other analyses run without it.
2. Edit USER SETTINGS below. For a different dataset, check the workbook,
   worksheet, age column, uncertainty column, reference age, and exclusions.
3. Add identifiers and variables used directly in the age calculation to
   ``EXCLUDE_COLUMNS_EXACT`` to prevent target leakage.
4. Edit ``GROUP_COLUMNS`` when different column names are used. Unmatched
   predictors remain in the model and are assigned to ``Other``.
5. Run: ``python ML_Overdispersion_Model_simplified.py``

Main functions
--------------
- ``coerce_input_types`` standardizes numeric and datetime columns.
- ``build_pipeline`` creates preprocessing and the gradient-boosted model.
- ``repeated_oof`` produces repeated out-of-fold predictions.
- ``holdout_importance`` and ``bootstrap_stability`` rank and test predictors.
- ``raw_shap_oof`` computes optional out-of-fold SHAP contributions.
- ``logo_analysis`` evaluates predictor groups by leave-one-group-out refits.
- ``null_model`` repeats key checks after shuffling the target.
- ``main`` reads the workbook, runs the analysis, and writes the outputs.

Input notes
-----------
- Numeric, datetime, and categorical predictors are supported.
- Missing predictor values are imputed inside each training fold.
- Set ``AGE_UNC_COL = None`` if no uncertainty column is available.
- If the uncertainty-column name contains ``%`` or ``percent``, uncertainty is
  converted to Ma for reporting only.
"""

import os
import re
import warnings
from datetime import date, datetime

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from pandas.api.types import is_datetime64_any_dtype, is_numeric_dtype
from sklearn.base import clone
from sklearn.compose import ColumnTransformer
from sklearn.ensemble import HistGradientBoostingRegressor
from sklearn.impute import SimpleImputer
from sklearn.inspection import permutation_importance
from sklearn.model_selection import KFold, RepeatedKFold, train_test_split
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import OneHotEncoder
from threadpoolctl import threadpool_limits

try:
    import shap
    HAVE_SHAP = True
except Exception:
    shap = None
    HAVE_SHAP = False


# =============================================================================
# USER SETTINGS
# =============================================================================
INPUT_XLSX = "zFCT4_AGES_Results_Weighted.xlsx"
SHEET_NAME = None                 # None = first worksheet
AGE_COL = "Date (Ma)"
AGE_UNC_COL = "Date Uncertainty (Ma)"  # None if unavailable
REF_AGE_MA = 28.30
TARGET_COL = "resid_signed_ref_ma"
OUT_DIR = "ml_overdispersion_results"

RANDOM_STATE = 0
N_COMPUTE_THREADS = 1
N_SPLITS = 10
N_REPEATS_CV = 10

TEST_SIZE = 0.2
N_REPEATS_PI = 30

N_BOOTSTRAP_STABILITY_PI = 50
STABILITY_SUBSAMPLE_FRAC = 0.5
STABILITY_THRESHOLD = 0.6
N_REPEATS_PI_STABILITY = 10

RUN_NULL_MODEL = True
N_NULL_SHUFFLES = 2

N_TOP_PDP = 4
N_TOP_SHAP = 20
PDP_GRID_N = 50
KDE_BW = 0.1
MAX_CATS_BAR = 50
CORR_METHOD = "spearman"
MIN_NUMERIC_FRAC = 0.85
SHAP_BACKGROUND_MAX = 80
PRINT_COLUMNS = False

HGB_MAX_DEPTH = 6
HGB_LEARNING_RATE = 0.05
HGB_MAX_ITER = 900


EXCLUDE_COLUMNS_EXACT = [
    "Analysis Name",
    "4He (nmol/g)",
    "Th232 Conc (ppm)",
    "U238 Conc (ppm)",
]


GROUP_COLUMNS = {
    "Time/Session": ["Time of He Analysis", "Time of ICPMS Analysis"],
    "Geometry/Ablation": [
        "He Pit Depth (µm)", "He Pit Volume (µm3)",
        "He Pit Volume Uncertainty (%)", "ICPMS Pit Depth (µm)",
    ],
    "Quad / He signals": ["Baseline (A)", "40Ar (A)", "4He (nmol/g)"],
    "ICPMS Chemistry": [
        "Al27 Conc (ppm)", "Si29 Conc (%)", "Ca42 Conc (ppm)",
        "Ti49 Conc (ppm)", "Fe57 Conc (ppm)", "Zr91 Conc (%)",
        "Sm147 Conc (ppm)", "Hf178 Conc (%)", "Pb208 Conc (ppm)",
        "Th232 Conc (ppm)", "U238 Conc (ppm)",
    ],
    "Mineralogy Fractions": [
        "Zircon (%)", "Apatite (%)", "Rutile (%)", "Al Phase (%)",
        "Fe Phase (%)", "Excess SiO2 (%)",
    ],
    "Zonation": [
        "U Zoning Magnitude", "U Zoning Erraticness",
        "Th Zoning Magnitude", "Th Zoning Erraticness",
        "Ca Zoning Magnitude", "Ca Zoning Erraticness",
    ],
    "U-Pb Context": [
        "206Pb/238U Age (Ma)", "207Pb/235U Age (Ma)",
        "U/Pb Age Zoning Magnitude", "U/Pb Age Zoning Erraticness",
    ],
}


def assign_group(column):
    """Assign a raw predictor to a reporting group."""
    column = str(column).strip()
    for group, names in GROUP_COLUMNS.items():
        if column in names:
            return group

    low = column.lower()
    if any(x in low for x in ["timestamp", "date and time", "time of"]):
        return "Time/Session"
    if (("pit" in low and any(x in low for x in ["depth", "diameter", "volume"]))
            or "alpha distance" in low or "icpms pit" in low):
        return "Geometry/Ablation"
    if "background" in low:
        chemistry = ["si29", "ca42", "zr96", "zr91", "ti49", "sm147",
                     "hf178", "pb", "u23", "th23", "icp", "al27", "fe57"]
        return "ICPMS Background" if any(x in low for x in chemistry) else "Quad / He signals"
    if any(x in low for x in ["2he", "3he", "4he", "40ar", "baseline (a)"]):
        return "Quad Signal Uncertainty" if ("unc" in low or "%" in low) else "Quad / He signals"
    if "unc" in low or "uncertainty" in low:
        if "date" in low:
            return "Age Uncertainty"
        if "pit" in low or "volume" in low:
            return "Geometry/Ablation"
        chemistry = ["si", "ca", "ti", "zr", "sm", "hf", "pb", "u23",
                     "th23", "icp", "al", "fe"]
        return "ICPMS Signal Uncertainty" if any(x in low for x in chemistry) else "Quad Signal Uncertainty"
    if any(x in low for x in ["zircon", "apatite", "rutile", "phase", "excess sio", "_pct"]):
        return "Mineralogy Fractions"
    if any(x in low for x in ["u/pb", "u-pb", "upb", "206pb", "207pb", "238u", "235u"]):
        return "U-Pb Context"
    if any(x in low for x in ["zoning", "roughness", "amplitude", "erraticness", "magnitude"]):
        return "Zonation"
    if "conc" in low or "ppm" in low:
        return "ICPMS Chemistry"
    return "Other"


# =============================================================================
# DATA PREPARATION
# =============================================================================
def safe_name(value):
    return (re.sub(r"[^\w\-]+", "_", str(value), flags=re.UNICODE).strip("_")[:180]
            or "output")


def coerce_input_types(df, excluded):
    """Convert mostly numeric object columns and recognizable datetime columns."""
    df = df.copy()
    for column in df.columns:
        if column in excluded or df[column].dtype != "object":
            continue
        nonempty = df[column].notna().sum()
        if nonempty == 0:
            continue

        numeric = pd.to_numeric(df[column], errors="coerce")
        if numeric.notna().sum() / nonempty >= MIN_NUMERIC_FRAC:
            df[column] = numeric.astype(float)
            continue

        sample = df[column].dropna().iloc[:100]
        actual_dates = np.mean([
            isinstance(v, (datetime, date, pd.Timestamp, np.datetime64)) for v in sample
        ]) if len(sample) else 0
        name_hint = any(x in column.lower() for x in ["timestamp", "date and time", "time of"])
        if actual_dates >= 0.5 or name_hint:
            parsed = pd.to_datetime(df[column], errors="coerce")
            if parsed.notna().sum() / nonempty >= 0.85:
                df[column] = parsed
    return df


def datetimes_to_seconds(X):
    X = X.copy()
    for column in X.columns:
        if is_datetime64_any_dtype(X[column]):
            dt = pd.to_datetime(X[column], errors="coerce")
            values = dt.astype("int64").astype(float) / 1e9
            values.loc[dt.isna()] = np.nan
            X[column] = values
    return X


def build_pipeline(X):
    """Return model-ready X and the HistGradientBoosting pipeline."""
    X = datetimes_to_seconds(X)
    numeric = [c for c in X.columns if is_numeric_dtype(X[c])]
    categorical = [c for c in X.columns if c not in numeric]
    transformers = []
    if numeric:
        transformers.append(("num", SimpleImputer(strategy="median"), numeric))
    if categorical:
        try:
            encoder = OneHotEncoder(handle_unknown="ignore", sparse_output=False)
        except TypeError:  # scikit-learn < 1.2
            encoder = OneHotEncoder(handle_unknown="ignore", sparse=False)
        transformers.append(("cat", Pipeline([
            ("imputer", SimpleImputer(strategy="most_frequent")),
            ("onehot", encoder),
        ]), categorical))
    if not transformers:
        raise ValueError("No usable predictors remain.")

    pre = ColumnTransformer(transformers, remainder="drop")
    model = HistGradientBoostingRegressor(
        max_depth=HGB_MAX_DEPTH,
        learning_rate=HGB_LEARNING_RATE,
        max_iter=HGB_MAX_ITER,
        random_state=RANDOM_STATE,
    )
    return X, Pipeline([("pre", pre), ("model", model)])


# =============================================================================
# METRICS AND CROSS-VALIDATION
# =============================================================================
def mad(x):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    return float(np.median(np.abs(x - np.median(x)))) if len(x) else np.nan


def scaled_mad(x):
    value = mad(x)
    return 1.4826 * value if np.isfinite(value) else np.nan


def variance_explained(observed, predicted):
    observed, predicted = np.asarray(observed, float), np.asarray(predicted, float)
    good = np.isfinite(observed) & np.isfinite(predicted)
    observed, predicted = observed[good], predicted[good]
    if len(observed) < 3 or np.var(observed) <= 0:
        return np.nan
    return float(1 - np.var(observed - predicted) / np.var(observed))


def single_oof(pipeline, X, y, cv):
    prediction = np.full(len(X), np.nan)
    for train, test in cv.split(X):
        fitted = clone(pipeline).fit(X.iloc[train], y[train])
        prediction[test] = fitted.predict(X.iloc[test])
    return prediction


def repeated_oof(pipeline, X, y, seed):
    splitter = RepeatedKFold(n_splits=N_SPLITS, n_repeats=N_REPEATS_CV, random_state=seed)
    predictions = np.full((N_REPEATS_CV, len(X)), np.nan)
    for fold, (train, test) in enumerate(splitter.split(X)):
        repeat = fold // N_SPLITS
        fitted = clone(pipeline).fit(X.iloc[train], y[train])
        predictions[repeat, test] = fitted.predict(X.iloc[test])
    if np.isnan(predictions).any():
        raise RuntimeError("Incomplete OOF prediction matrix.")
    return predictions.mean(axis=0), predictions


def repeat_metrics(y, predictions):
    observed_mad = scaled_mad(y)
    rows = []
    for repeat, pred in enumerate(predictions, 1):
        unexplained = y - pred
        unexplained_mad = scaled_mad(unexplained)
        reduction = 100 * (1 - unexplained_mad / observed_mad) if observed_mad > 0 else np.nan
        rows.append({
            "Repeat": repeat,
            "OOF variance explained": variance_explained(y, pred),
            "Observed scaled MAD (Ma)": observed_mad,
            "Unexplained scaled MAD (Ma)": unexplained_mad,
            "Scaled MAD reduction (%)": reduction,
            "MAE (Ma)": float(np.mean(np.abs(unexplained))),
        })
    return pd.DataFrame(rows)


def performance_table(real, null=None):
    rows = []
    metrics = [
        ("Observed scaled MAD (Ma)", "Observed scaled MAD (Ma)", 1),
        ("OOF variance explained (%)", "OOF variance explained", 100),
        ("Unexplained scaled MAD (Ma)", "Unexplained scaled MAD (Ma)", 1),
        ("Scaled MAD reduction (%)", "Scaled MAD reduction (%)", 1),
        ("Mean absolute error (Ma)", "MAE (Ma)", 1),
    ]
    for label, column, factor in metrics:
        rv = real[column] * factor
        row = {
            "Metric": label,
            "Real mean": rv.mean(),
            "Real SD": rv.std(ddof=1) if len(rv) > 1 else 0.0,
        }
        if null is not None:
            nv = null[column] * factor
            row.update({
                "Null mean": nv.mean(),
                "Null SD": nv.std(ddof=1) if len(nv) > 1 else 0.0,
            })
        else:
            row.update({"Null mean": np.nan, "Null SD": np.nan})
        rows.append(row)
    return pd.DataFrame(rows)


# =============================================================================
# FEATURE IMPORTANCE, STABILITY, SHAP, AND LOGO
# =============================================================================
def holdout_importance(pipeline, X, y, seed):
    X_train, X_test, y_train, y_test = train_test_split(
        X, y, test_size=TEST_SIZE, random_state=seed
    )
    fitted = clone(pipeline).fit(X_train, y_train)
    result = permutation_importance(
        fitted, X_test, y_test, n_repeats=N_REPEATS_PI,
        random_state=seed, scoring="r2"
    )
    table = pd.DataFrame({
        "Feature": X.columns,
        "Permutation importance (ΔR2)": result.importances_mean,
        "PI SD": result.importances_std,
    }).sort_values("Permutation importance (ΔR2)", ascending=False)
    return fitted, X_train, table


def bootstrap_stability(pipeline, X, y, n_bootstrap, seed):
    """Fraction of bootstrap refits in which raw-feature PI is positive."""
    rng = np.random.RandomState(seed)
    n = len(X)
    n_train = max(3, min(n - 2, int(n * STABILITY_SUBSAMPLE_FRAC)))
    counts = np.zeros(X.shape[1])
    completed = 0
    for _ in range(n_bootstrap):
        train = rng.choice(n, n_train, replace=False)
        remaining = np.setdiff1d(np.arange(n), train)
        n_eval = max(2, min(len(remaining), int(n * 0.25)))
        test = rng.choice(remaining, n_eval, replace=False)
        try:
            fitted = clone(pipeline).fit(X.iloc[train], y[train])
            pi = permutation_importance(
                fitted, X.iloc[test], y[test],
                n_repeats=N_REPEATS_PI_STABILITY,
                random_state=rng.randint(1_000_000), scoring="r2"
            )
            counts += pi.importances_mean > 0
            completed += 1
        except Exception:
            pass
    stability = counts / completed if completed else counts
    return pd.DataFrame({
        "Feature": X.columns,
        "Bootstrap stability (PI > 0)": stability,
        "Completed bootstraps": completed,
    })


def raw_shap_oof(pipeline, X, y, cv):
    """OOF SHAP values aggregated from one-hot columns to raw predictors."""
    if not HAVE_SHAP:
        return None, ["SHAP is not installed; SHAP outputs were skipped."]

    rng = np.random.RandomState(RANDOM_STATE)
    output = pd.DataFrame(np.nan, index=X.index, columns=X.columns)
    notes = []
    for fold, (train, test) in enumerate(cv.split(X), 1):
        fitted = clone(pipeline).fit(X.iloc[train], y[train])
        try:
            pre, model = fitted.named_steps["pre"], fitted.named_steps["model"]
            Xt_train = np.asarray(pre.transform(X.iloc[train]), float)
            Xt_test = np.asarray(pre.transform(X.iloc[test]), float)
            transformed = [name.split("__", 1)[-1] for name in pre.get_feature_names_out()]
            background_n = min(SHAP_BACKGROUND_MAX, len(Xt_train))
            background = Xt_train[rng.choice(len(Xt_train), background_n, replace=False)]
            explanation = shap.Explainer(model, background)(Xt_test, check_additivity=False)
            values = np.asarray(explanation.values, float)
            if values.ndim != 2 or values.shape[1] != len(transformed):
                raise RuntimeError(f"Unexpected SHAP shape {values.shape}")

            mapping = []
            for name in transformed:
                if name in X.columns:
                    mapping.append(name)
                else:
                    hits = [c for c in X.columns if name.startswith(str(c) + "_")]
                    mapping.append(max(hits, key=len) if hits else name)
            for raw in X.columns:
                indices = [i for i, mapped in enumerate(mapping) if mapped == raw]
                if indices:
                    output.loc[X.index[test], raw] = values[:, indices].sum(axis=1)
        except Exception as exc:
            notes.append(f"OOF SHAP fold {fold} failed: {exc!r}")

    return (None, notes) if output.notna().sum().sum() == 0 else (output, notes)


def logo_analysis(df, rows, features, groups, y, baseline_pred, cv):
    base_mad = scaled_mad(y - baseline_pred)
    base_ve = variance_explained(y, baseline_pred)
    by_group = {}
    for feature in features:
        by_group.setdefault(groups[feature], []).append(feature)

    result = []
    for group, removed in sorted(by_group.items()):
        remaining = [c for c in features if c not in set(removed)]
        if not remaining:
            continue
        X_minus, pipe_minus = build_pipeline(df.loc[rows, remaining])
        pred = single_oof(pipe_minus, X_minus, y, cv)
        minus_mad = scaled_mad(y - pred)
        result.append({
            "Group": group,
            "Features removed": len(removed),
            "OOF variance explained, all": base_ve,
            "OOF variance explained, minus group": variance_explained(y, pred),
            "Unexplained scaled MAD, all (Ma)": base_mad,
            "Unexplained scaled MAD, minus group (Ma)": minus_mad,
            "LOGO Δ scaled MAD (Ma)": minus_mad - base_mad,
        })
    columns = [
        "Group", "Features removed", "OOF variance explained, all",
        "OOF variance explained, minus group",
        "Unexplained scaled MAD, all (Ma)",
        "Unexplained scaled MAD, minus group (Ma)",
        "LOGO Δ scaled MAD (Ma)",
    ]
    if not result:
        return pd.DataFrame(columns=columns)
    return pd.DataFrame(result, columns=columns).sort_values(
        "LOGO Δ scaled MAD (Ma)", ascending=False
    )


def null_model(pipeline, X, y):
    rng = np.random.RandomState(RANDOM_STATE + 50_000)
    frames, first_shuffle = [], None
    for shuffle in range(1, N_NULL_SHUFFLES + 1):
        shuffled = rng.permutation(y)
        first_shuffle = shuffled.copy() if first_shuffle is None else first_shuffle
        _, pred = repeated_oof(pipeline, X, shuffled, RANDOM_STATE + 1000 + shuffle)
        metrics = repeat_metrics(shuffled, pred)
        metrics.insert(0, "Shuffle", shuffle)
        frames.append(metrics)
    null_metrics = pd.concat(frames, ignore_index=True)
    null_stability = bootstrap_stability(
        pipeline, X, first_shuffle, max(15, N_BOOTSTRAP_STABILITY_PI // 2),
        RANDOM_STATE + 20_000
    ).rename(columns={
        "Bootstrap stability (PI > 0)": "Null bootstrap stability (PI > 0)",
        "Completed bootstraps": "Null completed bootstraps",
    })
    return null_metrics, null_stability


# =============================================================================
# PLOTS
# =============================================================================
def plot_oof(y, prediction, performance, path):
    low = min(y.min(), prediction.min())
    high = max(y.max(), prediction.max())
    pad = 0.05 * (high - low if high > low else 1)
    ve = performance.loc[performance.Metric == "OOF variance explained (%)"].iloc[0]
    smad = performance.loc[performance.Metric == "Unexplained scaled MAD (Ma)"].iloc[0]

    fig, ax = plt.subplots(figsize=(6.5, 6))
    ax.scatter(y, prediction, s=22, alpha=0.55)
    ax.plot([low - pad, high + pad], [low - pad, high + pad], "--")
    ax.axhline(0, lw=0.8)
    ax.axvline(0, lw=0.8)
    ax.set(xlabel="Observed age residual (Ma)",
           ylabel="Mean OOF-predicted residual (Ma)",
           title="Repeated out-of-fold predictions",
           xlim=(low - pad, high + pad), ylim=(low - pad, high + pad))
    ax.text(0.03, 0.97,
            f"Variance explained: {ve['Real mean']:.1f} ± {ve['Real SD']:.1f}%\n"
            f"Unexplained σMAD: {smad['Real mean']:.2f} ± {smad['Real SD']:.2f} Ma",
            transform=ax.transAxes, va="top")
    fig.tight_layout()
    fig.savefig(path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def correlation_outputs(X, title, png_path):
    numeric = X.select_dtypes(include=np.number).dropna(axis=1, how="all")
    numeric = numeric[[c for c in numeric if numeric[c].nunique(dropna=True) > 1]]
    corr = numeric.corr(method=CORR_METHOD) if not numeric.empty else pd.DataFrame()
    if not corr.empty:
        size = max(8, min(18, 0.35 * len(corr)))
        fig, ax = plt.subplots(figsize=(size, size))
        image = ax.imshow(corr.values, aspect="auto", interpolation="nearest")
        fig.colorbar(image, ax=ax, label=f"{CORR_METHOD} correlation")
        ax.set_xticks(range(len(corr)))
        ax.set_yticks(range(len(corr)))
        ax.set_xticklabels(corr.columns, rotation=90, fontsize=7)
        ax.set_yticklabels(corr.index, fontsize=7)
        ax.set_title(title)
        fig.tight_layout()
        fig.savefig(png_path, dpi=300, bbox_inches="tight")
        plt.close(fig)
    return corr


def plot_shap(shap_values, X, path):
    if not HAVE_SHAP or shap_values is None:
        return False
    columns = [c for c in shap_values if shap_values[c].notna().any()]
    display = pd.DataFrame(index=X.index)
    for column in columns:
        if is_numeric_dtype(X[column]):
            display[column] = pd.to_numeric(X[column], errors="coerce")
        else:
            codes, _ = pd.factorize(X[column], sort=True)
            display[column] = codes.astype(float)
    plt.figure()
    shap.summary_plot(
        shap_values[columns].to_numpy(float), display[columns],
        feature_names=columns, max_display=min(N_TOP_SHAP, len(columns)),
        plot_type="dot", show=False
    )
    plt.title("Out-of-fold SHAP contributions")
    plt.tight_layout()
    plt.savefig(path, dpi=300, bbox_inches="tight")
    plt.close()
    return True


def plot_pdp(fitted, X_ref, feature, path):
    """Plot a numeric PDP with KDE or a categorical PDP with counts."""
    if is_numeric_dtype(X_ref[feature]):
        values = pd.to_numeric(X_ref[feature], errors="coerce").dropna().to_numpy()
        if len(values) < 5:
            return False
        low, high = np.percentile(values, [2, 98])
        if low == high:
            return False
        grid = np.linspace(low, high, PDP_GRID_N)
        means = []
        for value in grid:
            temp = X_ref.copy()
            temp[feature] = value
            means.append(np.mean(fitted.predict(temp)))
        fig, ax = plt.subplots(figsize=(7.5, 4.8))
        ax.plot(grid, means, lw=2)
        ax.set(xlabel=feature, ylabel=f"Mean predicted {TARGET_COL}",
               title=f"Partial dependence: {feature}")
        ax.grid(alpha=0.3)
        try:
            from scipy.stats import gaussian_kde
            kde = gaussian_kde(values, bw_method=KDE_BW)
            xs = np.linspace(low, high, 300)
            density = kde(xs)
            density /= density.max() if density.max() > 0 else 1
            ax2 = ax.twinx()
            ax2.fill_between(xs, 0, density, alpha=0.2)
            ax2.set(ylim=(0, 1.05), yticks=[])
            ax2.set_ylabel("Normalized density")
        except Exception:
            pass
    else:
        counts = X_ref[feature].astype(object).value_counts(dropna=False)
        categories = list(counts.index[:MAX_CATS_BAR])
        means = []
        for category in categories:
            temp = X_ref.copy()
            temp[feature] = category
            means.append(np.mean(fitted.predict(temp)))
        fig, ax = plt.subplots(figsize=(8.5, 5.2))
        positions = np.arange(len(categories))
        ax.bar(positions, means)
        ax.set_xticks(positions)
        ax.set_xticklabels([str(x)[:30] for x in categories], rotation=45, ha="right")
        ax.set(ylabel=f"Mean predicted {TARGET_COL}", title=f"Partial dependence: {feature}")
        ax.grid(axis="y", alpha=0.3)
        ax2 = ax.twinx()
        ax2.plot(positions, counts.loc[categories], marker="o", linestyle="None")
        ax2.set_ylabel("Count")
    fig.tight_layout()
    fig.savefig(path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return True


# =============================================================================
# MAIN
# =============================================================================
def run_analysis():
    """Execute the analysis after settings have been configured."""
    os.makedirs(OUT_DIR, exist_ok=True)
    workbook = pd.ExcelFile(INPUT_XLSX, engine="openpyxl")
    sheet = SHEET_NAME if SHEET_NAME is not None else workbook.sheet_names[0]
    if sheet not in workbook.sheet_names:
        raise KeyError(f"Worksheet {sheet!r} not found. Available: {workbook.sheet_names}")

    df = pd.read_excel(INPUT_XLSX, sheet_name=sheet, engine="openpyxl", dtype=object)
    df.columns = [str(c).strip() for c in df.columns]
    if AGE_COL not in df.columns:
        raise KeyError(f"Required age column {AGE_COL!r} is missing. Available: {list(df.columns)}")
    if PRINT_COLUMNS:
        print("\n".join(df.columns))
        return

    excluded = set(EXCLUDE_COLUMNS_EXACT + [AGE_COL])
    if AGE_UNC_COL is not None:
        excluded.add(AGE_UNC_COL)
    df = coerce_input_types(df, excluded)
    df[TARGET_COL] = pd.to_numeric(df[AGE_COL], errors="coerce") - REF_AGE_MA

    forbidden = {AGE_COL, TARGET_COL, "_ref_age_used_ma", *EXCLUDE_COLUMNS_EXACT}
    if AGE_UNC_COL is not None:
        forbidden.add(AGE_UNC_COL)
    candidates = [c for c in df.columns if c not in forbidden]
    features = [c for c in candidates if df[c].notna().any() and df[c].nunique(dropna=True) > 1]
    dropped = sorted(set(candidates) - set(features))
    if not features:
        raise ValueError("No usable predictors remain. Check the exclusions and input data.")

    valid = pd.to_numeric(df[TARGET_COL], errors="coerce").notna()
    rows = df.index[valid]
    y = pd.to_numeric(df.loc[rows, TARGET_COL], errors="coerce").to_numpy(float)
    if len(y) < N_SPLITS:
        raise ValueError(f"N_SPLITS={N_SPLITS} exceeds the {len(y)} usable rows.")

    X, pipeline = build_pipeline(df.loc[rows, features])
    groups = {feature: assign_group(feature) for feature in features}

    high_cardinality = [
        c for c in X if not is_numeric_dtype(X[c]) and X[c].nunique(dropna=True) / len(X) >= 0.5
    ]
    print(f"Input: {os.path.abspath(INPUT_XLSX)}")
    print(f"Worksheet: {sheet}; rows used: {len(X)}; predictors: {len(features)}")
    if high_cardinality:
        print("WARNING: possible identifier-like categorical predictors: " + ", ".join(high_cardinality))

    print(f"Repeated OOF: {N_REPEATS_CV} x {N_SPLITS} folds")
    mean_oof, all_oof = repeated_oof(pipeline, X, y, RANDOM_STATE)
    real_metrics = repeat_metrics(y, all_oof)
    real_metrics.insert(0, "Source", "Real targets")
    real_metrics.insert(1, "Shuffle", np.nan)

    print("Permutation importance and PDP model")
    importance_model, X_train, importance = holdout_importance(pipeline, X, y, RANDOM_STATE)

    print(f"Bootstrap stability: {N_BOOTSTRAP_STABILITY_PI} refits")
    stability = bootstrap_stability(
        pipeline, X, y, N_BOOTSTRAP_STABILITY_PI, RANDOM_STATE
    )

    cv = KFold(n_splits=N_SPLITS, shuffle=True, random_state=RANDOM_STATE)
    baseline_single = single_oof(pipeline, X, y, cv)
    logo = logo_analysis(df, rows, features, groups, y, baseline_single, cv)

    print("OOF SHAP" if HAVE_SHAP else "SHAP unavailable; continuing without it")
    shap_oof, shap_notes = raw_shap_oof(pipeline, X, y, cv)

    null_metrics, null_stability = None, None
    if RUN_NULL_MODEL:
        print(f"Null model: {N_NULL_SHUFFLES} shuffled targets")
        null_metrics, null_stability = null_model(pipeline, X, y)
        null_metrics.insert(0, "Source", "Shuffled targets")

    performance = performance_table(real_metrics, null_metrics)
    cv_repeats = pd.concat([real_metrics, null_metrics], ignore_index=True) if null_metrics is not None else real_metrics

    feature_results = importance.merge(stability, on="Feature", how="left")
    feature_results.insert(1, "Group", feature_results.Feature.map(groups))
    if shap_oof is not None:
        shap_summary = shap_oof.abs().mean().rename("Mean |OOF SHAP| (Ma)").rename_axis("Feature").reset_index()
        feature_results = feature_results.merge(shap_summary, on="Feature", how="left")
    else:
        feature_results["Mean |OOF SHAP| (Ma)"] = np.nan
    if null_stability is not None:
        feature_results = feature_results.merge(null_stability, on="Feature", how="left")
    else:
        feature_results["Null bootstrap stability (PI > 0)"] = np.nan
    feature_results["Stable"] = feature_results["Bootstrap stability (PI > 0)"] >= STABILITY_THRESHOLD
    feature_results["Null stable"] = feature_results["Null bootstrap stability (PI > 0)"] >= STABILITY_THRESHOLD
    feature_results = feature_results.sort_values("Permutation importance (ΔR2)", ascending=False)

    group_pi = feature_results.groupby("Group", as_index=False).agg(
        **{
            "Number of features": ("Feature", "count"),
            "Total permutation importance (ΔR2)": ("Permutation importance (ΔR2)", "sum"),
            "Stable features": ("Stable", "sum"),
        }
    )
    group_results = group_pi.merge(logo, on="Group", how="outer").sort_values(
        "LOGO Δ scaled MAD (Ma)", ascending=False
    )

    per_spot = pd.DataFrame({
        "Source row index": rows,
        "Excel row number": rows.to_numpy() + 2,
    })
    if "Analysis Name" in df.columns:
        per_spot["Analysis Name"] = df.loc[rows, "Analysis Name"].to_numpy()
    per_spot[AGE_COL] = pd.to_numeric(df.loc[rows, AGE_COL], errors="coerce").to_numpy()
    if AGE_UNC_COL is not None and AGE_UNC_COL in df.columns:
        original_unc = pd.to_numeric(df.loc[rows, AGE_UNC_COL], errors="coerce")
        per_spot[AGE_UNC_COL] = original_unc.to_numpy()
        if "%" in AGE_UNC_COL or "percent" in AGE_UNC_COL.lower():
            per_spot["Age uncertainty used (Ma)"] = (
                original_unc.to_numpy() / 100 * np.abs(per_spot[AGE_COL].to_numpy())
            )
        else:
            per_spot["Age uncertainty used (Ma)"] = original_unc.to_numpy()
    per_spot[TARGET_COL] = y
    per_spot["OOF predicted residual (Ma)"] = mean_oof
    per_spot["OOF prediction SD across repeats (Ma)"] = all_oof.std(
        axis=0, ddof=1 if all_oof.shape[0] > 1 else 0
    )
    per_spot["OOF unexplained residual (Ma)"] = y - mean_oof
    per_spot["OOF predicted age (Ma)"] = REF_AGE_MA + mean_oof

    tag = safe_name(sheet)
    oof_png = os.path.join(OUT_DIR, f"{tag}_OOF_observed_vs_predicted.png")
    plot_oof(y, mean_oof, performance, oof_png)

    corr_png = os.path.join(OUT_DIR, f"{tag}_correlation_{CORR_METHOD}.png")
    correlation = correlation_outputs(
        X, f"{sheet}: numeric predictor correlations ({CORR_METHOD})", corr_png
    )

    shap_png = os.path.join(OUT_DIR, f"{tag}_SHAP_beeswarm_OOF.png")
    plot_shap(shap_oof, X, shap_png)

    pdp_dir = os.path.join(OUT_DIR, "PDPs")
    os.makedirs(pdp_dir, exist_ok=True)
    pdp_rows = []
    top_features = feature_results.loc[
        feature_results["Permutation importance (ΔR2)"] > 0, "Feature"
    ].head(N_TOP_PDP)
    for rank, feature in enumerate(top_features, 1):
        path = os.path.join(pdp_dir, f"PDP_{rank}_{safe_name(feature)}.png")
        pdp_rows.append({
            "Rank": rank, "Feature": feature, "Written": plot_pdp(importance_model, X_train, feature, path),
            "Path": path,
        })
    pdp_manifest = pd.DataFrame(pdp_rows)

    stable_real = int(feature_results.Stable.sum())
    stable_null = int(feature_results["Null stable"].sum()) if RUN_NULL_MODEL else np.nan
    setup = pd.DataFrame([{
        "Input workbook": os.path.abspath(INPUT_XLSX),
        "Worksheet": sheet,
        "Age column": AGE_COL,
        "Age uncertainty column": AGE_UNC_COL,
        "Reference age (Ma)": REF_AGE_MA,
        "Rows total": len(df),
        "Rows used": len(X),
        "Predictors used": len(features),
        "Dropped all-missing/constant predictors": ", ".join(dropped),
        "CV folds": N_SPLITS,
        "CV repeats": N_REPEATS_CV,
        "PI/PDP holdout fraction": TEST_SIZE,
        "Permutation repeats": N_REPEATS_PI,
        "PI stability bootstraps": N_BOOTSTRAP_STABILITY_PI,
        "Stability threshold": STABILITY_THRESHOLD,
        "Stable real features": stable_real,
        "Stable null features": stable_null,
        "Null shuffles": N_NULL_SHUFFLES if RUN_NULL_MODEL else 0,
        "SHAP available": HAVE_SHAP,
        "Model": "HistGradientBoostingRegressor",
        "HGB max depth": HGB_MAX_DEPTH,
        "HGB learning rate": HGB_LEARNING_RATE,
        "HGB max iterations": HGB_MAX_ITER,
        "Interpretation note": "Predictions identify associations; they are not corrected ages.",
    }])

    output_xlsx = os.path.join(OUT_DIR, f"{tag}_ML_overdispersion_results.xlsx")
    with pd.ExcelWriter(output_xlsx, engine="openpyxl") as writer:
        setup.to_excel(writer, sheet_name="Setup", index=False)
        performance.to_excel(writer, sheet_name="Performance", index=False)
        cv_repeats.to_excel(writer, sheet_name="CV_Repeats", index=False)
        per_spot.to_excel(writer, sheet_name="Per_Spot", index=False)
        feature_results.to_excel(writer, sheet_name="Feature_Results", index=False)
        group_results.to_excel(writer, sheet_name="Group_Results", index=False)
        pdp_manifest.to_excel(writer, sheet_name="PDP_Manifest", index=False)
        if not correlation.empty:
            correlation.reset_index(names="Feature").to_excel(writer, sheet_name="Correlations", index=False)
        if shap_oof is not None:
            shap_oof.reset_index(names="Source row index").to_excel(writer, sheet_name="OOF_SHAP", index=False)
        if shap_notes:
            pd.DataFrame({"Notes": shap_notes}).to_excel(writer, sheet_name="SHAP_Notes", index=False)

    ve = performance.loc[performance.Metric == "OOF variance explained (%)"].iloc[0]
    smad = performance.loc[performance.Metric == "Unexplained scaled MAD (Ma)"].iloc[0]
    print("\nCore results")
    print(f"  OOF variance explained: {ve['Real mean']:.2f} ± {ve['Real SD']:.2f}%")
    print(f"  OOF unexplained scaled MAD: {smad['Real mean']:.3f} ± {smad['Real SD']:.3f} Ma")
    print(f"  Stable real features: {stable_real}")
    if RUN_NULL_MODEL:
        print(f"  Stable null features: {stable_null}")
    print("\nOutputs")
    print(f"  Workbook: {os.path.abspath(output_xlsx)}")
    print(f"  Figures:  {os.path.abspath(OUT_DIR)}")


def main():
    """Run the analysis with a controlled numerical thread count."""
    if N_COMPUTE_THREADS is None:
        run_analysis()
    else:
        with threadpool_limits(limits=N_COMPUTE_THREADS):
            run_analysis()


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    np.seterr(all="warn")
    np.seterrcall(None)
    main()

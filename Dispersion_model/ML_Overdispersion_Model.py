#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
LA-(U-Th)/He overdispersion model
==================================================================================


Notes:
--------------------------
- 4He, 238U, and 232Th define the date and are excluded to prevent target
  leakage.
- 147Sm is kept. Its contribution to the 4He budget of FCT zircon is
  negligible (below detection in ~60% of the spots), so it cannot be used to
  correct dates through the age equation and serves only as an inclusion
  indicator.
- He pit volume is kept in the full model. Unlike 4He, U, and Th, pit volume
  alone does not define the date; it can only predict the age residual if
  volume-related errors exist. The variant ``no_pit_volume`` tests whether it
  masks other predictors.
- Correlated predictors share information. Permutation importance then
  underestimates each member, and SHAP may split credit between them. A
  group-level LOGO analysis is therefore reported.

Full code runs in ~60 min on the FCT dataset

"""

import os
import re
import warnings
from datetime import date, datetime

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import sklearn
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
INPUT_XLSX = "Ehrenfels_LA-UThHe_Supplement.xlsx"
SHEET_NAME = "S1 FCT LA-(U-Th)He"
ID_COL = "Analysis"
FILTER_COLUMN = "Used in ML model"   # None = use all rows
FILTER_VALUE = "yes"
REF_AGE_MA = 28.30
TARGET_COL = "resid_signed_ref_ma"
TARGET_LABEL = "Age residual (Ma)"
OUT_DIR = "ml_overdispersion_results"

# Model variants. Each variant uses its own date column and may drop predictors.
# A variant is skipped (with a message) if its date column is missing or empty.
VARIANTS = {
    "main": {
        "age_col": "Date (Ma)",
        "age_unc_col": "Date uncertainty, 1σ (Ma)",
        "drop_predictors": [],
        "description": "Full model: oxide normalization + depth weighting, all 33 predictors",
    },
    "no_pit_volume": {
        "age_col": "Date (Ma)",
        "age_unc_col": "Date uncertainty, 1σ (Ma)",
        "drop_predictors": ["He pit volume (µm³)", "He pit depth (µm)"],
        "description": "Full model without He pit volume and He pit depth (31 predictors)",
    },
    "no_depth_weighting": {
        "age_col": "Date, oxide normalization without depth weighting (Ma)",
        "age_unc_col": None,
        "drop_predictors": [],
        "description": "Dates without parent-source depth weighting, all 33 predictors",
    },
}
RUN_VARIANTS = ["main", "no_pit_volume", "no_depth_weighting"]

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

N_LOGO_REPEATS = 5            # repeated partitions for LOGO (paired comparison)

RUN_NULL_MODEL = True
N_NULL_SHUFFLES = 2

# Hyperparameter sensitivity (run for the first variant in RUN_VARIANTS only)
RUN_HYPERPARAMETER_SENSITIVITY = True
HYPERPARAMETER_SETS = [
    {"label": "Study settings", "max_depth": 6, "learning_rate": 0.05, "max_iter": 900},
    {"label": "scikit-learn defaults", "max_depth": None, "learning_rate": 0.1, "max_iter": 100},
    {"label": "Shallow trees", "max_depth": 3, "learning_rate": 0.05, "max_iter": 900},
    {"label": "Faster learning", "max_depth": 6, "learning_rate": 0.1, "max_iter": 300},
]

N_TOP_PDP = 4
N_TOP_SHAP = 20
PDP_GRID_N = 50
KDE_BW = 0.1
MAX_CATS_BAR = 50
CORR_METHOD = "spearman"
MIN_NUMERIC_FRAC = 0.85
SHAP_BACKGROUND_MAX = 80

HGB_MAX_DEPTH = 6
HGB_LEARNING_RATE = 0.05
HGB_MAX_ITER = 900

# Explicit predictor list (33). Order matters for exact reproducibility.
PREDICTORS = [
    "Time of He analysis", "QMS baseline (A)", "40Ar signal (A)",
    "He pit depth (µm)", "He pit volume (µm³)", "He pit volume uncertainty (%)",
    "ICP-MS pit depth (µm)", "Time of ICP-MS analysis",
    "27Al (µg/g)", "29Si (wt%)", "42Ca (µg/g)", "49Ti (µg/g)", "57Fe (µg/g)",
    "91Zr (µg/g)", "147Sm (µg/g)", "178Hf (wt%)", "208Pb (µg/g)",
    "Zircon phase (%)", "Apatite phase (%)", "Rutile phase (%)", "Al phase (%)",
    "Fe phase (%)", "Excess SiO2 (%)",
    "U zoning magnitude", "U zoning erraticness", "Th zoning magnitude",
    "Th zoning erraticness", "Ca zoning magnitude", "Ca zoning erraticness",
    "206Pb/238U age (Ma)", "207Pb/235U age (Ma)",
    "U/Pb age zoning magnitude", "U/Pb age zoning erraticness",
]

# Quantities that define the date. They must never be predictors.
LEAKAGE_COLUMNS = [
    "4He (nmol/g)",
    "238U, depth-weighted (µg/g)", "238U, 29Si internal standard (µg/g)",
    "238U, 91Zr internal standard (µg/g)",
    "238U, oxide normalization without depth weighting (µg/g)",
    "232Th, depth-weighted (µg/g)", "232Th, 29Si internal standard (µg/g)",
    "232Th, 91Zr internal standard (µg/g)",
    "232Th, oxide normalization without depth weighting (µg/g)",
    "U/Th, depth-weighted", "U/Th, 29Si internal standard",
    "U/Th, 91Zr internal standard", "U/Th, oxide normalization without depth weighting",
]

INPUT_RENAME = {
    "147Sm, depth-weighted (µg/g)": "147Sm (µg/g)",
}

GROUP_COLUMNS = {
    "Time/session": ["Time of He analysis", "Time of ICP-MS analysis"],
    "Geometry/ablation": [
        "He pit depth (µm)", "He pit volume (µm³)",
        "He pit volume uncertainty (%)", "ICP-MS pit depth (µm)",
    ],
    "QMS/He signals": ["QMS baseline (A)", "40Ar signal (A)"],
    "ICP-MS chemistry": [
        "27Al (µg/g)", "29Si (wt%)", "42Ca (µg/g)", "49Ti (µg/g)", "57Fe (µg/g)",
        "91Zr (µg/g)", "147Sm (µg/g)", "178Hf (wt%)", "208Pb (µg/g)",
    ],
    "Mineralogy fractions": [
        "Zircon phase (%)", "Apatite phase (%)", "Rutile phase (%)",
        "Al phase (%)", "Fe phase (%)", "Excess SiO2 (%)",
    ],
    "Zonation": [
        "U zoning magnitude", "U zoning erraticness",
        "Th zoning magnitude", "Th zoning erraticness",
        "Ca zoning magnitude", "Ca zoning erraticness",
    ],
    "U-Pb context": [
        "206Pb/238U age (Ma)", "207Pb/235U age (Ma)",
        "U/Pb age zoning magnitude", "U/Pb age zoning erraticness",
    ],
}


def assign_group(column):
    for group, names in GROUP_COLUMNS.items():
        if column in names:
            return group
    return "Other"


# =============================================================================
# DATA PREPARATION
# =============================================================================
def safe_name(value):
    return (re.sub(r"[^\w\-]+", "_", str(value), flags=re.UNICODE).strip("_")[:180]
            or "output")


def coerce_input_types(df, columns):
    """Convert mostly numeric object columns and recognizable datetime columns."""
    df = df.copy()
    for column in columns:
        if df[column].dtype != "object":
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
        if actual_dates >= 0.5 or "time of" in column.lower():
            parsed = pd.to_datetime(df[column], errors="coerce")
            if parsed.notna().sum() / nonempty >= 0.85:
                df[column] = parsed
    return df


def datetimes_to_seconds(X):
    X = X.copy()
    for column in X.columns:
        if is_datetime64_any_dtype(X[column]):
            dt = pd.to_datetime(X[column], errors="coerce")
            values = (dt - pd.Timestamp("1970-01-01")).dt.total_seconds()
            values.loc[dt.isna()] = np.nan
            X[column] = values.astype(float)
    return X


def build_pipeline(X, params=None):
    """Return model-ready X and the HistGradientBoosting pipeline."""
    params = params or {}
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
        max_depth=params.get("max_depth", HGB_MAX_DEPTH),
        learning_rate=params.get("learning_rate", HGB_LEARNING_RATE),
        max_iter=params.get("max_iter", HGB_MAX_ITER),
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
            "Observed σMAD (Ma)": observed_mad,
            "Unexplained σMAD (Ma)": unexplained_mad,
            "σMAD reduction (%)": reduction,
            "MAE (Ma)": float(np.mean(np.abs(unexplained))),
        })
    return pd.DataFrame(rows)


def performance_table(real, null=None):
    rows = []
    metrics = [
        ("Observed σMAD (Ma)", "Observed σMAD (Ma)", 1),
        ("OOF variance explained (%)", "OOF variance explained", 100),
        ("Unexplained σMAD (Ma)", "Unexplained σMAD (Ma)", 1),
        ("σMAD reduction (%)", "σMAD reduction (%)", 1),
        ("Mean absolute error (Ma)", "MAE (Ma)", 1),
    ]
    for label, column, factor in metrics:
        rv = real[column] * factor
        row = {"Metric": label, "Real mean": rv.mean(),
               "Real SD": rv.std(ddof=1) if len(rv) > 1 else 0.0}
        if null is not None:
            nv = null[column] * factor
            row.update({"Null mean": nv.mean(),
                        "Null SD": nv.std(ddof=1) if len(nv) > 1 else 0.0})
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
        fitted, X_test, y_test, n_repeats=N_REPEATS_PI, random_state=seed, scoring="r2"
    )
    table = pd.DataFrame({
        "Feature": X.columns,
        "Permutation importance (ΔR2)": result.importances_mean,
        "PI SD": result.importances_std,
    }).sort_values("Permutation importance (ΔR2)", ascending=False)
    return fitted, X_train, table


def bootstrap_stability(pipeline, X, y, n_bootstrap, seed):
    """Fraction of half-sample refits in which raw-feature PI is positive."""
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
                fitted, X.iloc[test], y[test], n_repeats=N_REPEATS_PI_STABILITY,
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


def logo_analysis(df_features, features, groups, y):
    """Leave-one-group-out refits over N_LOGO_REPEATS repeated partitions.

    For each partition, the full model and every reduced model use the same
    folds, and the changes are computed as paired differences. Mean and SD are
    taken over the repeated partitions.
    """
    by_group = {}
    for feature in features:
        by_group.setdefault(groups[feature], []).append(feature)

    X_all, pipe_all = build_pipeline(df_features[features])
    rows = []
    for repeat in range(N_LOGO_REPEATS):
        cv = KFold(n_splits=N_SPLITS, shuffle=True, random_state=RANDOM_STATE + repeat)
        base_pred = single_oof(pipe_all, X_all, y, cv)
        base_ve, base_mad = variance_explained(y, base_pred), scaled_mad(y - base_pred)
        for group, removed in sorted(by_group.items()):
            remaining = [c for c in features if c not in set(removed)]
            if not remaining:
                continue
            X_minus, pipe_minus = build_pipeline(df_features[remaining])
            pred = single_oof(pipe_minus, X_minus, y, cv)
            ve, smad = variance_explained(y, pred), scaled_mad(y - pred)
            rows.append({
                "Partition": repeat + 1, "Group": group, "Features removed": len(removed),
                "OOF VE, all (%)": 100 * base_ve, "OOF VE, minus group (%)": 100 * ve,
                "Loss of OOF VE (points)": 100 * (base_ve - ve),
                "Unexplained σMAD, all (Ma)": base_mad,
                "Unexplained σMAD, minus group (Ma)": smad,
                "LOGO Δ σMAD (Ma)": smad - base_mad,
            })
    per_partition = pd.DataFrame(rows)
    summary = per_partition.groupby("Group").agg(**{
        "Features removed": ("Features removed", "first"),
        "Loss of OOF VE, mean (points)": ("Loss of OOF VE (points)", "mean"),
        "Loss of OOF VE, SD (points)": ("Loss of OOF VE (points)", "std"),
        "LOGO Δ σMAD, mean (Ma)": ("LOGO Δ σMAD (Ma)", "mean"),
        "LOGO Δ σMAD, SD (Ma)": ("LOGO Δ σMAD (Ma)", "std"),
        "Partitions": ("Partition", "nunique"),
    }).reset_index().sort_values("Loss of OOF VE, mean (points)", ascending=False)
    return summary, per_partition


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


def hyperparameter_sensitivity(df_features, features, y):
    rows = []
    for setting in HYPERPARAMETER_SETS:
        X, pipe = build_pipeline(df_features[features], setting)
        _, preds = repeated_oof(pipe, X, y, RANDOM_STATE)
        metrics = repeat_metrics(y, preds)
        _, _, importance = holdout_importance(pipe, X, y, RANDOM_STATE)
        top = importance.Feature.head(4).tolist()
        rows.append({
            "Setting": setting["label"],
            "Max depth": "unlimited" if setting["max_depth"] is None else setting["max_depth"],
            "Learning rate": setting["learning_rate"],
            "Boosting iterations": setting["max_iter"],
            "OOF VE, mean (%)": 100 * metrics["OOF variance explained"].mean(),
            "OOF VE, SD (%)": 100 * metrics["OOF variance explained"].std(ddof=1),
            "Unexplained σMAD, mean (Ma)": metrics["Unexplained σMAD (Ma)"].mean(),
            "Top 4 predictors (permutation importance)": "; ".join(top),
        })
        print(f"  {setting['label']}: OOF VE {rows[-1]['OOF VE, mean (%)']:.1f}%")
    return pd.DataFrame(rows)


# =============================================================================
# PLOTS
# =============================================================================
def plot_oof(y, prediction, performance, path):
    low, high = min(y.min(), prediction.min()), max(y.max(), prediction.max())
    pad = 0.05 * (high - low if high > low else 1)
    ve = performance.loc[performance.Metric == "OOF variance explained (%)"].iloc[0]
    smad = performance.loc[performance.Metric == "Unexplained σMAD (Ma)"].iloc[0]
    fig, ax = plt.subplots(figsize=(6.5, 6))
    ax.scatter(y, prediction, s=22, alpha=0.55)
    ax.plot([low - pad, high + pad], [low - pad, high + pad], "--", color="0.4")
    ax.axhline(0, lw=0.8, color="0.6")
    ax.axvline(0, lw=0.8, color="0.6")
    ax.set(xlabel="Observed age residual (Ma)", ylabel="Mean OOF-predicted age residual (Ma)",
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
        image = ax.imshow(corr.values, aspect="auto", interpolation="nearest",
                          cmap="RdBu_r", vmin=-1, vmax=1)
        fig.colorbar(image, ax=ax, label=f"{CORR_METHOD.capitalize()} correlation")
        ax.set_xticks(range(len(corr)))
        ax.set_yticks(range(len(corr)))
        ax.set_xticklabels(corr.columns, rotation=90, fontsize=8)
        ax.set_yticklabels(corr.index, fontsize=8)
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
        shap_values[columns].to_numpy(float), display[columns], feature_names=columns,
        max_display=min(N_TOP_SHAP, len(columns)), plot_type="dot", show=False
    )
    plt.xlabel("OOF SHAP value (Ma)")
    plt.tight_layout()
    plt.savefig(path, dpi=300, bbox_inches="tight")
    plt.close()
    return True


def plot_pdp(fitted, X_ref, feature, path):
    """Numeric PDP (left axis) with the feature density (right axis, gray)."""
    if not is_numeric_dtype(X_ref[feature]):
        return False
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
    pdp_color, kde_color = "#1f4e9c", "0.55"
    fig, ax = plt.subplots(figsize=(7.5, 4.8))
    ax2 = ax.twinx()
    try:
        from scipy.stats import gaussian_kde
        kde = gaussian_kde(values, bw_method=KDE_BW)
        xs = np.linspace(low, high, 300)
        density = kde(xs)
        density /= density.max() if density.max() > 0 else 1
        ax2.fill_between(xs, 0, density, color=kde_color, alpha=0.25, lw=0)
    except Exception:
        pass
    ax2.set_ylim(0, 1.05)
    ax2.set_ylabel("Normalized density", color=kde_color)
    ax2.tick_params(axis="y", colors=kde_color)
    ax.set_zorder(ax2.get_zorder() + 1)
    ax.patch.set_visible(False)
    ax.plot(grid, means, lw=2, color=pdp_color)
    ax.set_xlabel(feature)
    ax.set_ylabel("Predicted age residual (Ma)", color=pdp_color)
    ax.tick_params(axis="y", colors=pdp_color)
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return True


# =============================================================================
# MAIN
# =============================================================================
def load_input():
    workbook = pd.ExcelFile(INPUT_XLSX, engine="openpyxl")
    sheet = SHEET_NAME if SHEET_NAME is not None else workbook.sheet_names[0]
    if sheet not in workbook.sheet_names:
        raise KeyError(f"Worksheet {sheet!r} not found. Available: {workbook.sheet_names}")
    df = pd.read_excel(INPUT_XLSX, sheet_name=sheet, engine="openpyxl")
    df.columns = [str(c).strip() for c in df.columns]
    df = df.rename(columns=INPUT_RENAME)
    n_total = len(df)
    if FILTER_COLUMN is not None:
        df = df[df[FILTER_COLUMN].astype(str).str.strip().str.lower() == str(FILTER_VALUE).lower()]
    df = df.reset_index(drop=True)
    missing = [c for c in PREDICTORS if c not in df.columns]
    if missing:
        raise KeyError(f"Predictors missing from the input: {missing}")
    leak = sorted(set(PREDICTORS) & set(LEAKAGE_COLUMNS))
    if leak:
        raise ValueError(f"Age-defining columns listed as predictors: {leak}")
    df = coerce_input_types(df, PREDICTORS)
    return df, sheet, n_total


def run_variant(name, df, sheet, n_total):
    spec = VARIANTS[name]
    age_col, unc_col = spec["age_col"], spec["age_unc_col"]
    if age_col not in df.columns or pd.to_numeric(df[age_col], errors="coerce").notna().sum() < N_SPLITS:
        print(f"\nVariant {name!r} skipped: date column {age_col!r} is missing or empty.")
        return None

    out_dir = os.path.join(OUT_DIR, name)
    os.makedirs(out_dir, exist_ok=True)
    print(f"\n=== Variant {name}: {spec['description']}")

    target = pd.to_numeric(df[age_col], errors="coerce") - REF_AGE_MA
    rows = df.index[target.notna()]
    y = target.loc[rows].to_numpy(float)
    candidates = [c for c in PREDICTORS if c not in spec["drop_predictors"]]
    features = [c for c in candidates if df.loc[rows, c].notna().any()
                and df.loc[rows, c].nunique(dropna=True) > 1]
    dropped = sorted(set(candidates) - set(features))
    df_features = df.loc[rows, features]
    X, pipeline = build_pipeline(df_features)
    groups = {feature: assign_group(feature) for feature in features}
    print(f"Rows used: {len(X)}; predictors: {len(features)}")

    print(f"Repeated OOF: {N_REPEATS_CV} x {N_SPLITS} folds")
    mean_oof, all_oof = repeated_oof(pipeline, X, y, RANDOM_STATE)
    real_metrics = repeat_metrics(y, all_oof)
    real_metrics.insert(0, "Source", "Real targets")
    real_metrics.insert(1, "Shuffle", np.nan)

    print("Permutation importance and PDP model")
    importance_model, X_train, importance = holdout_importance(pipeline, X, y, RANDOM_STATE)

    print(f"Bootstrap stability: {N_BOOTSTRAP_STABILITY_PI} refits")
    stability = bootstrap_stability(pipeline, X, y, N_BOOTSTRAP_STABILITY_PI, RANDOM_STATE)

    print(f"LOGO: {N_LOGO_REPEATS} repeated partitions")
    logo, logo_partitions = logo_analysis(df_features, features, groups, y)

    print("OOF SHAP" if HAVE_SHAP else "SHAP unavailable; continuing without it")
    cv = KFold(n_splits=N_SPLITS, shuffle=True, random_state=RANDOM_STATE)
    shap_oof, shap_notes = raw_shap_oof(pipeline, X, y, cv)

    null_metrics, null_stability = None, None
    if RUN_NULL_MODEL:
        print(f"Null model: {N_NULL_SHUFFLES} shuffled targets")
        null_metrics, null_stability = null_model(pipeline, X, y)
        null_metrics.insert(0, "Source", "Shuffled targets")

    performance = performance_table(real_metrics, null_metrics)
    cv_repeats = pd.concat([real_metrics, null_metrics], ignore_index=True) \
        if null_metrics is not None else real_metrics

    feature_results = importance.merge(stability, on="Feature", how="left")
    feature_results.insert(1, "Group", feature_results.Feature.map(groups))
    if shap_oof is not None:
        shap_summary = shap_oof.abs().mean().rename("Mean |OOF SHAP| (Ma)") \
            .rename_axis("Feature").reset_index()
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

    group_pi = feature_results.groupby("Group", as_index=False).agg(**{
        "Number of features": ("Feature", "count"),
        "Total permutation importance (ΔR2)": ("Permutation importance (ΔR2)", "sum"),
        "Stable features": ("Stable", "sum"),
    })
    group_results = group_pi.merge(logo, on="Group", how="outer") \
        .sort_values("Loss of OOF VE, mean (points)", ascending=False)

    per_spot = pd.DataFrame({"Input row": rows + 2})
    if ID_COL in df.columns:
        per_spot[ID_COL] = df.loc[rows, ID_COL].to_numpy()
    per_spot[age_col] = pd.to_numeric(df.loc[rows, age_col], errors="coerce").to_numpy()
    if unc_col is not None and unc_col in df.columns:
        per_spot[unc_col] = pd.to_numeric(df.loc[rows, unc_col], errors="coerce").to_numpy()
    per_spot[TARGET_LABEL] = y
    per_spot["OOF predicted residual (Ma)"] = mean_oof
    per_spot["OOF prediction SD across repeats (Ma)"] = all_oof.std(axis=0, ddof=1)
    per_spot["OOF unexplained residual (Ma)"] = y - mean_oof

    plot_oof(y, mean_oof, performance, os.path.join(out_dir, "OOF_observed_vs_predicted.png"))
    correlation = correlation_outputs(
        X, f"Predictor correlations ({CORR_METHOD})",
        os.path.join(out_dir, f"correlation_{CORR_METHOD}.png"))
    plot_shap(shap_oof, X, os.path.join(out_dir, "SHAP_beeswarm_OOF.png"))
    pdp_dir = os.path.join(out_dir, "PDPs")
    os.makedirs(pdp_dir, exist_ok=True)
    pdp_rows = []
    top = feature_results.loc[feature_results["Permutation importance (ΔR2)"] > 0, "Feature"].head(N_TOP_PDP)
    for rank, feature in enumerate(top, 1):
        path = os.path.join(pdp_dir, f"PDP_{rank}_{safe_name(feature)}.png")
        pdp_rows.append({"Rank": rank, "Feature": feature,
                         "Written": plot_pdp(importance_model, X_train, feature, path),
                         "Path": path})

    setup = pd.DataFrame([{
        "Variant": name,
        "Description": spec["description"],
        "Input workbook": os.path.basename(INPUT_XLSX),
        "Worksheet": sheet,
        "Rows in sheet": n_total,
        "Rows passing filter": len(df),
        "Rows used": len(X),
        "Date column": age_col,
        "Reference age (Ma)": REF_AGE_MA,
        "Predictors used": len(features),
        "Predictors removed for this variant": ", ".join(spec["drop_predictors"]),
        "Dropped all-missing/constant predictors": ", ".join(dropped),
        "CV folds × repeats": f"{N_SPLITS} × {N_REPEATS_CV}",
        "PI/PDP holdout fraction": TEST_SIZE,
        "Permutation repeats": N_REPEATS_PI,
        "Stability refits (half samples)": N_BOOTSTRAP_STABILITY_PI,
        "Stability threshold": STABILITY_THRESHOLD,
        "Stable real features": int(feature_results.Stable.sum()),
        "Stable null features": int(feature_results["Null stable"].sum()) if RUN_NULL_MODEL else np.nan,
        "LOGO partitions": N_LOGO_REPEATS,
        "Null shuffles": N_NULL_SHUFFLES if RUN_NULL_MODEL else 0,
        "Model": "HistGradientBoostingRegressor",
        "HGB max depth": HGB_MAX_DEPTH,
        "HGB learning rate": HGB_LEARNING_RATE,
        "HGB max iterations": HGB_MAX_ITER,
        "Random state": RANDOM_STATE,
        "scikit-learn version": sklearn.__version__,
        "SHAP version": getattr(shap, "__version__", "not installed"),
        "numpy / pandas versions": f"{np.__version__} / {pd.__version__}",
    }])

    output_xlsx = os.path.join(out_dir, f"ML_results_{name}.xlsx")
    with pd.ExcelWriter(output_xlsx, engine="openpyxl") as writer:
        setup.T.reset_index().rename(columns={"index": "Setting", 0: "Value"}) \
            .to_excel(writer, sheet_name="Setup", index=False)
        performance.to_excel(writer, sheet_name="Performance", index=False)
        cv_repeats.to_excel(writer, sheet_name="CV_Repeats", index=False)
        per_spot.to_excel(writer, sheet_name="Per_Spot", index=False)
        feature_results.to_excel(writer, sheet_name="Feature_Results", index=False)
        group_results.to_excel(writer, sheet_name="Group_Results", index=False)
        logo_partitions.to_excel(writer, sheet_name="LOGO_Partitions", index=False)
        pd.DataFrame(pdp_rows).to_excel(writer, sheet_name="PDP_Manifest", index=False)
        if not correlation.empty:
            correlation.reset_index(names="Feature").to_excel(writer, sheet_name="Correlations", index=False)
        if shap_oof is not None:
            shap_out = shap_oof.copy()
            if ID_COL in df.columns:
                shap_out.insert(0, ID_COL, df.loc[rows, ID_COL].to_numpy())
            shap_out.to_excel(writer, sheet_name="OOF_SHAP", index=False)
        if shap_notes:
            pd.DataFrame({"Notes": shap_notes}).to_excel(writer, sheet_name="SHAP_Notes", index=False)

    ve = performance.loc[performance.Metric == "OOF variance explained (%)"].iloc[0]
    smad = performance.loc[performance.Metric == "Unexplained σMAD (Ma)"].iloc[0]
    print(f"OOF variance explained: {ve['Real mean']:.2f} ± {ve['Real SD']:.2f}%")
    print(f"Unexplained σMAD: {smad['Real mean']:.3f} ± {smad['Real SD']:.3f} Ma")
    print(f"Workbook: {os.path.abspath(output_xlsx)}")
    return {"df_features": df_features, "features": features, "y": y}


def run_analysis():
    os.makedirs(OUT_DIR, exist_ok=True)
    df, sheet, n_total = load_input()
    print(f"Input: {os.path.abspath(INPUT_XLSX)} [{sheet}]; rows after filter: {len(df)} of {n_total}")
    first = None
    for name in RUN_VARIANTS:
        result = run_variant(name, df, sheet, n_total)
        first = first or result
    if RUN_HYPERPARAMETER_SENSITIVITY and first is not None:
        print("\n=== Hyperparameter sensitivity (first variant)")
        table = hyperparameter_sensitivity(first["df_features"], first["features"], first["y"])
        table.to_excel(os.path.join(OUT_DIR, "Hyperparameter_sensitivity.xlsx"), index=False)


def main():
    if N_COMPUTE_THREADS is None:
        run_analysis()
    else:
        with threadpool_limits(limits=N_COMPUTE_THREADS):
            run_analysis()


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    main()

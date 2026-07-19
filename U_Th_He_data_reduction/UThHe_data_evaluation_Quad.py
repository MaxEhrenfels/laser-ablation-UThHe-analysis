#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Data reduction script for He measurements on Quad:

- Reads header format:
  Line 1: Analysis Number
  Line 2: Analysis Type
  Line 3: Analysis Name (e.g. 'Q-4153_ B-239')
  Line 4: Date (mm/dd/yy)
  Line 5: Time (HH:MM or HH:MM:SS)

- Data columns (after '&'):
  1: time (s)
  2: mass 2
  3: mass 3
  4: mass 4
  5: mass 5.5 (baseline)
  6: placeholder
  7: placeholder
  8: mass 40
  (all in 1e-12 A)

Processing:
- Linear regression vs time for each mass, iterative outlier removal.
- Baseline correction using mass 5.5.
- HD overlap correction on 3He using Mass2 and HD/H = 0.0033.
- 4He/3He and 3He/4He ratios with uncertainty propagation.
- 3He delivery depletion correction for all analyses using Q_DT and a per-analysis 3He shot index.
- Blank correction in 4/3 ratio space between bracketed blanks.
- Quantification of 4He (ncc) using blank-corrected 4/3 ratios and a Q tank with depletion Q_DT,
  parsing Q shot number from 'Q-4153_ B-239'.

Outputs one Excel file with three sheets:
- "Quad data"         : raw intercepts, baseline-corrected signals, HD-corrected 3He, ratios, 3He shot index.
- "Blank corrected"  : non-blank analyses with blank-corrected ratios.
- "Quantified"       : quantification (4He in ncc) for bracketed samples/standards.
"""

import os
import re
from datetime import datetime

import numpy as np
import pandas as pd
import tkinter as tk
from tkinter import filedialog
from statsmodels.nonparametric.smoothers_lowess import lowess


### Globals #######################################

# Q tank information
Q_3014_ncc = 6.601          # starting amount (ncc)
Q_3014_unc_ncc = 0.014      # uncertainty in starting amount (ncc)

# Depletion factor per shot for both Q and 3He
Q_DT = 0.999928894

# Analysis type labels as they appear in line 2 of the header
name_analysis_type_blank = 'LineBlank'
name_analysis_type_tank = 'Standard'
name_analysis_type_sample = 'Xlaser'   # samples, but quantification will work on any non-blank, non-standard

# Number of initial data lines to skip after '&'
lines_to_skip = 0

# Regression-based outlier removal
SIGMA_THRESHOLD = 3         # residuals beyond this sigma are removed
THRESHOLD_SIGMA = 0.1       # for hybrid interpolation

# Reference-signal interpolation settings
# Valid choices: 'loess', 'linear', 'global_linear', 'global_average'
INTERPOLATION_METHOD = 'loess'

# LOESS settings
LOESS_FRAC = 0.4
LOESS_IT = 2
LOESS_MIN_POINTS = 3
LOESS_MC_N = 1000
LOESS_MC_RANDOM_SEED = 42

# HD/H ratio for overlap correction at mass 3
HD_over_H = 0.0033

###################################################


def iterative_regression_filter(df, x_col='Time_s', y_col='Signal',
                                sigma_threshold=SIGMA_THRESHOLD,
                                max_iter=10, tol=1e-3):
    """
    Iterative linear regression with residual-based outlier rejection.
    Returns a filtered DataFrame with columns [x_col, y_col].
    """
    filtered_df = df[[x_col, y_col]].dropna().copy()

    for _ in range(max_iter):
        if len(filtered_df) < 3:
            break

        x = filtered_df[x_col].to_numpy()
        y = filtered_df[y_col].to_numpy()

        coeffs = np.polyfit(x, y, 1)
        model = np.poly1d(coeffs)
        residuals = y - model(x)
        std_res = np.std(residuals)
        if std_res == 0:
            break

        mask = np.abs(residuals) <= sigma_threshold * std_res
        new_filtered_df = filtered_df[mask]

        # If nothing changed, stop
        if len(new_filtered_df) == len(filtered_df):
            break

        filtered_df = new_filtered_df

    return filtered_df


def interpolate_blank_signal(blank1_val, blank1_unc,
                             blank2_val, blank2_unc,
                             time1, time2, time_current,
                             threshold_sigma=THRESHOLD_SIGMA):
    """
    Hybrid interpolation between two signals (values + uncertainties) in time:

    If the two values are similar within threshold_sigma * sigma_combined,
    use inverse-variance weighted average.
    Otherwise, linearly interpolate in time.

    Returns: (interpolated_value, interpolated_uncertainty)
    """
    # Time weight
    if time2 == time1:
        w = 0.5
    else:
        w = (time2 - time_current) / (time2 - time1)

    # Similarity test
    delta = abs(blank2_val - blank1_val)
    combined_sigma = np.sqrt(blank1_unc**2 + blank2_unc**2)

    if combined_sigma > 0 and delta <= threshold_sigma * combined_sigma:
        # Inverse-variance weighted average
        inv_var_1 = 1.0 / (blank1_unc**2)
        inv_var_2 = 1.0 / (blank2_unc**2)
        interpolated_val = (blank1_val * inv_var_1 + blank2_val * inv_var_2) / (inv_var_1 + inv_var_2)
    else:
        # Linear interpolation
        interpolated_val = blank1_val + (1 - w) * (blank2_val - blank1_val)

    # "Soft" uncertainty
    interpolated_unc = np.sqrt(w * blank1_unc**2 + (1 - w) * blank2_unc**2)

    return interpolated_val, interpolated_unc


# ---------- LOESS helpers ----------------------------------------------------

def datetime_series_to_seconds(datetime_series, reference_time=None):
    datetime_series = pd.to_datetime(datetime_series)
    if reference_time is None:
        reference_time = datetime_series.min()
    seconds = (datetime_series - reference_time).dt.total_seconds().to_numpy(dtype=float)
    return seconds, reference_time


def build_loess_model(reference_df, value_col, uncertainty_col,
                      frac=LOESS_FRAC, it=LOESS_IT):
    """Build one LOESS model for a specified isotope signal."""
    model_df = reference_df[
        ['Date and Time of Analysis', value_col, uncertainty_col]
    ].dropna(subset=['Date and Time of Analysis', value_col]).copy()
    model_df.sort_values('Date and Time of Analysis', inplace=True)

    x_ref, reference_time = datetime_series_to_seconds(
        model_df['Date and Time of Analysis']
    )
    y_ref = model_df[value_col].to_numpy(dtype=float)
    uncertainty_ref = model_df[uncertainty_col].to_numpy(dtype=float)

    loess_fit = lowess(y_ref, x_ref, frac=frac, it=it, return_sorted=True)

    return {
        'reference_time': reference_time,
        'x_ref': x_ref,
        'y_ref': y_ref,
        'uncertainty_ref': uncertainty_ref,
        'x_fit': loess_fit[:, 0],
        'y_fit': loess_fit[:, 1],
        'frac': frac,
        'it': it,
    }


def predict_loess(model, target_times):
    target_times = pd.to_datetime(pd.Series(target_times))
    x_target = (
        target_times - model['reference_time']
    ).dt.total_seconds().to_numpy(dtype=float)

    return np.interp(
        x_target,
        model['x_fit'],
        model['y_fit'],
        left=np.nan,
        right=np.nan,
    )


def predict_loess_uncertainty_mc(model, target_times, n_mc=LOESS_MC_N,
                                 seed=LOESS_MC_RANDOM_SEED):
    """Propagate reference-point uncertainties through LOESS by Monte Carlo."""
    target_times = pd.to_datetime(pd.Series(target_times))
    x_target = (
        target_times - model['reference_time']
    ).dt.total_seconds().to_numpy(dtype=float)

    uncertainty_ref = np.asarray(model['uncertainty_ref'], dtype=float)
    uncertainty_safe = np.where(
        np.isfinite(uncertainty_ref) & (uncertainty_ref >= 0),
        uncertainty_ref,
        0.0,
    )

    rng = np.random.default_rng(seed)
    predictions = np.full((n_mc, len(x_target)), np.nan, dtype=float)

    for iteration in range(n_mc):
        y_simulated = model['y_ref'] + rng.normal(
            0.0, uncertainty_safe, size=len(model['y_ref'])
        )
        fit = lowess(
            y_simulated,
            model['x_ref'],
            frac=model['frac'],
            it=model['it'],
            return_sorted=True,
        )
        predictions[iteration, :] = np.interp(
            x_target, fit[:, 0], fit[:, 1], left=np.nan, right=np.nan
        )

    return np.nanstd(predictions, axis=0, ddof=1)

# ---------- Global-reference helpers ----------------------------------------

def build_global_reference_model(reference_df, value_col, uncertainty_col, method):
    """Build a global linear-fit or global-average reference model."""
    model_df = reference_df[
        ['Date and Time of Analysis', value_col, uncertainty_col]
    ].dropna(subset=['Date and Time of Analysis', value_col]).copy()
    model_df.sort_values('Date and Time of Analysis', inplace=True)

    x_ref, reference_time = datetime_series_to_seconds(
        model_df['Date and Time of Analysis']
    )
    y_ref = model_df[value_col].to_numpy(dtype=float)
    uncertainty_ref = model_df[uncertainty_col].to_numpy(dtype=float)

    method = method.lower()
    if method == 'global_linear':
        if len(y_ref) < 2:
            raise ValueError('Global linear interpolation requires at least two reference analyses.')
        coefficients = np.polyfit(x_ref, y_ref, 1)
    elif method == 'global_average':
        valid_unc = np.isfinite(uncertainty_ref) & (uncertainty_ref > 0)
        if valid_unc.any():
            weights = np.zeros_like(uncertainty_ref, dtype=float)
            weights[valid_unc] = 1.0 / uncertainty_ref[valid_unc]**2
            average = np.sum(weights * y_ref) / np.sum(weights)
        else:
            average = np.nanmean(y_ref)
        coefficients = np.array([0.0, average], dtype=float)
    else:
        raise ValueError(f'Unsupported global reference method: {method!r}')

    return {
        'method': method,
        'reference_time': reference_time,
        'x_ref': x_ref,
        'y_ref': y_ref,
        'uncertainty_ref': uncertainty_ref,
        'coefficients': coefficients,
    }


def predict_global_reference(model, target_times):
    target_times = pd.to_datetime(pd.Series(target_times))
    x_target = (
        target_times - model['reference_time']
    ).dt.total_seconds().to_numpy(dtype=float)
    return np.polyval(model['coefficients'], x_target)


def predict_global_reference_uncertainty_mc(
        model, target_times, n_mc=LOESS_MC_N, seed=LOESS_MC_RANDOM_SEED):
    """Propagate reference-point uncertainties through a global model."""
    target_times = pd.to_datetime(pd.Series(target_times))
    x_target = (
        target_times - model['reference_time']
    ).dt.total_seconds().to_numpy(dtype=float)

    uncertainty_ref = np.asarray(model['uncertainty_ref'], dtype=float)
    uncertainty_safe = np.where(
        np.isfinite(uncertainty_ref) & (uncertainty_ref >= 0),
        uncertainty_ref,
        0.0,
    )

    rng = np.random.default_rng(seed)
    predictions = np.full((n_mc, len(x_target)), np.nan, dtype=float)

    for iteration in range(n_mc):
        y_simulated = model['y_ref'] + rng.normal(
            0.0, uncertainty_safe, size=len(model['y_ref'])
        )

        if model['method'] == 'global_linear':
            coefficients = np.polyfit(model['x_ref'], y_simulated, 1)
            predictions[iteration, :] = np.polyval(coefficients, x_target)
        else:
            valid_unc = np.isfinite(uncertainty_ref) & (uncertainty_ref > 0)
            if valid_unc.any():
                weights = np.zeros_like(uncertainty_ref, dtype=float)
                weights[valid_unc] = 1.0 / uncertainty_ref[valid_unc]**2
                average = np.sum(weights * y_simulated) / np.sum(weights)
            else:
                average = np.nanmean(y_simulated)
            predictions[iteration, :] = average

    return np.nanstd(predictions, axis=0, ddof=1)


# ---------- Q-tank helpers ---------------------------------------------------

def parse_q_split_number(analysis_name):
    """Extract the Q shot number from labels such as 'Q-4153_ B-239'."""
    match = re.search(r'Q-(\d+)', str(analysis_name))
    if match:
        return int(match.group(1))

    digits = ''.join(ch for ch in str(analysis_name) if ch.isdigit())
    return int(digits) if digits else 1025


def get_preceding_q_ncc(q_reference_df, time_current):
    """Use the most recent preceding Q shot to determine depleted tank amount."""
    preceding = q_reference_df[
        q_reference_df['Date and Time of Analysis'] <= time_current
    ]
    if preceding.empty:
        return np.nan

    q_split_num = parse_q_split_number(preceding.iloc[-1]['Analysis Name'])
    return Q_3014_ncc * (Q_DT ** (q_split_num - 1025))


def linear_regression(time, signal):
    """
    Simple linear regression of signal vs. time.
    Returns intercept at t=0, and half the std of residuals as uncertainty.
    """
    time = np.asarray(time)
    signal = np.asarray(signal)
    coeffs = np.polyfit(time, signal, 1)
    model = np.poly1d(coeffs)
    residuals = signal - model(time)
    uncertainty = np.std(residuals) * 0.5
    return model(0.0), uncertainty


def process_file(file_path):
    """
    Read one SFT file with the new header and data structure.

    Header:
      line 1: Analysis Number
      line 2: Analysis Type
      line 3: Analysis Name
      line 4: Date (mm/dd/yy)
      line 5: Time (HH:MM or HH:MM:SS)

    Data (after '&'):
      col 1: time (s)
      col 2: mass 2
      col 3: mass 3
      col 4: mass 4
      col 5: mass 5.5 (baseline)
      col 8: mass 40
    """
    with open(file_path, 'r') as f:
        header = {}

        line1 = f.readline().strip()
        line2 = f.readline().strip()
        line3 = f.readline().strip()
        line4 = f.readline().strip()
        line5 = f.readline().strip()

        header['Analysis Number'] = line1
        header['Analysis Type'] = line2
        header['Analysis Name'] = line3

        date_str = line4.strip()
        time_str = line5.strip()
        combined_dt = f"{date_str} {time_str}"

        # Support HH:MM and HH:MM:SS
        if len(time_str.split(':')) == 2:
            dt = datetime.strptime(combined_dt, "%m/%d/%y %H:%M")
        else:
            dt = datetime.strptime(combined_dt, "%m/%d/%y %H:%M:%S")

        header['Date and Time of Analysis'] = dt

        # Skip until '&'
        for line in f:
            if line.strip() == '&':
                break

        # Read numeric data
        data = []
        for line in f:
            line = line.strip()
            if not line:
                continue
            values = line.split('\t')
            if len(values) < 8:
                continue

            time_s = float(values[0])
            mass2 = float(values[1])
            mass3 = float(values[2])
            mass4 = float(values[3])
            mass5_5 = float(values[4])
            # values[5], values[6] are placeholders
            mass40 = float(values[7])

            data.append([time_s, mass2, mass3, mass4, mass5_5, mass40])

    df = pd.DataFrame(data, columns=['Time_s', 'Mass2', 'Mass3', 'Mass4', 'Mass5_5', 'Mass40'])

    # Skip initial transient lines, if requested
    if lines_to_skip > 0:
        df = df.iloc[lines_to_skip:].reset_index(drop=True)

    return header, df


def compute_mass_signals(df):
    """
    For one analysis (one file), compute:

    - Intercepts and uncertainties for Mass2, Mass3, Mass4, Mass5_5, Mass40.
    - Baseline correction using Mass5_5.
    - HD-overlap-corrected 3He.
    - 4He/3He and 3He/4He ratios with uncertainty.

    Returns a dict to merge into the header row.
    """
    results = {}

    def intercept_for_mass(col_name, label):
        sub = df[['Time_s', col_name]].dropna().copy()
        if len(sub) < 3:
            results[f'{label} (A)'] = np.nan
            results[f'{label} Uncertainty (A)'] = np.nan
            return

        filtered = iterative_regression_filter(sub, x_col='Time_s', y_col=col_name)
        if len(filtered) < 3:
            results[f'{label} (A)'] = np.nan
            results[f'{label} Uncertainty (A)'] = np.nan
            return

        intercept, unc = linear_regression(filtered['Time_s'], filtered[col_name])
        results[f'{label} (A)'] = intercept
        results[f'{label} Uncertainty (A)'] = unc

    # Intercepts for all masses
    intercept_for_mass('Mass2', '2He')
    intercept_for_mass('Mass3', '3He')
    intercept_for_mass('Mass4', '4He')
    intercept_for_mass('Mass5_5', 'Baseline')
    intercept_for_mass('Mass40', '40Ar')

    baseline = results.get('Baseline (A)', np.nan)
    baseline_unc = results.get('Baseline Uncertainty (A)', np.nan)

    def baseline_correct(label):
        val = results.get(f'{label} (A)', np.nan)
        unc = results.get(f'{label} Uncertainty (A)', np.nan)
        if any(np.isnan(x) for x in [val, unc, baseline, baseline_unc]):
            results[f'{label} bc (A)'] = np.nan
            results[f'{label} bc Unc (A)'] = np.nan
        else:
            bc = val - baseline
            bc_unc = np.sqrt(unc**2 + baseline_unc**2)
            results[f'{label} bc (A)'] = bc
            results[f'{label} bc Unc (A)'] = bc_unc

    for mass_label in ['2He', '3He', '4He', '40Ar']:
        baseline_correct(mass_label)

    # HD overlap correction on 3He using 2He_bc
    two_bc = results.get('2He bc (A)', np.nan)
    two_bc_unc = results.get('2He bc Unc (A)', np.nan)
    three_bc = results.get('3He bc (A)', np.nan)
    three_bc_unc = results.get('3He bc Unc (A)', np.nan)

    if any(np.isnan(x) for x in [two_bc, two_bc_unc, three_bc, three_bc_unc]):
        results['3He HD corr (A)'] = np.nan
        results['3He HD corr Unc (A)'] = np.nan
    else:
        hd_contrib = HD_over_H * two_bc
        hd_contrib_unc = HD_over_H * two_bc_unc
        three_hd = three_bc - hd_contrib
        three_hd_unc = np.sqrt(three_bc_unc**2 + hd_contrib_unc**2)
        results['3He HD corr (A)'] = three_hd
        results['3He HD corr Unc (A)'] = three_hd_unc

    # 4He/3He and 3He/4He ratios
    four_bc = results.get('4He bc (A)', np.nan)
    four_bc_unc = results.get('4He bc Unc (A)', np.nan)
    three_hd = results.get('3He HD corr (A)', np.nan)
    three_hd_unc = results.get('3He HD corr Unc (A)', np.nan)

    if any(np.isnan(x) for x in [four_bc, four_bc_unc, three_hd, three_hd_unc]) or three_hd == 0:
        results['4He/3He'] = np.nan
        results['4He/3He Unc'] = np.nan
        results['3He/4He'] = np.nan
        results['3He/4He Unc'] = np.nan
    else:
        R43 = four_bc / three_hd
        rel_unc_4 = four_bc_unc / four_bc
        rel_unc_3 = three_hd_unc / three_hd
        R43_unc = abs(R43) * np.sqrt(rel_unc_4**2 + rel_unc_3**2)

        results['4He/3He'] = R43
        results['4He/3He Unc'] = R43_unc

        R34 = 1.0 / R43
        R34_unc = R43_unc / (R43**2)

        results['3He/4He'] = R34
        results['3He/4He Unc'] = R34_unc

    return results


def correct_blanks_linear(combined_df):
    """
    Uses LineBlanks to blank-correct the 4He/3He ratio in time between
    bracketing blanks, then derives the blank-corrected 3He/4He by inversion.

    For each non-blank analysis j between two blanks:
      R43_corr = R43_sample - R43_blank(interpolated in time)

    Returns a DataFrame containing only non-blank analyses.
    """
    corrected_cols = list(combined_df.columns) + [
        '4He/3He blank corr',
        '4He/3He blank corr Unc',
        '3He/4He blank corr',
        '3He/4He blank corr Unc'
    ]
    corrected_df = pd.DataFrame(columns=corrected_cols)

    blank_indices = combined_df[combined_df['Analysis Type'] == name_analysis_type_blank].index

    for i in range(len(blank_indices) - 1):
        blank1_idx = blank_indices[i]
        blank2_idx = blank_indices[i + 1]

        R43_1 = combined_df.at[blank1_idx, '4He/3He']
        R43_2 = combined_df.at[blank2_idx, '4He/3He']
        R43_1_unc = combined_df.at[blank1_idx, '4He/3He Unc']
        R43_2_unc = combined_df.at[blank2_idx, '4He/3He Unc']

        time1 = combined_df.at[blank1_idx, 'Date and Time of Analysis']
        time2 = combined_df.at[blank2_idx, 'Date and Time of Analysis']

        for j in range(blank1_idx + 1, blank2_idx):
            if combined_df.at[j, 'Analysis Type'] == name_analysis_type_blank:
                continue

            corrected_row = combined_df.iloc[j].copy()
            time_current = combined_df.at[j, 'Date and Time of Analysis']

            if any(np.isnan(x) for x in [R43_1, R43_2, R43_1_unc, R43_2_unc]):
                R43_corr = np.nan
                R43_corr_unc = np.nan
                R34_corr = np.nan
                R34_corr_unc = np.nan
            else:
                # Interpolate blank ratio in 4/3 space
                interp_R43, interp_R43_unc = interpolate_blank_signal(
                    R43_1, R43_1_unc,
                    R43_2, R43_2_unc,
                    time1, time2, time_current
                )

                sample_R43 = combined_df.at[j, '4He/3He']
                sample_R43_unc = combined_df.at[j, '4He/3He Unc']

                if any(np.isnan(x) for x in [sample_R43, sample_R43_unc, interp_R43, interp_R43_unc]):
                    R43_corr = np.nan
                    R43_corr_unc = np.nan
                    R34_corr = np.nan
                    R34_corr_unc = np.nan
                else:
                    # Subtract blank in 4/3 space
                    R43_corr = sample_R43 - interp_R43
                    R43_corr_unc = np.sqrt(sample_R43_unc**2 + interp_R43_unc**2)

                    if R43_corr == 0:
                        R34_corr = np.nan
                        R34_corr_unc = np.nan
                    else:
                        R34_corr = 1.0 / R43_corr
                        R34_corr_unc = R43_corr_unc / (R43_corr**2)

            corrected_row['4He/3He blank corr'] = R43_corr
            corrected_row['4He/3He blank corr Unc'] = R43_corr_unc
            corrected_row['3He/4He blank corr'] = R34_corr
            corrected_row['3He/4He blank corr Unc'] = R34_corr_unc

            corrected_df = pd.concat(
                [corrected_df, pd.DataFrame([corrected_row])],
                ignore_index=True
            )

    return corrected_df


def correct_blanks_loess(combined_df):
    corrected_cols = list(combined_df.columns) + [
        '4He/3He blank corr',
        '4He/3He blank corr Unc',
        '3He/4He blank corr',
        '3He/4He blank corr Unc'
    ]

    blank_df = combined_df[
        combined_df['Analysis Type'] == name_analysis_type_blank
    ].copy()

    if len(blank_df) < LOESS_MIN_POINTS:
        return correct_blanks_linear(combined_df)

    valid_rows = combined_df[
        (combined_df['Analysis Type'] != name_analysis_type_blank) &
        (combined_df['Date and Time of Analysis'] >= blank_df['Date and Time of Analysis'].min()) &
        (combined_df['Date and Time of Analysis'] <= blank_df['Date and Time of Analysis'].max())
    ].copy()

    if valid_rows.empty:
        return pd.DataFrame(columns=corrected_cols)

    model = build_loess_model(blank_df, '4He/3He', '4He/3He Unc')
    predicted = predict_loess(model, valid_rows['Date and Time of Analysis'])
    predicted_uncertainty = predict_loess_uncertainty_mc(
        model,
        valid_rows['Date and Time of Analysis'],
        seed=LOESS_MC_RANDOM_SEED,
    )

    corrected_rows = []
    for position, (_, row) in enumerate(valid_rows.iterrows()):
        corrected_row = row.copy()
        sample_R43 = row['4He/3He']
        sample_R43_unc = row['4He/3He Unc']
        interp_R43 = predicted[position]
        interp_R43_unc = (
            predicted_uncertainty[position]
            if np.isfinite(predicted_uncertainty[position]) else 0.0
        )

        if any(pd.isna(x) for x in [sample_R43, sample_R43_unc, interp_R43, interp_R43_unc]):
            R43_corr = np.nan
            R43_corr_unc = np.nan
            R34_corr = np.nan
            R34_corr_unc = np.nan
        else:
            R43_corr = sample_R43 - interp_R43
            R43_corr_unc = np.sqrt(sample_R43_unc**2 + interp_R43_unc**2)

            if R43_corr == 0:
                R34_corr = np.nan
                R34_corr_unc = np.nan
            else:
                R34_corr = 1.0 / R43_corr
                R34_corr_unc = R43_corr_unc / (R43_corr**2)

        corrected_row['4He/3He blank corr'] = R43_corr
        corrected_row['4He/3He blank corr Unc'] = R43_corr_unc
        corrected_row['3He/4He blank corr'] = R34_corr
        corrected_row['3He/4He blank corr Unc'] = R34_corr_unc
        corrected_rows.append(corrected_row)

    return pd.DataFrame(corrected_rows, columns=corrected_cols).reset_index(drop=True)


def correct_blanks_global(combined_df, method):
    corrected_cols = list(combined_df.columns) + [
        '4He/3He blank corr',
        '4He/3He blank corr Unc',
        '3He/4He blank corr',
        '3He/4He blank corr Unc'
    ]

    blank_df = combined_df[
        combined_df['Analysis Type'] == name_analysis_type_blank
    ].copy().sort_values('Date and Time of Analysis')

    minimum_points = 2 if method == 'global_linear' else 1
    if len(blank_df) < minimum_points:
        print(f'Not enough blank analyses for {method}; using point-to-point interpolation.')
        return correct_blanks_linear(combined_df)

    valid_rows = combined_df[
        combined_df['Analysis Type'] != name_analysis_type_blank
    ].copy()

    if valid_rows.empty:
        return pd.DataFrame(columns=corrected_cols)

    model = build_global_reference_model(
        blank_df, '4He/3He', '4He/3He Unc', method
    )
    predicted = predict_global_reference(
        model, valid_rows['Date and Time of Analysis']
    )
    predicted_uncertainty = predict_global_reference_uncertainty_mc(
        model,
        valid_rows['Date and Time of Analysis'],
        seed=LOESS_MC_RANDOM_SEED + 20,
    )

    corrected_rows = []
    for position, (_, row) in enumerate(valid_rows.iterrows()):
        corrected_row = row.copy()
        sample_R43 = row['4He/3He']
        sample_R43_unc = row['4He/3He Unc']
        interp_R43 = predicted[position]
        interp_R43_unc = (
            predicted_uncertainty[position]
            if np.isfinite(predicted_uncertainty[position]) else 0.0
        )

        if any(pd.isna(x) for x in [sample_R43, sample_R43_unc, interp_R43, interp_R43_unc]):
            R43_corr = np.nan
            R43_corr_unc = np.nan
            R34_corr = np.nan
            R34_corr_unc = np.nan
        else:
            R43_corr = sample_R43 - interp_R43
            R43_corr_unc = np.sqrt(sample_R43_unc**2 + interp_R43_unc**2)

            if R43_corr == 0:
                R34_corr = np.nan
                R34_corr_unc = np.nan
            else:
                R34_corr = 1.0 / R43_corr
                R34_corr_unc = R43_corr_unc / (R43_corr**2)

        corrected_row['4He/3He blank corr'] = R43_corr
        corrected_row['4He/3He blank corr Unc'] = R43_corr_unc
        corrected_row['3He/4He blank corr'] = R34_corr
        corrected_row['3He/4He blank corr Unc'] = R34_corr_unc
        corrected_rows.append(corrected_row)

    return pd.DataFrame(corrected_rows, columns=corrected_cols).reset_index(drop=True)


def correct_blanks(combined_df, interpolation_method=INTERPOLATION_METHOD):
    method = interpolation_method.lower()
    if method == 'loess':
        return correct_blanks_loess(combined_df)
    if method == 'linear':
        return correct_blanks_linear(combined_df)
    if method in ('global_linear', 'global_average'):
        return correct_blanks_global(combined_df, method)
    raise ValueError(
        f'Unknown INTERPOLATION_METHOD {interpolation_method!r}. Valid choices are '
        "'loess', 'linear', 'global_linear', and 'global_average'."
    )


def quantify_data_linear(blank_corr_df):
    """
    Quantify 4He (ncc) for non-blank analyses using blank-corrected
    4He/3He ratios and the Q tank.

    Q shot number is parsed from the Analysis Name pattern 'Q-4153_ B-239'.

    Returns a DataFrame with all columns from blank_corr_df plus:
    - Q_ncc
    - 4He (ncc)
    - 4He Uncertainty (ncc)
    """
    quantified_cols = list(blank_corr_df.columns) + [
        'Q_ncc',
        '4He (ncc)',
        '4He Uncertainty (ncc)'
    ]
    quantified_df = pd.DataFrame(columns=quantified_cols)

    Q_indices = blank_corr_df[blank_corr_df['Analysis Type'] == name_analysis_type_tank].index

    for i in range(len(Q_indices) - 1):
        Q1_idx = Q_indices[i]
        Q2_idx = Q_indices[i + 1]

        R_std_1 = blank_corr_df.at[Q1_idx, '4He/3He blank corr']
        R_std_2 = blank_corr_df.at[Q2_idx, '4He/3He blank corr']
        R_std_1_unc = blank_corr_df.at[Q1_idx, '4He/3He blank corr Unc']
        R_std_2_unc = blank_corr_df.at[Q2_idx, '4He/3He blank corr Unc']

        time1 = blank_corr_df.at[Q1_idx, 'Date and Time of Analysis']
        time2 = blank_corr_df.at[Q2_idx, 'Date and Time of Analysis']

        # Parse Q shot number from 'Q-4153_ B-239'
        name_Q1 = str(blank_corr_df.at[Q1_idx, 'Analysis Name'])
        match = re.search(r'Q-(\d+)', name_Q1)
        if match:
            Q_split_num = int(match.group(1))
        else:
            # fallback: any digits or 1025
            digits = ''.join(ch for ch in name_Q1 if ch.isdigit())
            Q_split_num = int(digits) if digits else 1025

        # Q tank depletion at this shot
        Q_ncc = Q_3014_ncc * (Q_DT ** (Q_split_num - 1025))

        for j in range(Q1_idx + 1, Q2_idx):
            if blank_corr_df.at[j, 'Analysis Type'] == name_analysis_type_tank:
                continue

            row = blank_corr_df.iloc[j].copy()
            time_current = blank_corr_df.at[j, 'Date and Time of Analysis']

            if any(np.isnan(x) for x in [R_std_1, R_std_2, R_std_1_unc, R_std_2_unc]):
                N4 = np.nan
                N4_unc = np.nan
            else:
                # Interpolate std 4/3 ratio in time
                R_std_int, R_std_int_unc = interpolate_blank_signal(
                    R_std_1, R_std_1_unc,
                    R_std_2, R_std_2_unc,
                    time1, time2, time_current
                )

                R_samp = row['4He/3He blank corr']
                R_samp_unc = row['4He/3He blank corr Unc']

                if any(np.isnan(x) for x in [R_std_int, R_std_int_unc, R_samp, R_samp_unc]) or R_std_int == 0 or R_samp == 0:
                    N4 = np.nan
                    N4_unc = np.nan
                else:
                    N4 = (R_samp / R_std_int) * Q_ncc

                    rel_samp = R_samp_unc / R_samp
                    rel_std = R_std_int_unc / R_std_int
                    rel_Q = Q_3014_unc_ncc / Q_ncc

                    N4_unc = abs(N4) * np.sqrt(rel_samp**2 + rel_std**2 + rel_Q**2)

            row['Q_ncc'] = Q_ncc
            row['4He (ncc)'] = N4
            row['4He Uncertainty (ncc)'] = N4_unc

            quantified_df = pd.concat(
                [quantified_df, pd.DataFrame([row])],
                ignore_index=True
            )

    return quantified_df


def quantify_data_loess(blank_corr_df):
    quantified_cols = list(blank_corr_df.columns) + [
        'Q_ncc',
        '4He (ncc)',
        '4He Uncertainty (ncc)'
    ]

    q_df = blank_corr_df[
        blank_corr_df['Analysis Type'] == name_analysis_type_tank
    ].copy().sort_values('Date and Time of Analysis')

    if len(q_df) < LOESS_MIN_POINTS:
        return quantify_data_linear(blank_corr_df)

    valid_rows = blank_corr_df[
        (blank_corr_df['Analysis Type'] != name_analysis_type_tank) &
        (blank_corr_df['Date and Time of Analysis'] >= q_df['Date and Time of Analysis'].min()) &
        (blank_corr_df['Date and Time of Analysis'] <= q_df['Date and Time of Analysis'].max())
    ].copy()

    if valid_rows.empty:
        return pd.DataFrame(columns=quantified_cols)

    model = build_loess_model(
        q_df, '4He/3He blank corr', '4He/3He blank corr Unc'
    )
    predicted = predict_loess(model, valid_rows['Date and Time of Analysis'])
    predicted_uncertainty = predict_loess_uncertainty_mc(
        model,
        valid_rows['Date and Time of Analysis'],
        seed=LOESS_MC_RANDOM_SEED + 10,
    )

    quantified_rows = []
    for position, (_, row) in enumerate(valid_rows.iterrows()):
        row = row.copy()
        time_current = row['Date and Time of Analysis']
        Q_ncc = get_preceding_q_ncc(q_df, time_current)
        if not np.isfinite(Q_ncc):
            continue

        R_std_int = predicted[position]
        R_std_int_unc = (
            predicted_uncertainty[position]
            if np.isfinite(predicted_uncertainty[position]) else 0.0
        )
        R_samp = row['4He/3He blank corr']
        R_samp_unc = row['4He/3He blank corr Unc']

        if (
            any(pd.isna(x) for x in [Q_ncc, R_std_int, R_std_int_unc, R_samp, R_samp_unc]) or
            R_std_int == 0 or R_samp == 0
        ):
            N4 = np.nan
            N4_unc = np.nan
        else:
            N4 = (R_samp / R_std_int) * Q_ncc

            rel_samp = R_samp_unc / R_samp
            rel_std = R_std_int_unc / R_std_int
            rel_Q = Q_3014_unc_ncc / Q_ncc

            N4_unc = abs(N4) * np.sqrt(rel_samp**2 + rel_std**2 + rel_Q**2)

        row['Q_ncc'] = Q_ncc
        row['4He (ncc)'] = N4
        row['4He Uncertainty (ncc)'] = N4_unc
        quantified_rows.append(row)

    return pd.DataFrame(quantified_rows, columns=quantified_cols).reset_index(drop=True)


def quantify_data_global(blank_corr_df, method):
    quantified_cols = list(blank_corr_df.columns) + [
        'Q_ncc',
        '4He (ncc)',
        '4He Uncertainty (ncc)'
    ]

    q_df = blank_corr_df[
        blank_corr_df['Analysis Type'] == name_analysis_type_tank
    ].copy().sort_values('Date and Time of Analysis')

    minimum_points = 2 if method == 'global_linear' else 1
    if len(q_df) < minimum_points:
        print(f'Not enough standard analyses for {method}; using point-to-point interpolation.')
        return quantify_data_linear(blank_corr_df)

    valid_rows = blank_corr_df[
        blank_corr_df['Analysis Type'] != name_analysis_type_tank
    ].copy()

    if valid_rows.empty:
        return pd.DataFrame(columns=quantified_cols)

    model = build_global_reference_model(
        q_df, '4He/3He blank corr', '4He/3He blank corr Unc', method
    )
    predicted = predict_global_reference(
        model, valid_rows['Date and Time of Analysis']
    )
    predicted_uncertainty = predict_global_reference_uncertainty_mc(
        model,
        valid_rows['Date and Time of Analysis'],
        seed=LOESS_MC_RANDOM_SEED + 30,
    )

    quantified_rows = []
    for position, (_, row) in enumerate(valid_rows.iterrows()):
        row = row.copy()
        time_current = row['Date and Time of Analysis']
        Q_ncc = get_preceding_q_ncc(q_df, time_current)
        if not np.isfinite(Q_ncc):
            continue

        R_std_int = predicted[position]
        R_std_int_unc = (
            predicted_uncertainty[position]
            if np.isfinite(predicted_uncertainty[position]) else 0.0
        )
        R_samp = row['4He/3He blank corr']
        R_samp_unc = row['4He/3He blank corr Unc']

        if (
            any(pd.isna(x) for x in [Q_ncc, R_std_int, R_std_int_unc, R_samp, R_samp_unc]) or
            R_std_int == 0 or R_samp == 0
        ):
            N4 = np.nan
            N4_unc = np.nan
        else:
            N4 = (R_samp / R_std_int) * Q_ncc

            rel_samp = R_samp_unc / R_samp
            rel_std = R_std_int_unc / R_std_int
            rel_Q = Q_3014_unc_ncc / Q_ncc

            N4_unc = abs(N4) * np.sqrt(rel_samp**2 + rel_std**2 + rel_Q**2)

        row['Q_ncc'] = Q_ncc
        row['4He (ncc)'] = N4
        row['4He Uncertainty (ncc)'] = N4_unc
        quantified_rows.append(row)

    return pd.DataFrame(quantified_rows, columns=quantified_cols).reset_index(drop=True)


def quantify_data(blank_corr_df, interpolation_method=INTERPOLATION_METHOD):
    method = interpolation_method.lower()
    if method == 'loess':
        return quantify_data_loess(blank_corr_df)
    if method == 'linear':
        return quantify_data_linear(blank_corr_df)
    if method in ('global_linear', 'global_average'):
        return quantify_data_global(blank_corr_df, method)
    raise ValueError(
        f'Unknown INTERPOLATION_METHOD {interpolation_method!r}. Valid choices are '
        "'loess', 'linear', 'global_linear', and 'global_average'."
    )


# ----------------------- Main script -----------------------

if __name__ == "__main__":
    # Tkinter root (hidden)
    root = tk.Tk()
    root.withdraw()

    # File selection
    file_paths = filedialog.askopenfilenames(
        title="Select SFT files",
        filetypes=[("Text files", "*.txt")]
    )

    combined_results = pd.DataFrame()

    if file_paths:
        for file_path in file_paths:
            header_info, data_df = process_file(file_path)
            signal_results = compute_mass_signals(data_df)
            row = {**header_info, **signal_results}
            combined_results = pd.concat(
                [combined_results, pd.DataFrame([row])],
                ignore_index=True
            )

    if not combined_results.empty:
        # Sort chronologically so shot order follows time, not file dialog order
        combined_results = combined_results.sort_values('Date and Time of Analysis').reset_index(drop=True)

        # 3He delivery / depletion correction: assign a 3He shot index
        combined_results['Shot3_index'] = np.arange(len(combined_results), dtype=int)
        ref_shot = combined_results['Shot3_index'].min()
        delta_shots = combined_results['Shot3_index'] - ref_shot

        three_factor = np.power(Q_DT, delta_shots)

        # Apply 3He depletion correction to 4He/3He and its uncertainty
        mask = combined_results['4He/3He'].notna()
        combined_results.loc[mask, '4He/3He'] = (
            combined_results.loc[mask, '4He/3He'] * three_factor[mask]
        )
        combined_results.loc[mask, '4He/3He Unc'] = (
            combined_results.loc[mask, '4He/3He Unc'] * three_factor[mask]
        )

        # Recompute 3He/4He and uncertainty from corrected 4He/3He
        mask = combined_results['4He/3He'].notna()
        R43 = combined_results.loc[mask, '4He/3He']
        R43_unc = combined_results.loc[mask, '4He/3He Unc']

        combined_results.loc[mask, '3He/4He'] = 1.0 / R43
        combined_results.loc[mask, '3He/4He Unc'] = R43_unc / (R43**2)

        # Blank correction in 4/3 space, then quantification
        corrected_results = correct_blanks(combined_results)
        quantified_results = quantify_data(corrected_results)

        # Save Excel
        root.update()
        excel_file_path = filedialog.asksaveasfilename(
            defaultextension=".xlsx",
            filetypes=[("Excel files", "*.xlsx")],
            title="Save results as"
        )

        if not excel_file_path:
            print("File saving canceled.")
        else:
            with pd.ExcelWriter(excel_file_path, engine='openpyxl', mode='w') as writer:
                combined_results.to_excel(writer, sheet_name="Quad data", index=False)
                corrected_results.to_excel(writer, sheet_name="Blank corrected", index=False)
                quantified_results.to_excel(writer, sheet_name="Quantified", index=False)

            print(f"Data exported to Excel successfully at {excel_file_path}.")
    else:
        print("No files processed.")

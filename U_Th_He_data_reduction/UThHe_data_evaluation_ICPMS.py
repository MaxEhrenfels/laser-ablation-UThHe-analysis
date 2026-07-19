#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Laser-ablation ICP-MS data reduction for zircon U-Th-Sm-(Pb) analyses.

Purpose
-------
This script reduces time-resolved FIN2 ICP-MS files for zircon analyses used
with laser-ablation (U-Th)/He and U-Pb workflows. It calculates baseline-
corrected concentration profiles, applies session-standard calibration,
optionally corrects downhole fractionation, summarizes U, Th, and Sm
concentrations, calculates selected U-Pb ratios/ages for GJ-1 calibration, and
exports a master Excel workbook plus diagnostic profile plots.

Basic use
---------
1. Place all FIN2 files from the mass spectrometer output in a common folder.
2. Check the settings in the USER CONFIGURATION section below. These control
   concentration calculation, Zr treatment, downhole correction, uncertainty
   propagation, zonation metrics, and optional weighted parent concentrations.
3. Run the script:

       python UThHe_data_evaluation_ICPMS_publication_ready.py

4. When prompted, select the FIN2 files, then optionally select a metadata
   Excel file (primarily used to read in the ICP-MS pit depths), and finally select an output folder.
5. The script writes a master Excel workbook and, depending on the switches
   below, diagnostic plots for standards, downhole correction, and sample
   concentration profiles.

Expected file naming
--------------------
- Standards (e.g. NIST 610) must start with the value of STANDARD_NAME_START.
- GJ-1 zircon standards (or any other standard used for U-Pb) must start with the value of GJ1_NAME_START.
- Files whose names start with prefixes in EXCLUDE_FROM_UNKNOWNS are skipped as
  unknowns.
- All other FIN2 files are treated as unknown sample analyses.

Main outputs
------------
- Master_Results_Zircon_Weighted.xlsx: sample results, baselines, and GJ-1
  calibration summaries.
- Individual PNG profile plots for each sample.
- Optional standard-profile and sample-derived downhole-correction plots.

"""
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import os
import json
from datetime import datetime
from openpyxl import Workbook
from openpyxl.utils.dataframe import dataframe_to_rows
from PyQt5.QtWidgets import QApplication, QFileDialog
import sys

# ----------------------------------------------------------------------
# CONSTANTS & CONFIGURATION
# ----------------------------------------------------------------------

# ======================================================================
# USER CONFIGURATION
# ======================================================================
# Edit the settings in this section. Valid text choices are listed directly
# above each variable. The script validates these choices at startup.

# ----------------------------------------------------------------------
# 1. FINAL U/Th CONCENTRATION REPORTED IN THE MASTER RESULTS
# ----------------------------------------------------------------------
# Valid choices:
#   "average"        = arithmetic mean over the full ICP-MS signal window.
#   "average_cutoff" = arithmetic mean from the surface to
#                      (He-pit depth + alpha-ejection distance).
#   "weighted"       = parent-source-weighted concentration calculated with
#                      the reverse-Monte-Carlo depth kernel. This also requires
#                      ENABLE_PARENT_WEIGHTED_CONC = True.
PARENT_CONC_SUMMARY_METHOD = "average"
ZIRCON_ALPHA_EJECTION_DISTANCE_UM = 25.0

# Generate parent-source-weighted U, Th, and Sm concentrations and uncertainties.
# Set to False when these outputs are not needed because kernel simulation is slow.
ENABLE_PARENT_WEIGHTED_CONC = False
KERNEL_N_PARENT_DECAYS_PER_CHAIN = 200000  # More decays = smoother kernel, slower run.
KERNEL_Z_BIN_WIDTH = 0.25                  # Kernel depth-bin width in micrometres.
KERNEL_RNG_SEED = 12345                    # Fixed seed for reproducible kernels.

# ----------------------------------------------------------------------
# 2. CONCENTRATION CALCULATION
# ----------------------------------------------------------------------
# Valid choices:
#   "stoichiometric"        = multiphase 100 wt% normalization.
#   "si_internal_standard"  = Si internal standard using ideal zircon Si.
#   "zr_internal_standard"  = Zr internal standard using ideal zircon Zr.
CONCENTRATION_METHOD = "stoichiometric"

# Zr treatment. Choose exactly one method:
#   "none"                = use the measured Zr signal without either correction.
#   "si_minus_hf"         = ignore measured Zr and calculate Zr from molar Si - Hf.
#                           This cannot be used with
#                           CONCENTRATION_METHOD = "zr_internal_standard".
#   "nist96_mo_overlap"   = use measured Zr, but correct only the NIST 610
#                           96Zr calibration signal for the estimated 96Mo overlap.
#                           This option has no effect when the measured Zr channel
#                           is not mass 96.
#
# Because this is one selector, Si-Hf replacement and the NIST 96Mo-overlap
# correction can never be applied in the same run.
ZR_HANDLING_METHOD = "none"

# Parameters used only when ZR_HANDLING_METHOD = "nist96_mo_overlap".
NIST_MO_PPM = 417
ABUND_96ZR = 0.0280
ABUND_96MO = 0.1667

# Multiplies all final concentrations by 1 / CONCENTRATION_FACTOR.
# Keep at 1 unless a deliberate global scaling is required.
CONCENTRATION_FACTOR = 1

# ----------------------------------------------------------------------
# 3. TIME WINDOWS AND SIGNAL CLEANING
# ----------------------------------------------------------------------
# Times are seconds on the FIN2 time axis.
BASELINE_START = 0
BASELINE_END = 20.5
SIGNAL_START = 22
SIGNAL_END_DEFAULT = 81.5

# Rolling median/MAD spike removal.
ENABLE_MAD_CLEANING = True
MAD_THRESHOLD = 5       # Larger values reject fewer points.
ROLLING_WINDOW = 10     # Number of points in the centered rolling window.

# ----------------------------------------------------------------------
# 4. STANDARD-PROFILE AND GJ-1 CALIBRATION
# ----------------------------------------------------------------------
# Currently implemented choice for both variables:
#   "average_poly" = average all standard profiles, then fit one polynomial.
SENSITIVITY_INTERPOLATION_METHOD = "average_poly"
GJ1_FRACTIONATION_METHOD = "average_poly"
STANDARD_PROFILE_AVG_POLY_ORDER = 6
SAVE_STANDARD_DEBUG_PLOTS = True  # If True, save plots showing NIST/GJ-1 standard profiles, their average profile, and the fitted polynomial.

# Replace the first and/or last point of exported final concentration profiles
# with the mean of the two adjacent points. This suppresses endpoint artifacts.
FIX_FINAL_PROFILE_ENDPOINTS = True
FINAL_PROFILE_FIX_FIRST_POINT = True
FINAL_PROFILE_FIX_LAST_POINT = True

# Filename prefixes used to identify standards.
STANDARD_NAME_START = "NIST610"
GJ1_NAME_START = "GJ1"
EXCLUDE_FROM_UNKNOWNS = ["NIST610", "GJ1"]

# GJ-1 and isotope constants used for U-Pb calibration.
GJ1_AGE_MA = 601.7
U238_U235_RATIO = 137.818

# ----------------------------------------------------------------------
# 5. DOWNHOLE FRACTIONATION CORRECTION
# ----------------------------------------------------------------------
# A SINGLE selector controls the correction, so predefined and sample-derived
# curves can never be applied simultaneously.
#
# Valid choices:
#   "none"           = do not apply a downhole correction.
#   "predefined"     = use DOWNHOLE_POLY_COEFFS below. These curves were
#                      derived previously from homogeneous zircon analyses.
#   "sample_profile" = derive one session-specific curve for each element from
#                      the unknown/sample analyses in the current run. Each
#                      sample profile is normalized to its near-surface value,
#                      the normalized profiles are combined pointwise, and an
#                      anchored polynomial is fitted to the combined profile.
DOWNHOLE_CORRECTION_METHOD = "sample_profile"

# Settings used only when DOWNHOLE_CORRECTION_METHOD = "sample_profile".
# Valid choices: "median" (matches the spinel script) or "mean".
SAMPLE_DOWNHOLE_PROFILE_STATISTIC = "median"
SAMPLE_DOWNHOLE_N_SURFACE_POINTS = 5
SAMPLE_DOWNHOLE_MIN_SPOTS_PER_ELEMENT = 4
SAMPLE_DOWNHOLE_MIN_NONZERO_FRACTION = 0.50
SAMPLE_DOWNHOLE_POLY_ORDER = 6
SAMPLE_DOWNHOLE_EXCLUDE_PREFIXES = ()  # Example: ("Test", "BadRun")

# Stabilize the combined sample profile before polynomial fitting.
FIX_SAMPLE_DOWNHOLE_PROFILE_ENDPOINTS = True
SAMPLE_DOWNHOLE_FIX_FIRST_POINT = True
SAMPLE_DOWNHOLE_FIX_LAST_POINT = True
SAVE_DOWNHOLE_DEBUG_PLOTS = True  # If True, save an overview plot of sample-derived downhole-correction profiles and polynomial fits.

# Predefined correction curves. Each polynomial is
#   fractionation(x) = 1 + c1*x + c2*x^2 + c3*x^3,
# where x is fractional signal-window depth from 0 to 1.
# The selected correction factor multiplies sensitivity before concentration
# calculation: concentration = CPS / (sensitivity * correction_factor).
DOWNHOLE_POLY_COEFFS = {
    "Al27":  [-0.65700227, +1.50840139, -0.89977249],
    "Ca42":  [+0.16216009, +4.07085469, -2.25800689],
    "Hf178": [-0.16756261, +0.06859138, +0.03213863],
    "Pb208": [+0.56387542, -1.76414300, +1.14392837],
    "Si29":  [+0.38893526, -0.26478551, +0.02553139],
    "Sm147": [+0.89747766, +0.28255503, -0.15407065],
    "Th232": [-0.30977709, +0.29734532, -0.11914119],
    "Ti49":  [-0.09137787, +0.17378284, -0.12685840],
    "U238":  [-0.01556737, -0.17909174, +0.07000839],
    "Zr91":  [-0.16880948, +0.09899043, +0.00082377],
}

# ----------------------------------------------------------------------
# 6. UNCERTAINTY MODEL
# ----------------------------------------------------------------------
# Valid choices:
#   "mssd" = legacy 2SE from point-to-point concentration scatter.
#   "mc"   = bootstrap/Monte-Carlo propagation of baseline, signal noise,
#            and interpolated-sensitivity uncertainty.
UNCERTAINTY_METHOD = "mc"
MC_N_REPLICATES = 300
MC_RANDOM_SEED = 12345
MC_INCLUDE_SIGNAL_NOISE = True
MC_INCLUDE_SENSITIVITY_UNCERTAINTY = True

# ----------------------------------------------------------------------
# 7. ZONATION METRICS
# ----------------------------------------------------------------------
# Valid choices:
#   "mssd"  = segment at jumps larger than a multiple of analytical noise.
#   "equal" = split the profile into N_SEGMENTS_ZONATION equal sections.
ZONATION_METHOD = "mssd"
ZONATION_SIGMA_THRESHOLD = 3.0
ZONATION_MIN_SEGMENT_PTS = 5
N_SEGMENTS_ZONATION = 10

# ----------------------------------------------------------------------
# 8. OUTPUT UNITS
# ----------------------------------------------------------------------
# Channels listed here are written as wt%; all other concentrations are ppm.
OUTPUT_WTPCT = {"Si29", "Zr91", "Hf178"}

# ======================================================================
# SCIENTIFIC CONSTANTS AND LOOKUP TABLES
# ======================================================================

# Molar masses (g/mol)
MOLAR_MASS = {
    "Si29": 28.085, "Ca42": 40.078, "Ti49": 47.867, "Zr91": 91.224,
    "Sm147": 150.360, "Hf178": 178.490, "Pb206": 207.200, "Th232": 232.038,
    "U238": 238.029, "U235": 238.029,
    "Al27": 26.982, "Fe57": 55.845, "La139": 138.905, "P31": 30.97
}

# STOICHIOMETRIC FACTORS (Mass Oxide / Mass Element)
COMPONENT_FACTORS = {
    "Si": 60.08 / 28.085,    # SiO2
    "Zr": 123.22 / 91.224,   # ZrO2
    "Hf": 210.49 / 178.49,   # HfO2
    "Ti": 79.86 / 47.867,    # TiO2
    "Al": 101.96 / (2 * 26.982), # Al2O3
    "Fe": 159.69 / (2 * 55.845), # Fe2O3
    "Ca": 504.3 / (5 * 40.078),  # Apatite
    "Th": 264.04 / 232.038,  # ThO2
    "U": 270.03 / 238.029,   # UO2
    "Sm": 348.72 / (2*150.36), # Sm2O3
    "Pb": 223.20 / 207.2,      # PbO
}
DEFAULT_FACTOR = 1.2 

# PHASE DEFINITIONS
PHASE_GROUPS = {
    "Zircon_Pct": ["Si", "Zr", "Hf", "U", "Th", "Pb"], 
    "Apatite_Pct": ["Ca", "P"],
    "Rutile_Pct": ["Ti"],
    "Al_Phase_Pct": ["Al"],
    "Fe_Phase_Pct": ["Fe"],
}

# EXCESS SiO2 CALCULATION
# Maximum plausible moles of Si consumed per mole of each element.
# Uses the most Si-rich mineral plausible for each phase to give a
# conservative (minimum) estimate of free/excess SiO2.
#   Zr, Hf: 1  (zircon/hafnon ZrSiO4 — stoichiometric)
#   Ti:     1  (titanite CaTiSiO5 — max Si consumer for Ti)
#   Al:     3  (alkali feldspar NaAlSi3O8 — max Si consumer for Al)
#   All others: 0  (apatite, oxides, monazite — no structural Si)
MAX_SI_PER_MOL = {
    "Zr": 1.0,
    "Hf": 1.0,
    "Ti": 1.0,
    "Al": 3.0,
}
M_SIO2 = 60.08  # g/mol, used for Excess SiO2 mass conversion

# NIST 610 concentrations (ppm) — Jochum et al. 2011
NIST_610_CONC = {
    "Si29": 327180, "Ca42": 82144, "Ti49": 452, "Zr91": 448,
    "Sm147": 453, "Hf178": 435, "Pb206": 426, "Th232": 457.2, "U238": 461.5, "U235": 461.5,
    "Al27": 19680, "Fe57": 457, "La139": 457
}

# Ideal stoichiometric zircon (ZrSiO4) internal-standard concentrations
OXYGEN_ATOMIC_MASS = 15.999
ZIRCON_FORMULA_MASS = MOLAR_MASS["Zr91"] + MOLAR_MASS["Si29"] + 4.0 * OXYGEN_ATOMIC_MASS
IDEAL_ZIRCON_INTERNAL_STANDARD_PPM = {
    "Si": 1_000_000.0 * MOLAR_MASS["Si29"] / ZIRCON_FORMULA_MASS,
    "Zr": 1_000_000.0 * MOLAR_MASS["Zr91"] / ZIRCON_FORMULA_MASS,
}

# GSC concentrations
gsc_concentrations = {
    "Si29": 24.77,  # wt%
    "Ca43": 5.10,   # wt%
    "Ti46": 0.84,   # wt%
    "Fe57": 10.65,  # wt%
    "Th232": 4.9,   # ppm 
    "U238": 4.9     # ppm 
}

# ----------------------------------------------------------------------
# HELPER FUNCTIONS
# ----------------------------------------------------------------------

def validate_configuration():
    """Validate user-editable choices before any files are selected."""
    valid_choices = {
        "PARENT_CONC_SUMMARY_METHOD": ({"average", "average_cutoff", "weighted"}, PARENT_CONC_SUMMARY_METHOD),
        "CONCENTRATION_METHOD": ({"stoichiometric", "si_internal_standard", "zr_internal_standard"}, CONCENTRATION_METHOD),
        "ZR_HANDLING_METHOD": ({"none", "si_minus_hf", "nist96_mo_overlap"}, ZR_HANDLING_METHOD),
        "SENSITIVITY_INTERPOLATION_METHOD": ({"average_poly"}, SENSITIVITY_INTERPOLATION_METHOD),
        "GJ1_FRACTIONATION_METHOD": ({"average_poly"}, GJ1_FRACTIONATION_METHOD),
        "DOWNHOLE_CORRECTION_METHOD": ({"none", "predefined", "sample_profile"}, DOWNHOLE_CORRECTION_METHOD),
        "SAMPLE_DOWNHOLE_PROFILE_STATISTIC": ({"median", "mean"}, SAMPLE_DOWNHOLE_PROFILE_STATISTIC),
        "UNCERTAINTY_METHOD": ({"mssd", "mc"}, UNCERTAINTY_METHOD),
        "ZONATION_METHOD": ({"mssd", "equal"}, ZONATION_METHOD),
    }
    for variable_name, (allowed, value) in valid_choices.items():
        normalized = str(value).lower()
        if normalized not in allowed:
            choices = ", ".join(f'"{choice}"' for choice in sorted(allowed))
            raise ValueError(f"{variable_name}={value!r} is invalid. Choose one of: {choices}.")

    if BASELINE_END <= BASELINE_START:
        raise ValueError("BASELINE_END must be greater than BASELINE_START.")
    if SIGNAL_END_DEFAULT <= SIGNAL_START:
        raise ValueError("SIGNAL_END_DEFAULT must be greater than SIGNAL_START.")
    if ROLLING_WINDOW < 2:
        raise ValueError("ROLLING_WINDOW must be at least 2.")
    if MAD_THRESHOLD <= 0:
        raise ValueError("MAD_THRESHOLD must be greater than 0.")
    if str(PARENT_CONC_SUMMARY_METHOD).lower() == "weighted" and not ENABLE_PARENT_WEIGHTED_CONC:
        raise ValueError(
            'PARENT_CONC_SUMMARY_METHOD="weighted" requires ENABLE_PARENT_WEIGHTED_CONC=True.'
        )
    if (
        str(CONCENTRATION_METHOD).lower() == "zr_internal_standard"
        and str(ZR_HANDLING_METHOD).lower() == "si_minus_hf"
    ):
        raise ValueError(
            'CONCENTRATION_METHOD="zr_internal_standard" cannot be combined with '
            'ZR_HANDLING_METHOD="si_minus_hf", because the measured Zr signal would be replaced.'
        )
    if str(UNCERTAINTY_METHOD).lower() == "mc" and MC_N_REPLICATES < 2:
        raise ValueError("MC_N_REPLICATES must be at least 2 when UNCERTAINTY_METHOD='mc'.")
    if SAMPLE_DOWNHOLE_N_SURFACE_POINTS < 1:
        raise ValueError("SAMPLE_DOWNHOLE_N_SURFACE_POINTS must be at least 1.")
    if SAMPLE_DOWNHOLE_MIN_SPOTS_PER_ELEMENT < 1:
        raise ValueError("SAMPLE_DOWNHOLE_MIN_SPOTS_PER_ELEMENT must be at least 1.")
    if not 0 < SAMPLE_DOWNHOLE_MIN_NONZERO_FRACTION <= 1:
        raise ValueError("SAMPLE_DOWNHOLE_MIN_NONZERO_FRACTION must be in the interval (0, 1].")
    if SAMPLE_DOWNHOLE_POLY_ORDER < 1:
        raise ValueError("SAMPLE_DOWNHOLE_POLY_ORDER must be at least 1.")


def using_si_derived_zr():
    """Return True when measured Zr is replaced by Zr calculated from Si minus Hf on a molar basis."""
    return str(ZR_HANDLING_METHOD).lower() == "si_minus_hf"


def using_nist96_mo_overlap_correction():
    """Return True when the NIST 610 96Zr calibration signal is corrected for estimated 96Mo overlap."""
    return str(ZR_HANDLING_METHOD).lower() == "nist96_mo_overlap"



def downhole_correction_enabled():
    """Return True when any downhole fractionation correction method is selected."""
    return str(DOWNHOLE_CORRECTION_METHOD).lower() != "none"


def using_predefined_downhole_correction():
    """Return True when predefined downhole polynomial correction curves are selected."""
    return str(DOWNHOLE_CORRECTION_METHOD).lower() == "predefined"


def using_sample_profile_downhole_correction():
    """Return True when downhole correction curves are derived from the current sample session."""
    return str(DOWNHOLE_CORRECTION_METHOD).lower() == "sample_profile"

def extract_timestamp(file_path):
    """Read the acquisition timestamp from a FIN2 file header and return it as a datetime object."""
    try:
        with open(file_path, 'r') as f:
            lines = f.readlines()
            if len(lines) < 2: return None
            raw = lines[1].strip()
            return datetime.strptime(raw, "%A, %B %d, %Y %H:%M:%S")
    except Exception as e:
        print(f"Error reading timestamp from {os.path.basename(file_path)}: {e}")
        return datetime.now() 

def clean_signal_series(series, window=ROLLING_WINDOW, threshold=MAD_THRESHOLD):
    """Apply optional rolling-median/MAD outlier filtering to one trace."""
    cleaned = series.copy()
    if not ENABLE_MAD_CLEANING:
        return cleaned
    if window is None or threshold is None or window < 2 or threshold <= 0:
        return cleaned
    if len(cleaned) < window:
        return cleaned

    min_periods = max(1, window // 2)
    roll_med = cleaned.rolling(window=window, center=True, min_periods=min_periods).median()
    roll_mad = cleaned.sub(roll_med).abs().rolling(
        window=window, center=True, min_periods=min_periods
    ).median()
    outliers = (cleaned.sub(roll_med).abs() > threshold * roll_mad).fillna(False)
    cleaned[outliers] = roll_med[outliers]
    return cleaned.ffill().bfill()



def stabilize_profile_endpoints(y, fix_first=False, fix_last=True):
    """Replace selected endpoint values with adjacent-point means to suppress interpolation or polynomial edge artifacts."""
    y = np.asarray(y, dtype=float).copy()
    if y.size < 3:
        return y
    if fix_first:
        neigh = y[1:3]
        if np.any(np.isfinite(neigh)):
            y[0] = np.nanmean(neigh)
    if fix_last:
        neigh = y[-3:-1]
        if np.any(np.isfinite(neigh)):
            y[-1] = np.nanmean(neigh)
    return y


def _build_average_profile_and_poly(profiles, poly_order=3):
    """Align multiple standard profiles to a common time axis, average them, and fit a polynomial to the average profile."""
    rows = []
    for prof in profiles:
        t = np.asarray(prof.get('Time', prof.get('time', [])), dtype=float)
        y = np.asarray(prof.get('Signal', prof.get('signal', [])), dtype=float)
        m = np.isfinite(t) & np.isfinite(y)
        if np.any(m):
            rows.append((t[m], y[m]))
    if not rows:
        return np.array([]), np.array([]), np.array([]), np.empty((0,0))
    common_axis = rows[0][0].copy()
    aligned = []
    for t, y in rows:
        aligned.append(np.interp(common_axis, t, y, left=np.nan, right=np.nan))
    aligned = np.vstack(aligned)
    avg_profile = np.nanmean(aligned, axis=0)
    valid = np.isfinite(common_axis) & np.isfinite(avg_profile)
    if valid.sum() >= max(poly_order+1, 4):
        coeffs = np.polyfit(common_axis[valid], avg_profile[valid], int(poly_order))
        poly_of_avg = np.polyval(coeffs, common_axis)
    else:
        poly_of_avg = avg_profile.copy()
    return common_axis, avg_profile, poly_of_avg, aligned


def save_standard_family_debug_plot(family_name, family_profiles, element_names, output_folder, poly_order=3):
    """Save diagnostic plots showing all standard profiles, the family average, and the polynomial fit for each element."""
    if not output_folder:
        return
    os.makedirs(output_folder, exist_ok=True)
    all_rows = []
    for el in element_names:
        profiles = []
        for prof in family_profiles:
            if el not in prof:
                continue
            t = np.asarray(prof.get('Time', prof.get('time', [])), dtype=float)
            y = np.asarray(prof[el], dtype=float)
            m = np.isfinite(t) & np.isfinite(y)
            if np.any(m):
                profiles.append({'name': prof.get('name',''), 'Time': t[m], 'Signal': y[m]})
                all_rows.append((el, prof.get('name',''), t[m], y[m]))
        if not profiles:
            continue
        common_axis, avg_profile, poly_of_avg, _ = _build_average_profile_and_poly(profiles, poly_order)
        fig, ax = plt.subplots(figsize=(9.5, 5.8))
        for prof in profiles:
            ax.plot(prof['Time'], prof['Signal'], alpha=0.18, linewidth=1)
        ax.plot(common_axis, avg_profile, linewidth=3, label='Average profile')
        ax.plot(common_axis, poly_of_avg, linewidth=2.5, linestyle='--', label='Poly of average')
        ax.axhline(0, linestyle=':', linewidth=1)
        ax.set_xlabel('Time (s)')
        ax.set_ylabel('Net signal / factor')
        ax.set_title(f'{family_name} {el}: all profiles, average, and polynomial of average')
        ax.legend()
        fig.tight_layout()
        fig.savefig(os.path.join(output_folder, f'{family_name}_{el}_profiles_average_polyavg.png'), dpi=300, bbox_inches='tight')
        plt.close(fig)

    import math
    valid_elements = []
    family_by_el = {}
    for el in element_names:
        profs = []
        for prof in family_profiles:
            if el in prof:
                t = np.asarray(prof.get('Time', prof.get('time', [])), dtype=float)
                y = np.asarray(prof[el], dtype=float)
                m = np.isfinite(t) & np.isfinite(y)
                if np.any(m):
                    profs.append({'name': prof.get('name',''), 'Time': t[m], 'Signal': y[m]})
        if profs:
            valid_elements.append(el)
            family_by_el[el] = profs
    if not valid_elements:
        return
    ncols = 4
    nrows = math.ceil(len(valid_elements)/ncols)
    fig, axes = plt.subplots(nrows, ncols, figsize=(4.9*ncols, 3.4*nrows))
    axes = np.atleast_1d(axes).ravel()
    for ax, el in zip(axes, valid_elements):
        profiles = family_by_el[el]
        common_axis, avg_profile, poly_of_avg, _ = _build_average_profile_and_poly(profiles, poly_order)
        for prof in profiles:
            ax.plot(prof['Time'], prof['Signal'], alpha=0.15, linewidth=1)
        ax.plot(common_axis, avg_profile, linewidth=2.8, label='Average profile')
        ax.plot(common_axis, poly_of_avg, linewidth=2.2, linestyle='--', label='Poly of average')
        ax.axhline(0, linestyle=':', linewidth=1)
        ax.set_title(el, fontsize=10)
        ax.set_xlabel('Time (s)')
        ax.set_ylabel('Net signal / factor')
    for ax in axes[len(valid_elements):]:
        ax.axis('off')
    handles, labels = axes[0].get_legend_handles_labels()
    if handles:
        fig.legend(handles, labels, loc='upper right')
    fig.suptitle(f'{family_name}: all profiles, average profile, and polynomial of average', fontsize=14)
    fig.tight_layout(rect=[0,0,1,0.97])
    fig.savefig(os.path.join(output_folder, f'{family_name}_all_elements_profiles_average_polyavg.png'), dpi=300, bbox_inches='tight')
    plt.close(fig)
def evaluate_zonation(time_arr, ratio_arr):
    """
    Evaluates zonation returning exactly two metrics:
    1. Magnitude: (max_segment_mean − min_segment_mean) / σ_noise
       Expresses the amplitude of zonation relative to analytical noise.
       Values near 0 = flat/noisy, values >3 = likely real zonation.
    2. Erraticness: Total Variation of segment means / Amplitude Range
       Values near 1 = monotonic trend, higher = oscillatory.
    
    Zero values are excluded before analysis (below-detection artefacts).
    Segmentation method controlled by ZONATION_METHOD ("mssd" or "equal").
    MSSD settings: ZONATION_SIGMA_THRESHOLD, ZONATION_MIN_SEGMENT_PTS.
    Equal settings: N_SEGMENTS_ZONATION.
    """
    # Exclude zeros and non-finite values
    mask = np.isfinite(ratio_arr) & (ratio_arr != 0)
    t_clean = time_arr[mask]
    r_clean = ratio_arr[mask]
    
    min_pts = ZONATION_MIN_SEGMENT_PTS
    
    # Fallback for signals that are too short
    if len(r_clean) < min_pts * 2:
        return {"zonation_magnitude": 0.0, "zonation_erraticness": 1.0}

    # Analytical noise estimate (always needed for σ-normalized magnitude)
    diffs = np.diff(r_clean)
    sigma_noise = np.std(diffs, ddof=1) / np.sqrt(2) if len(diffs) > 1 else 0

    # --- Segmentation ---
    if ZONATION_METHOD == "mssd":
        threshold = ZONATION_SIGMA_THRESHOLD * sigma_noise
        jump_indices = np.where(np.abs(diffs) > threshold)[0] + 1
        raw_segments = np.split(r_clean, jump_indices)
        valid_segments = [seg for seg in raw_segments if len(seg) >= min_pts]
        if not valid_segments:
            valid_segments = [r_clean]
    else:
        n_seg = max(2, N_SEGMENTS_ZONATION)
        valid_segments = [seg for seg in np.array_split(r_clean, n_seg) if len(seg) > 0]
        
    # Calculate means of the statistically distinct zones
    means = np.array([np.mean(seg) for seg in valid_segments])
    
    if len(means) < 2:
        return {"zonation_magnitude": 0.0, "zonation_erraticness": 1.0}
        
    # --- METRIC 1: MAGNITUDE (σ-normalized) ---
    amplitude = np.max(means) - np.min(means)
    magnitude = amplitude / sigma_noise if sigma_noise > 0 else 0.0
    
    # --- METRIC 2: ERRATICNESS ---
    total_variation = np.sum(np.abs(np.diff(means)))
    
    if amplitude == 0:
        erraticness = 1.0
    else:
        erraticness = total_variation / amplitude
        
    return {
        "zonation_magnitude": round(magnitude, 3),
        "zonation_erraticness": round(erraticness, 3)
    }

def lag1_neff(x):
    """Estimate the effective number of independent observations after accounting for lag-1 autocorrelation."""
    x = np.asarray(x)
    x = x[np.isfinite(x)]
    n = len(x)
    if n < 3: return max(1.0, float(n))
    x0 = x[:-1]
    x1 = x[1:]
    if np.std(x0) == 0 or np.std(x1) == 0: return float(n)
    rho = np.corrcoef(x0, x1)[0, 1]
    if not np.isfinite(rho): return float(n)
    rho = np.clip(rho, -0.99, 0.99)
    neff = n * (1.0 - rho) / (1.0 + rho)
    return float(np.clip(neff, 1.0, n))

def calculate_mssd_uncertainty(data_array):
    """
    Calculates the 2-Sigma Standard Error (2SE) using the 
    Mean Squared Successive Difference (MSSD) method.
    Sigma_noise ~= SD(diffs) / sqrt(2). SE = Sigma_noise / sqrt(N).
    """
    y = np.asarray(data_array)
    y = y[np.isfinite(y)]
    n = len(y)

    if n < 2: return 0.0

    # 1. Calculate Successive Differences
    diffs = np.diff(y)

    # 2. Estimate Noise SD (ddof=1)
    sd_est = np.std(diffs, ddof=1) / np.sqrt(2)

    # 3. Calculate Standard Error of the Mean
    se = sd_est / np.sqrt(n)

    # 4. Return 2SE (95% Confidence)
    return 2 * se


def estimate_trace_noise_sd(data_array):
    """
    Estimate 1σ analytical noise from the successive-difference variance.
    Unlike calculate_mssd_uncertainty(), this returns the underlying SD,
    not the standard error of the mean.
    """
    y = np.asarray(data_array, dtype=float)
    y = y[np.isfinite(y)]
    if len(y) < 2:
        return 0.0
    diffs = np.diff(y)
    if len(diffs) == 0:
        return 0.0
    sd_est = np.std(diffs, ddof=1) / np.sqrt(2) if len(diffs) > 1 else np.std(diffs) / np.sqrt(2)
    return float(sd_est) if np.isfinite(sd_est) else 0.0


def bootstrap_location_draws(data_array, n_draws, rng, estimator="mean"):
    """
    Bootstrap draws for a baseline location estimator.
    """
    y = np.asarray(data_array, dtype=float)
    y = y[np.isfinite(y)]
    if len(y) == 0:
        return np.full(int(n_draws), np.nan, dtype=float)
    if len(y) == 1:
        return np.full(int(n_draws), float(y[0]), dtype=float)

    idx = rng.integers(0, len(y), size=(int(n_draws), len(y)))
    draws = y[idx]
    if estimator == "median":
        out = np.nanmedian(draws, axis=1)
    else:
        out = np.nanmean(draws, axis=1)
    return np.asarray(out, dtype=float)


def mc_uncertainty_half_width(samples):
    """
    Return half of the central 95% interval width of Monte Carlo samples.
    This keeps the reported uncertainty in the same absolute units as the
    concentration output while remaining robust to mild non-Gaussianity.
    """
    y = np.asarray(samples, dtype=float)
    y = y[np.isfinite(y)]
    if len(y) < 2:
        return np.nan
    p_lo, p_hi = np.nanpercentile(y, [2.5, 97.5])
    return float(0.5 * (p_hi - p_lo))


def stable_seed_from_text(text, offset=0):
    """Create a deterministic integer random seed from text for reproducible Monte Carlo draws."""
    seed = int(offset) & 0xFFFFFFFF
    for ch in str(text):
        seed = (seed * 131 + ord(ch)) & 0xFFFFFFFF
    return seed


def compute_cutoff_average(values, depth_um, max_depth_um):
    """Calculate an average concentration using only profile values shallower than a specified depth cutoff."""
    values = np.asarray(values, dtype=float)
    if depth_um is None or (not np.isfinite(max_depth_um)) or max_depth_um <= 0:
        valid = np.isfinite(values)
        return float(np.nanmean(values[valid])) if np.any(valid) else np.nan

    depth_um = np.asarray(depth_um, dtype=float)
    use = np.isfinite(values) & np.isfinite(depth_um) & (depth_um <= float(max_depth_um))
    if not np.any(use):
        return np.nan
    return float(np.nanmean(values[use]))


def get_element_symbol(element_name):
    """Extract the chemical element symbol from an isotope/channel name such as U238 or Si29."""
    return ''.join([i for i in element_name if not i.isdigit()])

def get_element_factor(element_name):
    """Return the oxide or phase mass-conversion factor used in stoichiometric normalization."""
    symbol = get_element_symbol(element_name)
    return COMPONENT_FACTORS.get(symbol, DEFAULT_FACTOR)


def get_first_element_by_symbol(element_names, symbol):
    """Find the first measured channel matching a requested chemical element symbol."""
    for el in element_names:
        if get_element_symbol(el) == symbol:
            return el
    return None


def get_nist_concentration(element_name):
    """Return the NIST 610 reference concentration for a channel, falling back to matching by element symbol."""
    if element_name in NIST_610_CONC:
        return float(NIST_610_CONC[element_name])
    symbol = get_element_symbol(element_name)
    for key, value in NIST_610_CONC.items():
        if get_element_symbol(key) == symbol:
            return float(value)
    return np.nan


def get_selected_internal_standard_symbol():
    """Return the element symbol used as the selected internal standard for the current concentration method."""
    method = str(CONCENTRATION_METHOD).lower()
    if method == "si_internal_standard":
        return "Si"
    if method == "zr_internal_standard":
        return "Zr"
    return None


def get_selected_internal_standard_channel(element_names):
    """Return the measured channel used as the internal standard, if internal-standard mode is selected."""
    symbol = get_selected_internal_standard_symbol()
    if symbol is None:
        return None
    return get_first_element_by_symbol(element_names, symbol)


def apply_synthetic_zr_from_si(pseudo_dict, element_names):
    """Replace the Zr pseudo-concentration profile with a Si-minus-Hf molar estimate when selected."""
    z_el = get_first_element_by_symbol(element_names, "Zr")
    si_el = get_first_element_by_symbol(element_names, "Si")
    hf_el = get_first_element_by_symbol(element_names, "Hf")
    if z_el is None or si_el is None:
        return pseudo_dict

    moles_si = np.asarray(pseudo_dict[si_el], dtype=float) / MOLAR_MASS["Si29"]
    moles_hf = np.zeros_like(moles_si, dtype=float)
    if hf_el is not None:
        moles_hf = np.asarray(pseudo_dict[hf_el], dtype=float) / MOLAR_MASS["Hf178"]

    moles_zr_calc = np.clip(moles_si - moles_hf, 0, None)
    pseudo_dict[z_el] = moles_zr_calc * MOLAR_MASS["Zr91"]
    return pseudo_dict


def calculate_final_concentration_ppm_from_pseudo(pseudo_dict, element_names):
    """Convert calibrated pseudo-concentrations into final concentrations using the selected normalization method."""
    method = str(CONCENTRATION_METHOD).lower()

    if method == "stoichiometric":
        mass_sum = np.zeros_like(np.asarray(pseudo_dict[element_names[0]], dtype=float), dtype=float)
        for el in element_names:
            mass_sum += np.asarray(pseudo_dict[el], dtype=float) * get_element_factor(el)

        safe_sum = np.where(np.isfinite(mass_sum) & (mass_sum > 0), mass_sum, np.nan)
        norm_factor = (1_000_000.0 / safe_sum) / CONCENTRATION_FACTOR
        return {
            el: np.asarray(pseudo_dict[el], dtype=float) * norm_factor
            for el in element_names
        }

    if method in {"si_internal_standard", "zr_internal_standard"}:
        is_symbol = get_selected_internal_standard_symbol()
        is_channel = get_selected_internal_standard_channel(element_names)
        if is_channel is None:
            raise ValueError(
                f"CONCENTRATION_METHOD='{CONCENTRATION_METHOD}' requires a measured {is_symbol} channel in the FIN2 files."
            )
        if method == "zr_internal_standard" and using_si_derived_zr():
            raise ValueError(
                'Zr internal-standard mode is incompatible with ZR_HANDLING_METHOD="si_minus_hf", '
                'because that option replaces the measured Zr signal with a Si-derived Zr value.'
            )

        c_is_unknown = float(IDEAL_ZIRCON_INTERNAL_STANDARD_PPM[is_symbol]) / CONCENTRATION_FACTOR
        denom = np.asarray(pseudo_dict[is_channel], dtype=float)
        final_ppm = {}
        for el in element_names:
            num = np.asarray(pseudo_dict[el], dtype=float)
            conc = np.full_like(num, np.nan, dtype=float)
            valid = np.isfinite(num) & np.isfinite(denom) & (denom > 0)
            conc[valid] = num[valid] / denom[valid] * c_is_unknown
            final_ppm[el] = np.clip(conc, 0, None)
        return final_ppm

    raise ValueError(
        f"Unknown CONCENTRATION_METHOD='{CONCENTRATION_METHOD}'. Choose 'stoichiometric', 'si_internal_standard', or 'zr_internal_standard'."
    )


def normalize_sample_downhole_profile(
    values,
    n_surface_points=None,
    min_nonzero_fraction=None,
):
    """Normalize one apparent-concentration profile to its near-surface value."""
    if n_surface_points is None:
        n_surface_points = SAMPLE_DOWNHOLE_N_SURFACE_POINTS
    if min_nonzero_fraction is None:
        min_nonzero_fraction = SAMPLE_DOWNHOLE_MIN_NONZERO_FRACTION

    v = np.asarray(values, dtype=float)
    if v.size == 0:
        return None

    usable = np.isfinite(v) & (v > 0)
    if usable.sum() / v.size < float(min_nonzero_fraction):
        return None

    positive_values = v[usable]
    surface_points = positive_values[:max(1, int(n_surface_points))]
    surface_value = float(np.nanmean(surface_points))
    if not np.isfinite(surface_value) or surface_value <= 0:
        return None

    normalized = v / surface_value
    normalized[~np.isfinite(normalized)] = np.nan
    return normalized


def fit_surface_anchored_polynomial(time_axis, profile, order):
    """Fit 1 + c1*x + ... + cn*x^n, forcing the surface value to equal 1."""
    time_axis = np.asarray(time_axis, dtype=float)
    profile = np.asarray(profile, dtype=float)
    mask = np.isfinite(time_axis) & np.isfinite(profile)
    if int(mask.sum()) < int(order) + 1:
        return profile.copy()

    x = time_axis[mask]
    x0 = float(np.nanmin(x))
    span = float(np.nanmax(x) - x0)
    if not np.isfinite(span) or span <= 0:
        return profile.copy()
    x = (x - x0) / span

    residual = profile[mask] - 1.0
    design = np.column_stack([x ** power for power in range(1, int(order) + 1)])
    coeffs, _, _, _ = np.linalg.lstsq(design, residual, rcond=None)

    x_full = (time_axis - x0) / span
    design_full = np.column_stack(
        [x_full ** power for power in range(1, int(order) + 1)]
    )
    return 1.0 + design_full @ coeffs


def evaluate_downhole_fractionation_curve(time_values, element_name, sample_curve_dict=None):
    """
    Return the ONE selected downhole correction curve for an element.

    The single DOWNHOLE_CORRECTION_METHOD selector makes the predefined and
    sample-derived pathways mutually exclusive. Returned factors multiply the
    sensitivity trace before concentration calculation.
    """
    method = str(DOWNHOLE_CORRECTION_METHOD).lower()
    t = np.asarray(time_values, dtype=float)

    if method == "none":
        return None

    if method == "predefined":
        coeffs = DOWNHOLE_POLY_COEFFS.get(element_name)
        if coeffs is None:
            return None
        drill_span = SIGNAL_END_DEFAULT - SIGNAL_START
        if drill_span <= 0:
            return None
        x = np.clip((t - SIGNAL_START) / drill_span, 0.0, 1.0)
        c1, c2, c3 = coeffs
        return 1.0 + c1 * x + c2 * x**2 + c3 * x**3

    if method == "sample_profile":
        if not sample_curve_dict:
            return None
        curve = sample_curve_dict.get(element_name)
        if curve is None:
            return None
        curve_time = np.asarray(curve.get("time_s", []), dtype=float)
        factors = np.asarray(curve.get("correction_factors", []), dtype=float)
        if curve_time.size == 0 or factors.size != curve_time.size:
            return None
        return np.interp(t, curve_time, factors, left=np.nan, right=np.nan)

    return None


def save_sample_downhole_debug_plot(curve_dict, output_folder):
    """Save one overview figure showing combined profiles and polynomial fits."""
    if not output_folder or not curve_dict or not SAVE_DOWNHOLE_DEBUG_PLOTS:
        return

    import math

    os.makedirs(output_folder, exist_ok=True)
    elements = sorted(curve_dict)
    ncols = 4
    nrows = math.ceil(len(elements) / ncols)
    fig, axes = plt.subplots(nrows, ncols, figsize=(4.9 * ncols, 3.4 * nrows))
    axes = np.atleast_1d(axes).ravel()

    for ax, element in zip(axes, elements):
        curve = curve_dict[element]
        time_axis = np.asarray(curve.get("time_s", []), dtype=float)
        combined = np.asarray(curve.get("combined_profile", []), dtype=float)
        fitted = np.asarray(curve.get("correction_factors", []), dtype=float)
        if time_axis.size:
            if combined.size == time_axis.size:
                ax.plot(time_axis, combined, alpha=0.55, linewidth=1.5, label="Combined profile")
            if fitted.size == time_axis.size:
                ax.plot(time_axis, fitted, linewidth=2.2, linestyle="--", label="Polynomial fit")
        ax.axhline(1.0, linestyle=":", linewidth=1)
        ax.set_title(f"{element} (n={curve.get('n_profiles', 0)})", fontsize=10)
        ax.set_xlabel("Time (s)")
        ax.set_ylabel("Relative apparent concentration")

    for ax in axes[len(elements):]:
        ax.axis("off")

    handles, labels = axes[0].get_legend_handles_labels()
    if handles:
        fig.legend(handles, labels, loc="upper right")
    statistic = str(SAMPLE_DOWNHOLE_PROFILE_STATISTIC).lower()
    fig.suptitle(
        f"Sample-derived downhole correction: {statistic} profiles and polynomial fits",
        fontsize=14,
    )
    fig.tight_layout(rect=[0, 0, 1, 0.97])
    fig.savefig(
        os.path.join(output_folder, "session_downhole_correction_samples.png"),
        dpi=300,
        bbox_inches="tight",
    )
    plt.close(fig)


# ---------------------- U/Pb age equations ----------------------

def calc_age_206_238(ratio):
    """206Pb/238U ratio → age in Ma (vectorized-safe)."""
    r = np.asarray(ratio, dtype=float)
    with np.errstate(invalid='ignore'):
        age = np.where(r > 0, np.log(1.0 + r) / LAMBDA_U238 / 1e6, np.nan)
        age = age / 1.047
    return float(age) if age.ndim == 0 else age

def calc_age_207_235(ratio):
    """207Pb/235U ratio → age in Ma (vectorized-safe)."""
    r = np.asarray(ratio, dtype=float)
    with np.errstate(invalid='ignore'):
        age = np.where(r > 0, np.log(1.0 + r) / LAMBDA_U235 / 1e6, np.nan)
        age = age / 1.047
    return float(age) if age.ndim == 0 else age

def calc_age_207_206(r76):
    """207Pb/206Pb ratio → age in Ma by Newton-Raphson (scalar only)."""
    if not np.isfinite(r76) or r76 <= 0:
        return np.nan
    t = 1.0e9  # initial guess (1 Ga in years)
    for _ in range(200):
        e235 = np.exp(LAMBDA_U235 * t) - 1.0
        e238 = np.exp(LAMBDA_U238 * t) - 1.0
        if e238 == 0:
            return np.nan
        f  = (1.0 / U238_U235_RATIO) * e235 / e238 - r76
        d235 = LAMBDA_U235 * np.exp(LAMBDA_U235 * t)
        d238 = LAMBDA_U238 * np.exp(LAMBDA_U238 * t)
        fp = (1.0 / U238_U235_RATIO) * (d235 * e238 - e235 * d238) / e238**2
        if abs(fp) < 1e-30:
            break
        t_new = t - f / fp
        if abs(t_new - t) < 1.0:
            return t_new / 1e6
        t = t_new
        t = t / 1.047
    return t / 1e6


# ----------------------------------------------------------------------
# PARENT-SOURCE DEPTH WEIGHTING (Reverse MC; z-kernels only)
# ----------------------------------------------------------------------

KETCHAM_ZIRCON_ALPHA_LINES = json.loads(r"""{
  "Sm-147 chain": {
    "Sm-147": { "Dist_um": [4.76044486127408], "E_MeV": [2.247], "Prob_from_emitter": [1.0] }
  },
  "Th-232 chain": {
    "Bi-212": { "Dist_um": [16.333404087252, 16.4148042765638, 17.0288461861708, 18.2815113962498, 18.4578457220781, 32.4432147560045], "E_MeV": [5.607, 5.626, 5.768, 6.05078, 6.08988, 8.78486], "Prob_from_emitter": [0.004061, 0.0005643, 0.00611, 0.2513, 0.0975, 0.6404647] },
    "Po-216": { "Dist_um": [21.686991499728], "E_MeV": [6.7783], "Prob_from_emitter": [1.0] },
    "Ra-224": { "Dist_um": [13.9628615913248, 14.0308424245197, 14.4741908002273, 15.6617681635621, 16.6703149580487], "E_MeV": [5.034, 5.051, 5.161, 5.4486, 5.68537], "Prob_from_emitter": [3.00006300132303e-05, 7.60015960335167e-05, 7.30015330321937e-05, 0.0506010626223151, 0.949219933618606] },
    "Rn-220": { "Dist_um": [16.9374055780431, 19.3633844218303], "E_MeV": [5.747, 6.28808], "Prob_from_emitter": [0.00114, 0.99886] },
    "Th-228": { "Dist_um": [14.3809933148829, 14.5229199707807, 14.6777012766363, 15.2099906943177, 15.555019974687], "E_MeV": [5.138, 5.173, 5.211, 5.34036, 5.42315], "Prob_from_emitter": [0.000379677274316831, 0.00226807213868212, 0.00419643303192287, 0.2717689963531, 0.721386821201978] },
    "Th-232": { "Dist_um": [9.44952676667129, 9.91506305302327, 10.1409962669313], "E_MeV": [3.8111, 3.9472, 4.0123], "Prob_from_emitter": [0.000690213966329562, 0.217067290860167, 0.782242495173504] }
  },
  "U-235 chain": {
    "Bi-211": { "Dist_um": [19.3177820783605, 20.9374739428731], "E_MeV": [6.2782, 6.6229], "Prob_from_emitter": [0.162338313446305, 0.837661686553695] },
    "Pa-231": { "Dist_um": [12.3971819360527, 12.4389548561038, 12.5837241276434, 12.7061918696368, 12.7945299887727, 13.0223390060812, 13.2479735880853, 13.4320420527331, 13.5658825001345, 13.6342042643003, 13.7280426586295, 13.7716912194688, 13.8822711446254, 13.9404993629674, 13.9548732915585, 14.0612803267821], "E_MeV": [4.632, 4.643, 4.681, 4.713, 4.736, 4.795, 4.853, 4.9, 4.934, 4.9513, 4.975, 4.986, 5.0138, 5.0284, 5.032, 5.0586], "Prob_from_emitter": [0.00100967266412229, 0.00100967266412229, 0.0151450899618344, 0.0100967266412229, 0.0848125037862725, 0.000403869065648917, 0.0141354172977121, 2.01934532824458e-05, 0.0302901799236687, 0.230205367419882, 0.00403869065648917, 0.0141354172977121, 0.256456856687062, 0.201934532824458, 0.0252418166030573, 0.111063993053452] },
    "Po-215": { "Dist_um": [24.7338029479655], "E_MeV": [7.3861], "Prob_from_emitter": [1.0] },
    "Ra-223": { "Dist_um": [14.4368802487937, 14.5221072313344, 14.6801509486631, 14.781151108644, 14.8734192746677, 14.9721160457592, 14.9906535682782, 15.2031074501224, 15.3148179402831, 15.5988127838316, 15.798976895754, 15.8851063188734, 16.046944294311, 16.3322486409573, 16.8038192639048, 16.9374055780431, 17.4210155548526, 17.4818384614509], "E_MeV": [5.1518, 5.1728, 5.2116, 5.2363, 5.2588, 5.2828, 5.2873, 5.3387, 5.3656, 5.4336, 5.4812, 5.5016, 5.5398, 5.60673, 5.71623, 5.747, 5.8575, 5.8713], "Prob_from_emitter": [0.000210049781798286, 0.000260061634607402, 5.30125639776627e-05, 0.000410097193034749, 0.000420099563596572, 0.000930220462249553, 0.00150035558427347, 0.00130030817303701, 0.00130030817303701, 0.0222052626472474, 8.00189644945852e-05, 0.0100023705618232, 0.0900213350564084, 0.252059738157943, 0.516122320990075, 0.0900213350564084, 0.00310073487416518, 0.0100023705618232] },
    "Rn-219": { "Dist_um": [18.7668707402322, 19.0638926887879, 19.4693613358281, 20.0003513988034, 20.4951368522661, 20.6023503208924, 21.8857657523429], "E_MeV": [6.158, 6.223, 6.311, 6.425, 6.53, 6.5526, 6.8191], "Prob_from_emitter": [0.000180007200288012, 4.00016000640026e-05, 0.000540021600864035, 0.0750030001200048, 0.00120004800192008, 0.129005160206408, 0.794031761270451] },
    "Th-227": { "Dist_um": [15.7038005569486, 15.7956034869114, 15.9202083820969, 16.0125672633236, 16.2432173448006, 16.3060254821804, 16.3603747889795, 16.3976524809475, 16.4757573890887, 16.5953783502541, 16.6225400959134, 16.7032792574869, 16.7370079323722, 16.7716328631769, 16.7906901366038, 16.8552964730122, 16.9803553586742, 17.0040049155373, 17.1489213578135, 17.20143561423, 17.4611127826004, 17.6524690509282, 17.6795017637528, 17.8737032790031, 17.9540600773035, 18.0930347984097, 18.2240855177889], "E_MeV": [5.4586, 5.4804, 5.5099, 5.5317, 5.5859, 5.6006, 5.6133, 5.622, 5.6402, 5.668, 5.6743, 5.693, 5.7008, 5.7088, 5.7132, 5.7281, 5.75687, 5.7623, 5.7955, 5.8075, 5.8666, 5.9099, 5.916, 5.9597, 5.97772, 6.0088, 6.03801], "Prob_from_emitter": [2.69239130218004e-05, 1.19661835652446e-05, 0.000165532205985884, 0.000209408212391781, 0.00175504025623588, 0.00169520933840965, 0.00215391304174403, 6.9802737463927e-05, 0.000178495571514899, 0.0205419484536699, 0.000568393719349119, 0.0149577294565558, 0.036197705284865, 0.082766102992942, 0.0487621980283718, 0.000341036231609472, 0.203425120609159, 0.00227357487739648, 0.0031012359073259, 0.0126642109398839, 0.0241318035232433, 0.00173509661696047, 0.007778019317409, 0.0299154589131115, 0.23433776148604, 0.0289182769493412, 0.241318035232433] },
    "U-235": { "Dist_um": [10.6258330700596, 10.856894444199, 10.872324666861, 11.059650395338, 11.4057175044463, 11.5220723130598, 11.5817272702211, 11.6592519460446, 11.9080580936853, 12.1102125187602, 12.2624019292575], "E_MeV": [4.15, 4.2147, 4.219, 4.271, 4.3661, 4.3978, 4.414, 4.435, 4.502, 4.556, 4.5964], "Prob_from_emitter": [0.00961538461538461, 0.0608974358974359, 0.00961538461538461, 0.00427350427350427, 0.181623931623932, 0.587606837606838, 0.0224358974358974, 0.00747863247863248, 0.0181623931623932, 0.0448717948717949, 0.0534188034188034] }
  },
  "U-238 chain": {
    "Po-210": { "Dist_um": [15.0607750579263], "E_MeV": [5.3043], "Prob_from_emitter": [1.0] },
    "Po-214": { "Dist_um": [22.2931813402271, 26.3091771681789], "E_MeV": [6.9022, 7.68682], "Prob_from_emitter": [0.0001, 0.9999] },
    "Po-218": { "Dist_um": [18.0584698686598], "E_MeV": [6.00108], "Prob_from_emitter": [0.9998] },
    "Ra-226": { "Dist_um": [12.2797818786052, 12.9810508516327], "E_MeV": [4.601, 4.78434], "Prob_from_emitter": [0.0555, 0.9445] },
    "Rn-222": { "Dist_um": [13.7716912194688, 15.8339103646829], "E_MeV": [4.986, 5.48948], "Prob_from_emitter": [0.00078, 0.9992] },
    "Th-230": { "Dist_um": [11.6718241808404, 11.8253706389907, 12.3535745620495, 12.6066480537619], "E_MeV": [4.4384, 4.4798, 4.6205, 4.687], "Prob_from_emitter": [0.0003, 0.0012, 0.234, 0.763] },
    "U-234": { "Dist_um": [12.2892319152072, 12.7422634988194, 12.9433754156497], "E_MeV": [4.6035, 4.7224, 4.7746], "Prob_from_emitter": [0.002, 0.2842, 0.7138] },
    "U-238": { "Dist_um": [10.6293885098989, 10.797054935807], "E_MeV": [4.151, 4.198], "Prob_from_emitter": [0.21, 0.79] }
  }
}""")

U238_ATOM_FRACTION = 0.992745
U235_ATOM_FRACTION = 0.007200
LAMBDA_U238 = 1.55125e-10
LAMBDA_U235 = 9.8485e-10

# Derived: true 206Pb/238U ratio for GJ-1 from its accepted age
GJ1_TRUE_206_238 = np.exp(LAMBDA_U238 * GJ1_AGE_MA * 1e6) - 1.0
GJ1_TRUE_207_235 = np.exp(LAMBDA_U235 * GJ1_AGE_MA * 1e6) - 1.0
GJ1_TRUE_207_206 = (1.0 / U238_U235_RATIO) * GJ1_TRUE_207_235 / GJ1_TRUE_206_238

def _first_existing_column(df, candidates):
    """Return the first column name from a candidate list that exists in a dataframe."""
    for c in candidates:
        if c in df.columns:
            return c
    return None

class DepthKernelSimulator:
    """
    Builds depth-only weighting kernels w(z) for parent-source contribution to a
    nested He pit using reverse Monte Carlo. This is the same physical method as
    the geometry script, but only the z-kernel is computed (no XZ maps).

    NOTE:
    For the depth weighting alone, the He pit diameter does not affect w(z); the
    z-kernel depends on He pit depth and alpha stopping-distance physics.
    """
    def __init__(self, n_parent_decays=KERNEL_N_PARENT_DECAYS_PER_CHAIN, z_bin_width=KERNEL_Z_BIN_WIDTH, rng_seed=KERNEL_RNG_SEED):
        """Load embedded alpha-stopping-distance data and prepare samplers for reverse-Monte-Carlo depth kernels."""
        self.n_parent_decays = int(n_parent_decays)
        self.z_bin_width = float(z_bin_width)
        self.rng_seed = int(rng_seed)
        self._cache = {}

        # Build chain/emitter samplers from embedded Ketcham data
        records = []
        for chain, chain_dict in KETCHAM_ZIRCON_ALPHA_LINES.items():
            for nuclide, vals in chain_dict.items():
                E = vals["E_MeV"]
                P = vals["Prob_from_emitter"]
                D = vals["Dist_um"]
                if not (len(E) == len(P) == len(D)):
                    raise ValueError(f"Length mismatch in {chain} / {nuclide}")
                for e, p, d in zip(E, P, D):
                    records.append({
                        "Chain": chain,
                        "Nuclide": nuclide,
                        "E_MeV": float(e),
                        "Prob_from_emitter": float(p),
                        "Dist_um": float(d),
                    })
        self.df_lines = pd.DataFrame.from_records(records)
        self.max_dist_um = float(self.df_lines["Dist_um"].max())

        self.chain_emitters = {}
        for chain, g_chain in self.df_lines.groupby("Chain"):
            emitters = []
            for nuclide, g_nuc in g_chain.groupby("Nuclide"):
                probs = g_nuc["Prob_from_emitter"].to_numpy(dtype=float)
                p = probs / probs.sum()
                dists = g_nuc["Dist_um"].to_numpy(dtype=float)
                emitters.append({
                    "nuclide": str(nuclide),
                    "p_line": p,
                    "dist_line_um": dists,
                })
            self.chain_emitters[str(chain)] = emitters

    def _geometry_seed(self, he_depth_um):
        """Return a deterministic random seed for a given He-pit depth."""
        # Deterministic per geometry
        d_int = int(round(float(he_depth_um) * 1000))
        return (self.rng_seed + 104729 * d_int) % (2**32 - 1)

    def get_kernels(self, he_depth_um, he_diameter_um=None):
        """
        Returns dict of z-kernels:
            {
              "Sm147 chain": {z_centers, w_z_density, dz},
              "Th232 chain": {...},
              "U238 chain": {...},
              "U235 chain": {...},
              "U combined": {...}
            }
        Cached by He pit depth (diameter not needed for z-kernel).
        """
        key = round(float(he_depth_um), 3)
        if key in self._cache:
            return self._cache[key]

        d_pit = float(he_depth_um)
        n = self.n_parent_decays
        rng = np.random.default_rng(self._geometry_seed(d_pit))

        z_min = 0.0
        z_max = d_pit + self.max_dist_um + 1.0
        z_edges = np.arange(z_min, z_max + self.z_bin_width, self.z_bin_width)
        z_centers = 0.5 * (z_edges[:-1] + z_edges[1:])

        chain_z = {}
        chain_counts = {}

        # Internal Ketcham JSON stores hyphenated chain keys (e.g., "U-238 chain").
        # Use those for lookup, but expose normalized keys (e.g., "U238 chain")
        # so downstream code can use simple isotope-style names.
        for chain_name_raw in ["Sm-147 chain", "Th-232 chain", "U-235 chain", "U-238 chain"]:
            if chain_name_raw not in self.chain_emitters:
                continue
            chain_name = chain_name_raw.replace("-", "")
            zs_all = []
            for emitter in self.chain_emitters[chain_name_raw]:
                # Reverse MC endpoint z inside He pit
                z0 = d_pit * rng.random(n)
                mu = rng.uniform(-1.0, 1.0, n)  # isotropic cos(theta)

                idx = rng.choice(len(emitter["dist_line_um"]), size=n, p=emitter["p_line"])
                s = emitter["dist_line_um"][idx]

                z = z0 + s * mu
                z = z[z >= 0.0]  # no-polish version: only parents remaining in crystal
                zs_all.append(z)

            z_chain = np.concatenate(zs_all) if zs_all else np.array([], dtype=float)
            chain_z[chain_name] = z_chain
            counts, _ = np.histogram(z_chain, bins=z_edges)
            chain_counts[chain_name] = counts.astype(float)

        kernels = {}
        for chain_name, counts in chain_counts.items():
            total = counts.sum()
            if total <= 0:
                w = np.zeros_like(z_centers, dtype=float)
            else:
                w = counts / (total * self.z_bin_width)
            kernels[chain_name] = {
                "z_centers": z_centers.copy(),
                "w_z_density": w,
                "dz": self.z_bin_width,
            }

        # U-combined kernel (present-day production-rate weighting; no age model)
        if ("U238 chain" in chain_counts) and ("U235 chain" in chain_counts):
            w238 = U238_ATOM_FRACTION * LAMBDA_U238
            w235 = U235_ATOM_FRACTION * LAMBDA_U235
            combo_counts = w238 * chain_counts["U238 chain"] + w235 * chain_counts["U235 chain"]
            combo_total = combo_counts.sum()
            combo_w = combo_counts / (combo_total * self.z_bin_width) if combo_total > 0 else np.zeros_like(z_centers, dtype=float)
            kernels["U combined"] = {
                "z_centers": z_centers.copy(),
                "w_z_density": combo_w,
                "dz": self.z_bin_width,
            }

        self._cache[key] = kernels
        return kernels

def weighted_conc_from_depth_kernel(depth_um, conc_values, kernel_dict):
    """
    Compute weighted concentration by interpolating the concentration profile onto
    the kernel z-grid and integrating c(z) * w(z) dz.
    Returns (weighted_mean, coverage_fraction, n_kernel_bins_used, mssd_unc_2se_oldmethod)
    """
    zc = np.asarray(kernel_dict["z_centers"], dtype=float)
    wz = np.asarray(kernel_dict["w_z_density"], dtype=float)
    dz = float(kernel_dict["dz"])

    depth = np.asarray(depth_um, dtype=float)
    conc = np.asarray(conc_values, dtype=float)

    valid = np.isfinite(depth) & np.isfinite(conc)
    if valid.sum() < 2:
        return np.nan, np.nan, 0, np.nan

    depth = depth[valid]
    conc = conc[valid]
    order = np.argsort(depth)
    depth = depth[order]
    conc = conc[order]

    # Collapse duplicate depths (rare, but can happen)
    if np.any(np.diff(depth) <= 0):
        tmp = pd.DataFrame({"z": depth, "c": conc}).groupby("z", as_index=False)["c"].mean()
        depth = tmp["z"].to_numpy()
        conc = tmp["c"].to_numpy()

    c_on_kernel = np.interp(zc, depth, conc, left=np.nan, right=np.nan)
    use = np.isfinite(c_on_kernel) & np.isfinite(wz) & (wz > 0)

    if use.sum() == 0:
        return np.nan, 0.0, 0, np.nan

    weights = wz[use] * dz
    wsum = weights.sum()
    if wsum <= 0:
        return np.nan, 0.0, int(use.sum()), np.nan

    weighted_mean = float(np.sum(c_on_kernel[use] * weights) / wsum)
    coverage_fraction = float(wsum)  # kernel is normalized to integral ~1

    # Uncertainty: keep old method (MSSD 2SE) on the measured trace within kernel support
    zmin = float(zc[use].min() - 0.5 * dz)
    zmax = float(zc[use].max() + 0.5 * dz)
    trace_support = (depth >= zmin) & (depth <= zmax) & np.isfinite(conc)
    mssd_unc = calculate_mssd_uncertainty(conc[trace_support]) if trace_support.sum() >= 2 else np.nan

    return weighted_mean, coverage_fraction, int(use.sum()), mssd_unc

# ----------------------------------------------------------------------
# MAIN PROCESSING LOGIC
# ----------------------------------------------------------------------

class LaserAblationBatch:
    """Container class for one analytical session, including standards, GJ-1 standards, unknowns, calibration data, and output routines."""
    def __init__(self):
        """Initialize empty session containers and the parent-source depth-kernel simulator."""
        self.samples = [] 
        self.standards = [] 
        self.gj1_standards = []    # GJ-1 zircon standards for U/Pb
        self.ff_data = []          # per-GJ1-spot fractionation factors
        self.downhole_correction = {}  # session curves for "sample_profile" mode
        self.elements = []
        self.metadata = pd.DataFrame()
        self.kernel_sim = DepthKernelSimulator()
        
    def load_files(self, file_paths):
        """Load FIN2 files, parse timestamps, classify analyses as NIST standards, GJ-1 standards, excluded files, or unknown samples."""
        print(f"Loading {len(file_paths)} files...")
        for fp in file_paths:
            name = os.path.basename(fp).split('.')[0]
            timestamp = extract_timestamp(fp)
            try:
                df = pd.read_csv(fp, skiprows=7)
                df.columns = df.columns.str.strip()
                if df.columns[0] != 'Time':
                    df.rename(columns={df.columns[0]: 'Time'}, inplace=True)
                df = df.apply(pd.to_numeric, errors='coerce')
                
                current_elements = [c for c in df.columns if c != 'Time']
                if not self.elements:
                    self.elements = current_elements
                
                data_entry = {
                    'name': name,
                    'timestamp': timestamp,
                    'raw_df': df,
                    'is_standard': name.startswith(STANDARD_NAME_START)
                }
                if data_entry['is_standard']:
                    self.standards.append(data_entry)
                elif name.upper().startswith(GJ1_NAME_START.upper()):
                    self.gj1_standards.append(data_entry)
                elif any(name.upper().startswith(prefix.upper()) for prefix in EXCLUDE_FROM_UNKNOWNS):
                    print(f"Skipping excluded non-unknown analysis: {name}")
                else:
                    self.samples.append(data_entry)
                    
            except Exception as e:
                print(f"Failed to load {name}: {e}")
        self.standards.sort(key=lambda x: x['timestamp'])
        self.gj1_standards.sort(key=lambda x: x['timestamp'])
        self.samples.sort(key=lambda x: x['timestamp'])

    def process_baselines_and_standards(self, output_folder=None):
        """Subtract baselines from standards and build element-specific sensitivity profiles used for concentration calibration."""
        print("Processing baselines and standards...")
        if not self.standards:
            raise ValueError(f"No {STANDARD_NAME_START} Standards found!")

        family_profiles = []
        scalar_summary = {}
        for std in self.standards:
            df = std['raw_df'].copy()
            for el in self.elements:
                if el not in df.columns:
                    df[el] = 0.0

            base_df = df[(df['Time'] >= BASELINE_START) & (df['Time'] < BASELINE_END)].copy()
            base_vals = pd.Series(index=self.elements, dtype='float64')
            for el in self.elements:
                clean_base = clean_signal_series(base_df[el].reset_index(drop=True))
                base_vals[el] = clean_base.mean()

            sig_df = df[(df['Time'] >= SIGNAL_START) & (df['Time'] <= SIGNAL_END_DEFAULT)].copy()
            sig_df = sig_df.sort_values('Time').reset_index(drop=True)
            t_sig = sig_df['Time'].to_numpy(dtype=float)
            profile = {'name': std['name'], 'Time': t_sig}
            sensitivities_scalar = {}

            for el in self.elements:
                cleaned_sig = clean_signal_series(sig_df[el]).to_numpy(dtype=float)
                net_cps = cleaned_sig - float(base_vals[el])
                net_cps = np.where(np.isfinite(net_cps), net_cps, np.nan)
                net_cps = np.where(net_cps <= 0, 1e-6, net_cps)
                if using_nist96_mo_overlap_correction() and ("Zr" in el and "96" in el):
                    sig_Zr_part = NIST_610_CONC.get(el, 448) * ABUND_96ZR
                    sig_Mo_part = NIST_MO_PPM * ABUND_96MO
                    fraction_Zr = sig_Zr_part / (sig_Zr_part + sig_Mo_part)
                    net_cps = net_cps * fraction_Zr
                if el in NIST_610_CONC:
                    sens_arr = net_cps / NIST_610_CONC[el]
                    profile[el] = sens_arr
                    sensitivities_scalar[el] = float(np.nanmedian(sens_arr))
                else:
                    profile[el] = np.full_like(t_sig, np.nan, dtype=float)
                    sensitivities_scalar[el] = np.nan
            std['sens_trace_df'] = pd.DataFrame(profile)
            std['sensitivities'] = sensitivities_scalar
            family_profiles.append(profile)

        first_time = family_profiles[0]['Time']
        block_trace_df = pd.DataFrame({'Time': first_time})
        block_scalar = {}
        block_scalar_se = {}
        for el in self.elements:
            profiles = [ {'name': prof['name'], 'Time': prof['Time'], 'Signal': prof[el]} for prof in family_profiles if el in prof ]
            common_axis, avg_profile, poly_of_avg, aligned = _build_average_profile_and_poly(profiles, poly_order=STANDARD_PROFILE_AVG_POLY_ORDER)
            if len(common_axis) == 0:
                block_trace_df[el] = np.full_like(first_time, np.nan, dtype=float)
                block_scalar[el] = np.nan
                block_scalar_se[el] = np.nan
                continue
            block_trace_df[el] = poly_of_avg
            finite_poly = np.asarray(poly_of_avg, dtype=float)
            finite_poly = finite_poly[np.isfinite(finite_poly)]
            block_scalar[el] = float(np.nanmedian(finite_poly)) if finite_poly.size else np.nan
            per_run_scalars = []
            for prof in family_profiles:
                y = np.asarray(prof[el], dtype=float)
                y = y[np.isfinite(y)]
                per_run_scalars.append(float(np.nanmedian(y)) if y.size else np.nan)
            prs = np.asarray(per_run_scalars, dtype=float)
            prs = prs[np.isfinite(prs)]
            block_scalar_se[el] = float(np.std(prs, ddof=1)/np.sqrt(len(prs))) if len(prs) >= 2 else (0.0 if len(prs)==1 else np.nan)

        avg_ts = np.mean([s['timestamp'].timestamp() for s in self.standards])
        self.std_blocks = [{
            'timestamp': datetime.fromtimestamp(avg_ts),
            'sensitivities': block_scalar,
            'sensitivities_se': block_scalar_se,
            'sens_trace_df': block_trace_df
        }]

        if SAVE_STANDARD_DEBUG_PLOTS and output_folder:
            try:
                save_standard_family_debug_plot(STANDARD_NAME_START, family_profiles, self.elements, output_folder, poly_order=STANDARD_PROFILE_AVG_POLY_ORDER)
            except Exception as e:
                print(f"[WARN] Could not create {STANDARD_NAME_START} debug plots: {e}")

    def get_interpolated_sensitivity(self, sample_time):
        """Return scalar sensitivities from the single averaged-polynomial NIST block."""
        if not getattr(self, 'std_blocks', None):
            return {el: np.nan for el in self.elements}
        return dict(self.std_blocks[0].get('sensitivities', {}))

    def get_interpolated_sensitivity_se(self, sample_time):
        """Return scalar sensitivity SE values from the single averaged-polynomial NIST block."""
        if not getattr(self, 'std_blocks', None):
            return {el: np.nan for el in self.elements}
        return dict(self.std_blocks[0].get('sensitivities_se', {}))

    def get_interpolated_sensitivity_trace(self, sample_time, sample_time_axis):
        """Return time-resolved sensitivities from the single averaged-polynomial NIST trace."""
        t_query = np.asarray(sample_time_axis, dtype=float)
        out = {}
        if not getattr(self, 'std_blocks', None):
            for el in self.elements:
                out[el] = np.full(t_query.shape, np.nan, dtype=float)
            return out

        block = self.std_blocks[0]
        tr = block['sens_trace_df']
        t_block = tr['Time'].to_numpy(dtype=float)
        scalar = block.get('sensitivities', {})

        for el in self.elements:
            if el not in NIST_610_CONC or el not in tr.columns:
                out[el] = np.full(t_query.shape, np.nan, dtype=float)
                continue
            y_block = tr[el].to_numpy(dtype=float)
            yq = np.interp(t_query, t_block, y_block, left=np.nan, right=np.nan)
            s_scalar = scalar.get(el, np.nan)
            if np.isfinite(s_scalar):
                bad = ~np.isfinite(yq) | (yq <= 0)
                if np.any(bad):
                    yq = yq.copy()
                    yq[bad] = float(s_scalar)
            out[el] = yq
        return out

    def build_sample_downhole_correction(self, output_folder=None):
        """
        Build session-specific downhole curves from the unknown analyses.

        This method deliberately uses uncorrected apparent concentrations. Each
        profile is normalized to its first valid surface points, profiles are
        combined with the selected median/mean statistic, and a polynomial
        constrained to equal 1 at the surface is fitted. The result is only used
        when DOWNHOLE_CORRECTION_METHOD == "sample_profile".
        """
        self.downhole_correction = {}
        method_name = str(DOWNHOLE_CORRECTION_METHOD).lower()

        if method_name == "none":
            print("Downhole fractionation correction disabled.")
            return
        if method_name == "predefined":
            print("Using predefined downhole fractionation curves.")
            return

        if isinstance(SAMPLE_DOWNHOLE_EXCLUDE_PREFIXES, (list, tuple)):
            exclude_prefixes = tuple(str(prefix) for prefix in SAMPLE_DOWNHOLE_EXCLUDE_PREFIXES)
        else:
            exclude_prefixes = (str(SAMPLE_DOWNHOLE_EXCLUDE_PREFIXES),)
        source_entries = [
            sample for sample in self.samples
            if not any(str(sample["name"]).startswith(prefix) for prefix in exclude_prefixes)
        ]
        if len(source_entries) < SAMPLE_DOWNHOLE_MIN_SPOTS_PER_ELEMENT:
            print(
                "No sample-derived downhole correction built: "
                f"found {len(source_entries)} eligible samples; need at least "
                f"{SAMPLE_DOWNHOLE_MIN_SPOTS_PER_ELEMENT}."
            )
            return

        statistic = str(SAMPLE_DOWNHOLE_PROFILE_STATISTIC).lower()
        print(
            f"Building sample-derived downhole correction from {len(source_entries)} "
            f"unknown analyses using the pointwise {statistic}..."
        )
        element_stacks = {element: [] for element in self.elements}

        for sample in source_entries:
            df = sample["raw_df"].copy()
            for element in self.elements:
                if element not in df.columns:
                    df[element] = 0.0

            base_df = df[
                (df["Time"] >= BASELINE_START) & (df["Time"] < BASELINE_END)
            ].copy()
            signal_mask = (
                (df["Time"] >= SIGNAL_START) & (df["Time"] <= SIGNAL_END_DEFAULT)
            )
            if not np.any(signal_mask):
                continue

            baseline_values = pd.Series(index=self.elements, dtype="float64")
            for element in self.elements:
                baseline_values[element] = clean_signal_series(
                    base_df[element].reset_index(drop=True)
                ).mean()

            processed = df.copy()
            for element in self.elements:
                processed[element] = clean_signal_series(processed[element])
                processed[element] = processed[element] - baseline_values[element]

            time_all = processed["Time"].to_numpy(dtype=float)
            sensitivity_trace = self.get_interpolated_sensitivity_trace(
                sample["timestamp"], time_all
            )
            scalar_sensitivity = self.get_interpolated_sensitivity(sample["timestamp"])

            pseudo_dict = {}
            for element in self.elements:
                signal = processed[element].to_numpy(dtype=float)
                sensitivity = np.asarray(
                    sensitivity_trace.get(element, np.full_like(signal, np.nan)),
                    dtype=float,
                )
                if (
                    not np.any(np.isfinite(sensitivity) & (sensitivity > 0))
                    and np.isfinite(get_nist_concentration(element))
                ):
                    scalar = scalar_sensitivity.get(element, np.nan)
                    if np.isfinite(scalar) and scalar > 0:
                        sensitivity = np.full_like(signal, float(scalar), dtype=float)

                valid = np.isfinite(signal) & np.isfinite(sensitivity) & (sensitivity > 0)
                pseudo = np.zeros_like(signal, dtype=float)
                pseudo[valid] = signal[valid] / sensitivity[valid]
                pseudo_dict[element] = np.clip(pseudo, 0, None)

            if using_si_derived_zr():
                pseudo_dict = apply_synthetic_zr_from_si(pseudo_dict, self.elements)

            final_ppm = calculate_final_concentration_ppm_from_pseudo(
                pseudo_dict, self.elements
            )
            roi = signal_mask.to_numpy() if hasattr(signal_mask, "to_numpy") else signal_mask
            time_roi = time_all[roi]

            for element in self.elements:
                profile = np.asarray(final_ppm[element], dtype=float)[roi]
                normalized = normalize_sample_downhole_profile(profile)
                if normalized is None or len(normalized) != len(time_roi):
                    continue
                element_stacks[element].append(
                    (time_roi.copy(), np.asarray(normalized, dtype=float))
                )

        for element, stacks in element_stacks.items():
            if len(stacks) < SAMPLE_DOWNHOLE_MIN_SPOTS_PER_ELEMENT:
                continue

            common_time = np.asarray(stacks[0][0], dtype=float)
            aligned_profiles = []
            for time_axis, profile in stacks:
                if (
                    len(time_axis) != len(common_time)
                    or not np.allclose(time_axis, common_time, equal_nan=True)
                ):
                    profile = np.interp(
                        common_time, time_axis, profile, left=np.nan, right=np.nan
                    )
                aligned_profiles.append(profile)

            stack_array = np.vstack(aligned_profiles)
            if statistic == "mean":
                combined_profile = np.nanmean(stack_array, axis=0)
            else:
                combined_profile = np.nanmedian(stack_array, axis=0)

            if FIX_SAMPLE_DOWNHOLE_PROFILE_ENDPOINTS:
                combined_profile = stabilize_profile_endpoints(
                    combined_profile,
                    fix_first=SAMPLE_DOWNHOLE_FIX_FIRST_POINT,
                    fix_last=SAMPLE_DOWNHOLE_FIX_LAST_POINT,
                )

            correction_factors = fit_surface_anchored_polynomial(
                common_time, combined_profile, SAMPLE_DOWNHOLE_POLY_ORDER
            )
            valid_factor = np.isfinite(correction_factors) & (correction_factors > 0)
            if not np.all(valid_factor):
                print(
                    f"[WARN] Skipping sample-derived downhole curve for {element}: "
                    "the polynomial produced non-finite or non-positive factors."
                )
                continue

            self.downhole_correction[element] = {
                "time_s": common_time,
                "combined_profile": combined_profile,
                "correction_factors": correction_factors,
                "n_profiles": len(stacks),
                "statistic": statistic,
            }

        if self.downhole_correction:
            print(
                f"Built sample-derived downhole curves for "
                f"{len(self.downhole_correction)} elements."
            )
        else:
            print("No valid sample-derived downhole correction curves were built.")
            return

        if output_folder:
            try:
                payload = {
                    element: {
                        "time_s": curve["time_s"].tolist(),
                        "combined_profile": curve["combined_profile"].tolist(),
                        "correction_factors": curve["correction_factors"].tolist(),
                        "n_profiles": int(curve["n_profiles"]),
                        "statistic": curve["statistic"],
                    }
                    for element, curve in self.downhole_correction.items()
                }
                with open(
                    os.path.join(output_folder, "session_downhole_correction_samples.json"),
                    "w",
                ) as handle:
                    json.dump(payload, handle, indent=2)
            except Exception as exc:
                print(f"[WARN] Could not save sample downhole-correction JSON: {exc}")

            try:
                save_sample_downhole_debug_plot(self.downhole_correction, output_folder)
            except Exception as exc:
                print(f"[WARN] Could not save sample downhole-correction plot: {exc}")

    # ------------------------------------------------------------------
    # U/Pb: GJ-1 fractionation-factor calibration
    # ------------------------------------------------------------------

    def process_gj1_standards(self, output_folder=None):
        """Build a time-resolved GJ-1 fractionation-factor profile and fit a polynomial to the session-average profile."""
        if not self.gj1_standards:
            print("No GJ-1 standards found — U/Pb ages will not be calculated.")
            self.ff_data = []
            self.gj1_ff_profile = None
            return

        print(f"\nProcessing {len(self.gj1_standards)} GJ-1 standards for U/Pb ...")
        self.ff_data = []
        ff_profiles = []

        for std in self.gj1_standards:
            df = std['raw_df'].copy()
            base_df = df[(df['Time'] >= BASELINE_START) & (df['Time'] < BASELINE_END)]
            base_mean = {}
            for iso in ['Pb204', 'Pb206', 'Pb207', 'Pb208', 'U235', 'U238', 'Th232']:
                if iso in df.columns:
                    base_mean[iso] = clean_signal_series(base_df[iso].reset_index(drop=True)).mean()
                else:
                    base_mean[iso] = 0.0

            sig_df = df[(df['Time'] >= SIGNAL_START) & (df['Time'] <= SIGNAL_END_DEFAULT)].copy()
            sig_df = sig_df.sort_values('Time').reset_index(drop=True)
            if sig_df.empty:
                print(f"  WARN: empty signal in {std['name']}")
                continue

            pb206 = clean_signal_series(sig_df['Pb206']).to_numpy(float) - base_mean.get('Pb206', 0.0) if 'Pb206' in sig_df.columns else np.zeros(len(sig_df))
            u238 = clean_signal_series(sig_df['U238']).to_numpy(float) - base_mean.get('U238', 0.0) if 'U238' in sig_df.columns else np.zeros(len(sig_df))
            pb207 = clean_signal_series(sig_df['Pb207']).to_numpy(float) - base_mean.get('Pb207', 0.0) if 'Pb207' in sig_df.columns else np.zeros(len(sig_df))

            pb206 = np.clip(pb206, 0, None)
            u238 = np.clip(u238, 0, None)
            pb207 = np.clip(pb207, 0, None)

            with np.errstate(divide='ignore', invalid='ignore'):
                raw_68 = np.where(u238 > 0, pb206 / u238, np.nan)
                ff_prof = np.where(raw_68 > 0, GJ1_TRUE_206_238 / raw_68, np.nan)

            if np.all(~np.isfinite(ff_prof)):
                print(f"  WARN: invalid FF profile in {std['name']}")
                continue

            ff_profiles.append({'name': std['name'], 'Time': sig_df['Time'].to_numpy(dtype=float), 'ff_206_238': ff_prof})

            raw_ratio = float(np.nanmean(raw_68[np.isfinite(raw_68)])) if np.any(np.isfinite(raw_68)) else np.nan
            ff_scalar = float(np.nanmean(ff_prof[np.isfinite(ff_prof)])) if np.any(np.isfinite(ff_prof)) else np.nan
            raw_207_206 = float(np.nanmean(np.where(pb206 > 0, pb207 / pb206, np.nan))) if np.any(pb206 > 0) else np.nan
            self.ff_data.append({
                'name': std['name'],
                'timestamp': std['timestamp'],
                'raw_206_238': raw_ratio,
                'ff_206_238': ff_scalar,
                'raw_207_206': raw_207_206,
                'Pb206_cps': float(np.nanmean(pb206)) if len(pb206) else np.nan,
                'U238_cps': float(np.nanmean(u238)) if len(u238) else np.nan,
            })
            print(f"  {std['name']:30s}  raw 206/238 = {raw_ratio:.6f}   FF = {ff_scalar:.4f}")

        if ff_profiles:
            common_axis, avg_profile, poly_of_avg, aligned = _build_average_profile_and_poly([{'Time': p['Time'], 'Signal': p['ff_206_238'], 'name': p['name']} for p in ff_profiles], poly_order=STANDARD_PROFILE_AVG_POLY_ORDER)
            self.gj1_ff_profile = {'Time': common_axis, 'ff_206_238': poly_of_avg, 'avg_ff_206_238': avg_profile}
            if SAVE_STANDARD_DEBUG_PLOTS and output_folder:
                try:
                    save_standard_family_debug_plot('GJ1_FF', ff_profiles, ['ff_206_238'], output_folder, poly_order=STANDARD_PROFILE_AVG_POLY_ORDER)
                except Exception as e:
                    print(f"[WARN] Could not create GJ1 debug plots: {e}")
        else:
            self.gj1_ff_profile = None

        if self.ff_data:
            ff_arr = np.array([d['ff_206_238'] for d in self.ff_data if np.isfinite(d['ff_206_238'])])
            if len(ff_arr):
                print(f"\n  Session FF:  mean = {np.mean(ff_arr):.4f},  2SD = {2*np.std(ff_arr, ddof=1):.4f}  ({2*np.std(ff_arr, ddof=1)/np.mean(ff_arr)*100:.2f}%),  n = {len(ff_arr)}")

    def get_interpolated_ff_trace(self, sample_time_axis):
        """Return interpolated GJ-1 U-Pb fractionation factors across a vector of sample times."""
        if not getattr(self, 'gj1_ff_profile', None):
            return np.full(len(sample_time_axis), np.nan, dtype=float)
        t_query = np.asarray(sample_time_axis, dtype=float)
        t = np.asarray(self.gj1_ff_profile['Time'], dtype=float)
        y = np.asarray(self.gj1_ff_profile['ff_206_238'], dtype=float)
        yq = np.interp(t_query, t, y, left=np.nan, right=np.nan)
        finite = y[np.isfinite(y)]
        fallback = float(np.nanmedian(finite)) if finite.size else np.nan
        if np.isfinite(fallback):
            bad = ~np.isfinite(yq) | (yq <= 0)
            yq[bad] = fallback
        return yq

    def _interpolate_ff(self, sample_time):
        """Return the session-mean GJ-1 FF from the averaged-polynomial FF profile."""
        if getattr(self, 'gj1_ff_profile', None) is not None:
            y = np.asarray(self.gj1_ff_profile['ff_206_238'], dtype=float)
            y = y[np.isfinite(y)]
            return float(np.nanmean(y)) if len(y) else np.nan
        if not self.ff_data:
            return np.nan
        ff = np.array([d['ff_206_238'] for d in self.ff_data], dtype=float)
        ff = ff[np.isfinite(ff)]
        return float(np.nanmean(ff)) if len(ff) else np.nan

    def _ff_systematic_2se_pct(self):
        """Return the 2SE (%) of the session fractionation factor — the systematic uncertainty."""
        if len(self.ff_data) < 2:
            return 0.0
        ff_arr = np.array([d['ff_206_238'] for d in self.ff_data])
        return 2.0 * np.std(ff_arr, ddof=1) / np.sqrt(len(ff_arr)) / np.mean(ff_arr) * 100.0


    def _compute_mc_uncertainties(self, sample_name, sample_time, df, he_pit_depth_um, he_pit_diam_um,
                                  icpms_pit_depth_um):
        """
        Hybrid bootstrap / Monte Carlo uncertainty propagation for the final
        concentration means. Baseline uncertainty is bootstrapped, signal noise
        is added parametrically from the baseline MSSD noise estimate, and the
        interpolated sensitivity is perturbed by its bracket-standard SE.
        U/Pb age uncertainties remain on their existing pathway.
        """
        element_unc = {f"{el} Unc": np.nan for el in self.elements}
        weighted_unc = {f"{el} Weighted Unc": np.nan for el in ['U238', 'Th232', 'Sm147']}

        if str(UNCERTAINTY_METHOD).lower() != "mc" or MC_N_REPLICATES < 2:
            return element_unc, weighted_unc

        base_df = df[(df['Time'] >= BASELINE_START) & (df['Time'] < BASELINE_END)].copy()
        sig_df = df[(df['Time'] >= SIGNAL_START) & (df['Time'] <= SIGNAL_END_DEFAULT)].copy()
        sig_df = sig_df.sort_values('Time').reset_index(drop=True)

        if base_df.empty or sig_df.empty:
            return element_unc, weighted_unc

        rng = np.random.default_rng(stable_seed_from_text(sample_name, MC_RANDOM_SEED))
        time_roi = sig_df['Time'].to_numpy(dtype=float)

        sens_trace = self.get_interpolated_sensitivity_trace(sample_time, time_roi)
        if downhole_correction_enabled():
            for el in self.elements:
                frac_curve = evaluate_downhole_fractionation_curve(
                    time_roi, el, self.downhole_correction
                )
                if frac_curve is not None and el in sens_trace:
                    sens_trace[el] = np.asarray(sens_trace[el], dtype=float) * frac_curve

        scalar_sens = self.get_interpolated_sensitivity(sample_time)
        sens_se = self.get_interpolated_sensitivity_se(sample_time)

        baseline_draws = {}
        noise_sd = {}
        sens_base = {}
        sens_mult_draws = {}
        signal_clean = {}

        for el in self.elements:
            base_arr = clean_signal_series(base_df[el]).to_numpy(dtype=float)
            sig_arr = clean_signal_series(sig_df[el]).to_numpy(dtype=float)

            signal_clean[el] = sig_arr
            baseline_draws[el] = bootstrap_location_draws(base_arr, MC_N_REPLICATES, rng, estimator="mean")

            sigma = estimate_trace_noise_sd(base_arr)
            if (not np.isfinite(sigma) or sigma <= 0) and MC_INCLUDE_SIGNAL_NOISE:
                sigma = estimate_trace_noise_sd(sig_arr)
            noise_sd[el] = float(sigma) if np.isfinite(sigma) else 0.0

            s = np.asarray(sens_trace.get(el, np.full(time_roi.shape, np.nan)), dtype=float)
            if (not np.any(np.isfinite(s) & (s > 0))) and (el in NIST_610_CONC):
                s_scalar = scalar_sens.get(el, np.nan)
                if np.isfinite(s_scalar) and s_scalar > 0:
                    s = np.full_like(time_roi, float(s_scalar), dtype=float)
            sens_base[el] = s

            rel_se = 0.0
            s_scalar = scalar_sens.get(el, np.nan)
            s_se = sens_se.get(el, np.nan)
            if MC_INCLUDE_SENSITIVITY_UNCERTAINTY and np.isfinite(s_scalar) and s_scalar > 0 and np.isfinite(s_se) and s_se > 0:
                rel_se = float(abs(s_se / s_scalar))

            if rel_se > 0:
                sens_mult_draws[el] = np.clip(rng.normal(1.0, rel_se, MC_N_REPLICATES), 1e-6, None)
            else:
                sens_mult_draws[el] = np.ones(MC_N_REPLICATES, dtype=float)

        conc_reps = {el: np.full(MC_N_REPLICATES, np.nan, dtype=float) for el in self.elements}
        target_map = {
            'U238': 'U combined',
            'Th232': 'Th232 chain',
            'Sm147': 'Sm147 chain',
        }
        weighted_reps = {el: np.full(MC_N_REPLICATES, np.nan, dtype=float) for el in target_map.keys()}

        depth_um = None
        kernels = {}
        if ENABLE_PARENT_WEIGHTED_CONC and np.isfinite(he_pit_depth_um) and he_pit_depth_um > 0 and np.isfinite(icpms_pit_depth_um) and icpms_pit_depth_um > 0:
            depth_um = self._compute_depth_axis_um(time_roi, icpms_pit_depth_um)
            if depth_um is not None:
                kernels = self.kernel_sim.get_kernels(he_depth_um=he_pit_depth_um, he_diameter_um=he_pit_diam_um)

        for r in range(MC_N_REPLICATES):
            pseudo_dict = {}
            for el in self.elements:
                y = signal_clean[el].astype(float, copy=True)
                sigma = noise_sd[el]
                if MC_INCLUDE_SIGNAL_NOISE and sigma > 0:
                    y = y + rng.normal(0.0, sigma, size=y.shape)

                net = y - baseline_draws[el][r]
                s = sens_base[el] * sens_mult_draws[el][r]
                valid = np.isfinite(net) & np.isfinite(s) & (s > 0)

                pseudo = np.zeros_like(net, dtype=float)
                pseudo[valid] = net[valid] / s[valid]
                pseudo = np.clip(pseudo, 0, None)
                pseudo_dict[el] = pseudo

            if using_si_derived_zr():
                pseudo_dict = apply_synthetic_zr_from_si(pseudo_dict, self.elements)

            final_conc_ppm = calculate_final_concentration_ppm_from_pseudo(pseudo_dict, self.elements)

            for el in self.elements:
                conc_export = np.asarray(final_conc_ppm[el], dtype=float)
                if el in OUTPUT_WTPCT:
                    conc_export = conc_export / 10000.0
                if np.any(np.isfinite(conc_export)):
                    conc_reps[el][r] = float(np.nanmean(conc_export))

                kernel_name = target_map.get(el)
                if depth_um is not None and kernel_name in kernels:
                    weighted_reps[el][r] = weighted_conc_from_depth_kernel(
                        depth_um=depth_um,
                        conc_values=np.asarray(final_conc_ppm[el], dtype=float),
                        kernel_dict=kernels[kernel_name],
                    )[0]

        for el in self.elements:
            element_unc[f"{el} Unc"] = mc_uncertainty_half_width(conc_reps[el])

        for el in target_map.keys():
            weighted_unc[f"{el} Weighted Unc"] = mc_uncertainty_half_width(weighted_reps[el])

        return element_unc, weighted_unc

    def process_samples(self, metadata_df, output_folder):
        """Reduce unknown samples, calculate final concentrations and ratios, combine metadata, and collect master-table rows."""
        print(f"Processing {len(self.samples)} samples...")
        ts_folder = os.path.join(output_folder, "Time_Series_Data")
        os.makedirs(ts_folder, exist_ok=True)
        master_results = []
        master_baselines = []

        for samp in self.samples:
            name = samp['name']
            df = samp['raw_df']
            for el in self.elements:
                if el not in df.columns: df[el] = 0.0

            # 1. Metadata (cutoff not used for averages; averages use full profile)
            cutoff_time = SIGNAL_END_DEFAULT
            he_pit_depth_um = np.nan
            he_pit_diam_um = np.nan
            icpms_pit_depth_um = np.nan

            if not metadata_df.empty and 'Analysis Name' in metadata_df.columns:
                meta_row = metadata_df[metadata_df['Analysis Name'] == name]
                if not meta_row.empty:
                    row = meta_row.iloc[0]

                    he_depth_col = _first_existing_column(metadata_df, [
                        'Pit Depth (µm)', 'Pit Depth (um)', 'He Pit Depth (µm)', 'He Pit Depth (um)'
                    ])
                    he_diam_col = _first_existing_column(metadata_df, [
                        'Equivalent Pit Diameter(µm)', 'Equivalent Pit Diameter (µm)',
                        'Pit Diameter (µm)', 'Pit Diameter (um)', 'He Pit Diameter (µm)'
                    ])
                    icpms_depth_col = _first_existing_column(metadata_df, [
                        'Pit Depth ICPMS (µm)', 'Pit Depth ICPMS (um)', 'ICPMS Pit Depth (µm)', 'ICPMS Pit Depth (um)'
                    ])

                    try:
                        if he_depth_col is not None:
                            he_pit_depth_um = float(row[he_depth_col])
                    except Exception:
                        he_pit_depth_um = np.nan
                    try:
                        if he_diam_col is not None:
                            he_pit_diam_um = float(row[he_diam_col])
                    except Exception:
                        he_pit_diam_um = np.nan
                    try:
                        if icpms_depth_col is not None:
                            icpms_pit_depth_um = float(row[icpms_depth_col])
                    except Exception:
                        icpms_pit_depth_um = np.nan

                    # Original cutoff logic (for legacy mean concentrations)
                    try:
                        total_depth = float(row['Pit Depth ICPMS (µm)']) if 'Pit Depth ICPMS (µm)' in row.index else icpms_pit_depth_um
                        cutoff_depth = float(row['Depth over Alpha Distance'])
                        drill_time = SIGNAL_END_DEFAULT - SIGNAL_START
                        drill_rate = total_depth / drill_time
                        if drill_rate > 0 and cutoff_depth > 0:
                            calc_time = SIGNAL_START + (total_depth - cutoff_depth) / drill_rate
                            cutoff_time = min(calc_time, SIGNAL_END_DEFAULT)
                    except Exception:
                        pass

            # 2. Baseline
            base_df = df[(df['Time'] >= BASELINE_START) & (df['Time'] < BASELINE_END)].copy()
            base_vals = pd.Series(index=self.elements, dtype='float64')
            for el in self.elements:
                clean_base = clean_signal_series(base_df[el])
                base_vals[el] = clean_base.mean() 
            
            base_stats_export = base_vals.copy()
            base_stats_export['Analysis Name'] = name
            master_baselines.append(base_stats_export)
            
            # 3. Signal Clean & Subtract
            proc_df = df.copy()
            for el in self.elements:
                proc_df[el] = clean_signal_series(proc_df[el]) 
                proc_df[el] = proc_df[el] - base_vals[el]
            
            # Time-resolved interpolated sensitivity trace (drift + downhole)
            sens_trace = self.get_interpolated_sensitivity_trace(
                samp['timestamp'],
                proc_df['Time'].to_numpy(dtype=float)
            )
            
            # 3b. Apply exactly one selected downhole-correction pathway.
            #     DOWNHOLE_CORRECTION_METHOD is a single mutually exclusive
            #     selector: none, predefined, or sample_profile.
            if downhole_correction_enabled():
                time_arr = proc_df['Time'].to_numpy(dtype=float)
                for el in self.elements:
                    frac_curve = evaluate_downhole_fractionation_curve(
                        time_arr, el, self.downhole_correction
                    )
                    if frac_curve is not None and el in sens_trace:
                        sens_trace[el] = np.asarray(sens_trace[el], dtype=float) * frac_curve

            # 4. Concentration calculations
            conc_df = pd.DataFrame({'Time': proc_df['Time']})
            scalar_sens = self.get_interpolated_sensitivity(samp['timestamp'])  # fallback / legacy
            pseudo_dict = {}
            for el in self.elements:
                y = proc_df[el].to_numpy(dtype=float)
                s = np.asarray(sens_trace.get(el, np.full_like(y, np.nan)), dtype=float)

                # Fallback to scalar sensitivity if time-resolved trace is unavailable
                if (not np.any(np.isfinite(s) & (s > 0))) and np.isfinite(get_nist_concentration(el)):
                    s_scalar = scalar_sens.get(el, np.nan)
                    if np.isfinite(s_scalar) and s_scalar > 0:
                        s = np.full_like(y, float(s_scalar), dtype=float)

                valid = np.isfinite(y) & np.isfinite(s) & (s > 0)
                pseudo = np.zeros_like(y, dtype=float)
                pseudo[valid] = y[valid] / s[valid]
                pseudo = np.clip(pseudo, 0, None)

                pseudo_dict[el] = pseudo
                conc_df[f"Pseudo_{el}"] = pseudo

            # Optional Si-Hf-derived Zr replacement
            if using_si_derived_zr():
                pseudo_dict = apply_synthetic_zr_from_si(pseudo_dict, self.elements)
                for el in self.elements:
                    conc_df[f"Pseudo_{el}"] = pseudo_dict[el]

            final_conc_ppm = calculate_final_concentration_ppm_from_pseudo(pseudo_dict, self.elements)

            mass_df = pd.DataFrame(index=conc_df.index)
            virtual_total_mass_sum = pd.Series(0.0, index=conc_df.index, dtype='float64')
            for el in self.elements:
                mass_val = pd.Series(final_conc_ppm[el], index=conc_df.index, dtype='float64') * get_element_factor(el)
                mass_df[f"Mass_{el}"] = mass_val
                virtual_total_mass_sum += mass_val

            safe_sum = virtual_total_mass_sum.replace(0, np.nan)

            # Final Concentrations
            final_conc_df = pd.DataFrame({'Time': proc_df['Time']})
            for el in self.elements:
                real_conc_ppm = np.asarray(final_conc_ppm[el], dtype=float)
                if el in OUTPUT_WTPCT:
                    final_conc_df[el] = real_conc_ppm / 10000.0
                else:
                    final_conc_df[el] = real_conc_ppm

            # Phase Proportions
            for group_name, symbols in PHASE_GROUPS.items():
                phase_mass = pd.Series(0.0, index=conc_df.index, dtype='float64')
                found_any = False
                for el in self.elements:
                    sym = get_element_symbol(el)
                    if sym in symbols:
                        phase_mass += mass_df[f"Mass_{el}"]
                        found_any = True
                if found_any:
                    final_conc_df[group_name] = (phase_mass / safe_sum * 100.0).fillna(0)
                else:
                    final_conc_df[group_name] = 0.0

            # Excess SiO2 (conservative minimum estimate)
            # Subtract the maximum plausible Si consumed by all other phases
            # from the total measured Si. Any remainder is "excess" SiO2 that
            # cannot be accounted for by the detected non-Si elements.
            si_col = next((el for el in self.elements if get_element_symbol(el) == "Si"), None)
            if si_col is not None and si_col in MOLAR_MASS:
                n_si_total = pd.Series(final_conc_ppm[si_col], index=conc_df.index, dtype='float64') / MOLAR_MASS[si_col]

                n_si_consumed = pd.Series(0.0, index=conc_df.index, dtype='float64')
                for el in self.elements:
                    sym = get_element_symbol(el)
                    if sym in MAX_SI_PER_MOL and el in MOLAR_MASS:
                        n_el = pd.Series(final_conc_ppm[el], index=conc_df.index, dtype='float64') / MOLAR_MASS[el]
                        n_si_consumed += MAX_SI_PER_MOL[sym] * n_el

                n_si_excess = n_si_total - n_si_consumed
                excess_sio2_mass = n_si_excess * M_SIO2

                # Express as % of total virtual component mass
                final_conc_df["Excess_SiO2_Pct"] = (excess_sio2_mass / safe_sum * 100.0).fillna(0)
            else:
                final_conc_df["Excess_SiO2_Pct"] = 0.0

            # ----------------------------------------------------------
            # 5. Time-resolved U/Pb ages (requires GJ-1 calibration)
            # ----------------------------------------------------------
            upb_enabled = bool(self.ff_data)
            if upb_enabled:
                ff = self._interpolate_ff(samp['timestamp'])
                ff_trace = self.get_interpolated_ff_trace(proc_df['Time'].to_numpy(float))

                # Net CPS from proc_df (already baseline-subtracted + MAD-cleaned)
                u238_net = np.clip(proc_df['U238'].to_numpy(float), 0, None) if 'U238' in proc_df.columns else np.zeros(len(proc_df))
                pb206_net = np.clip(proc_df['Pb206'].to_numpy(float), 0, None) if 'Pb206' in proc_df.columns else np.zeros(len(proc_df))
                pb207_net = np.clip(proc_df['Pb207'].to_numpy(float), 0, None) if 'Pb207' in proc_df.columns else np.zeros(len(proc_df))
                u235_net  = np.clip(proc_df['U235'].to_numpy(float), 0, None) if 'U235' in proc_df.columns else np.zeros(len(proc_df))
                
                with np.errstate(divide='ignore', invalid='ignore'):
                    # Corrected 206Pb/238U
                    raw_68 = np.where(u238_net > 0, pb206_net / u238_net, np.nan)
                    corr_68 = raw_68 * ff_trace
                    
                    # 207Pb/206Pb  (no matrix correction needed — same element)
                    ratio_76 = np.where(pb206_net > 0, pb207_net / pb206_net, np.nan)
                    
                    # 207Pb/235U derived:  (207/206) × (206/238) × 137.818
                    corr_75 = ratio_76 * corr_68 * U238_U235_RATIO
                
                final_conc_df['206Pb/238U']          = corr_68
                final_conc_df['206Pb/238U Age (Ma)']  = calc_age_206_238(corr_68)
                final_conc_df['207Pb/235U']          = corr_75
                final_conc_df['207Pb/235U Age (Ma)']  = calc_age_207_235(corr_75)
                final_conc_df['207Pb/206Pb']         = ratio_76

            # Filter Final Output
            final_conc_df = final_conc_df[(final_conc_df['Time'] >= SIGNAL_START) & (final_conc_df['Time'] <= SIGNAL_END_DEFAULT)].copy()

            if FIX_FINAL_PROFILE_ENDPOINTS and not final_conc_df.empty:
                for col in final_conc_df.columns:
                    if col in ['Time', 'Depth_um']:
                        continue
                    if pd.api.types.is_numeric_dtype(final_conc_df[col]):
                        final_conc_df[col] = stabilize_profile_endpoints(final_conc_df[col].to_numpy(dtype=float), fix_first=FINAL_PROFILE_FIX_FIRST_POINT, fix_last=FINAL_PROFILE_FIX_LAST_POINT)

            depth_axis_roi = self._compute_depth_axis_um(final_conc_df['Time'].values, icpms_pit_depth_um)
            if depth_axis_roi is not None:
                final_conc_df.insert(1, 'Depth_um', depth_axis_roi)

            # Stats for full profile (21–90 s); optional cutoff is applied below for U/Th only
            roi_data = final_conc_df.copy()
            
            if roi_data.empty: continue

            mc_element_unc, mc_weighted_unc = self._compute_mc_uncertainties(
                sample_name=name,
                sample_time=samp['timestamp'],
                df=df,
                he_pit_depth_um=he_pit_depth_um,
                he_pit_diam_um=he_pit_diam_um,
                icpms_pit_depth_um=icpms_pit_depth_um,
            )

            stats = {'Analysis Name': name, 'Timestamp': samp['timestamp']}
            
            for el in self.elements:
                valid_trace = roi_data[el].dropna()
                if valid_trace.empty:
                    stats[f"{el} Conc"] = 0
                    stats[f"{el} Unc"] = 0
                    continue
                # --- STATS: MEAN ---
                stats[f"{el} Conc"] = valid_trace.mean()
                mc_unc = mc_element_unc.get(f"{el} Unc", np.nan)
                if np.isfinite(mc_unc):
                    stats[f"{el} Unc"] = mc_unc
                else:
                    stats[f"{el} Unc"] = calculate_mssd_uncertainty(valid_trace)
            
            u_th_cutoff_depth_um = np.nan
            if np.isfinite(he_pit_depth_um) and he_pit_depth_um > 0:
                u_th_cutoff_depth_um = float(he_pit_depth_um) + float(ZIRCON_ALPHA_EJECTION_DISTANCE_UM)

            for el in ['U238', 'Th232']:
                if el not in roi_data.columns:
                    continue
                if str(PARENT_CONC_SUMMARY_METHOD).lower() == 'average_cutoff':
                    stats[f"{el} Conc"] = compute_cutoff_average(
                        values=roi_data[el].to_numpy(dtype=float),
                        depth_um=roi_data['Depth_um'].to_numpy(dtype=float) if 'Depth_um' in roi_data.columns else None,
                        max_depth_um=u_th_cutoff_depth_um,
                    )

            for group_name in PHASE_GROUPS.keys():
                if group_name in roi_data.columns:
                    # --- STATS: MEAN ---
                    stats[group_name] = roi_data[group_name].mean()

            # Excess SiO2 stats
            if "Excess_SiO2_Pct" in roi_data.columns:
                stats["Excess_SiO2_Pct"] = roi_data["Excess_SiO2_Pct"].mean()

            for metric_el in ['U238', 'Th232', 'Ca42']:
                        if metric_el in self.elements:
                            conc_trace = roi_data[metric_el].values
                            base_name = metric_el.replace('238','').replace('232','').replace('42','')
                            
                            # Calculate the simplified metrics on absolute concentrations
                            metrics = evaluate_zonation(roi_data['Time'].values, conc_trace)
                            
                            # Write exactly two columns per element
                            stats[f"{base_name}_Zoning_Magnitude"] = metrics["zonation_magnitude"]
                            stats[f"{base_name}_Zoning_Erraticness"] = metrics["zonation_erraticness"]


            # --- U/Pb age summary statistics ---
            if upb_enabled and '206Pb/238U Age (Ma)' in roi_data.columns:
                ff_sys_pct = self._ff_systematic_2se_pct()

                # 206Pb/238U ratio & age
                r68_trace = roi_data['206Pb/238U'].dropna()
                age68_trace = roi_data['206Pb/238U Age (Ma)'].dropna()
                if not r68_trace.empty:
                    mean_r68 = r68_trace.mean()
                    int_2se_pct = (calculate_mssd_uncertainty(r68_trace) / mean_r68 * 100.0) if mean_r68 > 0 else np.nan
                    total_pct = np.sqrt(int_2se_pct**2 + ff_sys_pct**2) if np.isfinite(int_2se_pct) else np.nan

                    stats['206Pb/238U'] = mean_r68
                    stats['206Pb/238U 2SE%'] = total_pct

                    mean_age68 = age68_trace.mean()
                    stats['206Pb/238U Age (Ma)'] = mean_age68
                    # Propagate ratio uncertainty to age:  δt = δR / [λ(1+R)] / 1e6
                    if np.isfinite(total_pct) and mean_r68 > 0:
                        dR = mean_r68 * total_pct / 100.0
                        stats['206Pb/238U Age 2SE (Ma)'] = dR / (LAMBDA_U238 * (1.0 + mean_r68)) / 1e6
                    else:
                        stats['206Pb/238U Age 2SE (Ma)'] = np.nan

                    stats['206Pb/238U Internal 2SE%'] = int_2se_pct
                    stats['206Pb/238U Systematic 2SE%'] = ff_sys_pct
                    stats['FF applied'] = self._interpolate_ff(samp['timestamp'])
                else:
                    for k in ['206Pb/238U', '206Pb/238U 2SE%', '206Pb/238U Age (Ma)',
                              '206Pb/238U Age 2SE (Ma)', '206Pb/238U Internal 2SE%',
                              '206Pb/238U Systematic 2SE%', 'FF applied']:
                        stats[k] = np.nan

                # 207Pb/235U age
                age75_trace = roi_data['207Pb/235U Age (Ma)'].dropna() if '207Pb/235U Age (Ma)' in roi_data.columns else pd.Series(dtype=float)
                stats['207Pb/235U Age (Ma)'] = age75_trace.mean() if not age75_trace.empty else np.nan

                # 207Pb/206Pb ratio & age
                r76_trace = roi_data['207Pb/206Pb'].dropna() if '207Pb/206Pb' in roi_data.columns else pd.Series(dtype=float)
                if not r76_trace.empty:
                    mean_r76 = r76_trace.mean()
                    stats['207Pb/206Pb'] = mean_r76
                    stats['207Pb/206Pb 2SE abs'] = calculate_mssd_uncertainty(r76_trace)
                    stats['207Pb/206Pb Age (Ma)'] = calc_age_207_206(mean_r76)
                else:
                    stats['207Pb/206Pb'] = np.nan
                    stats['207Pb/206Pb 2SE abs'] = np.nan
                    stats['207Pb/206Pb Age (Ma)'] = np.nan

                # 204Pb flag (common-Pb contamination indicator)
                pb204_col = 'Pb204' if 'Pb204' in roi_data.columns else None
                stats['204Pb flag'] = bool(roi_data[pb204_col].mean() > 100) if pb204_col else False

                # Zonation metrics on the 206Pb/238U age trace
                if not age68_trace.empty and len(age68_trace) >= 6:
                    age_zon = evaluate_zonation(roi_data.loc[age68_trace.index, 'Time'].values,
                                                age68_trace.values)
                    stats['Age68_Zoning_Magnitude']   = age_zon['zonation_magnitude']
                    stats['Age68_Zoning_Erraticness'] = age_zon['zonation_erraticness']
                else:
                    stats['Age68_Zoning_Magnitude']   = np.nan
                    stats['Age68_Zoning_Erraticness'] = np.nan

            # Additional parent-source weighted concentrations (U/Th/Sm) using reverse-MC depth kernels
            self._append_weighted_parent_concentrations(
                stats=stats,
                final_conc_df=final_conc_df,
                he_pit_depth_um=he_pit_depth_um,
                he_pit_diam_um=he_pit_diam_um,
                icpms_pit_depth_um=icpms_pit_depth_um,
            )

            if str(PARENT_CONC_SUMMARY_METHOD).lower() == 'weighted':
                for el in ['U238', 'Th232', 'Sm147']:
                    wkey = f"{el} Weighted Conc"
                    if np.isfinite(stats.get(wkey, np.nan)):
                        stats[f"{el} Conc"] = stats[wkey]

            for key, val in mc_weighted_unc.items():
                if np.isfinite(val):
                    stats[key] = val

            master_results.append(stats)
            ts_path = os.path.join(ts_folder, f"{name}.xlsx")
            final_conc_df.to_excel(ts_path, index=False)
            self.plot_sample(final_conc_df, name, ts_folder, cutoff_time, icpms_pit_depth_um)

        return pd.DataFrame(master_results), pd.DataFrame(master_baselines)


    def _compute_depth_axis_um(self, time_values, icpms_pit_depth_um):
        """Convert a time axis to an approximate ablation-depth axis using metadata-derived pit depth."""
        if not np.isfinite(icpms_pit_depth_um) or icpms_pit_depth_um <= 0:
            return None
        drill_time = (SIGNAL_END_DEFAULT - SIGNAL_START)
        if drill_time <= 0:
            return None
        drill_rate = icpms_pit_depth_um / drill_time  # µm/s
        t = np.asarray(time_values, dtype=float)
        depth_um = (t - SIGNAL_START) * drill_rate
        depth_um = np.clip(depth_um, 0.0, None)
        return depth_um

    def _append_weighted_parent_concentrations(self, stats, final_conc_df, he_pit_depth_um, he_pit_diam_um, icpms_pit_depth_um):
        """Append depth-kernel-weighted U, Th, and Sm concentrations for each sample when enabled."""
        # Weighted concentrations are additional outputs; legacy averages remain unchanged.
        target_map = {
            'U238': 'U combined',
            'Th232': 'Th232 chain',
            'Sm147': 'Sm147 chain',
        }

        # Initialize output columns (NaN if metadata/element unavailable)
        for el in target_map.keys():
            stats[f"{el} Weighted Conc"] = np.nan
            stats[f"{el} Weighted Unc"] = np.nan
            stats[f"{el} Weighted Kernel Coverage"] = np.nan

        if not ENABLE_PARENT_WEIGHTED_CONC:
            return

        if final_conc_df.empty:
            return

        if (not np.isfinite(he_pit_depth_um)) or (he_pit_depth_um <= 0):
            return
        if (not np.isfinite(icpms_pit_depth_um)) or (icpms_pit_depth_um <= 0):
            return

        depth_um = self._compute_depth_axis_um(final_conc_df['Time'].values, icpms_pit_depth_um)
        if depth_um is None:
            return

        # He diameter is read from metadata for completeness/future extension; z-kernel depends on He depth.
        kernels = self.kernel_sim.get_kernels(he_depth_um=he_pit_depth_um, he_diameter_um=he_pit_diam_um)

        for el, kernel_name in target_map.items():
            if el not in final_conc_df.columns:
                continue
            if kernel_name not in kernels:
                continue

            wmean, coverage, _, wunc = weighted_conc_from_depth_kernel(
                depth_um=depth_um,
                conc_values=final_conc_df[el].to_numpy(dtype=float),
                kernel_dict=kernels[kernel_name],
            )
            stats[f"{el} Weighted Conc"] = wmean
            stats[f"{el} Weighted Unc"] = wunc
            stats[f"{el} Weighted Kernel Coverage"] = coverage

    def plot_sample(self, df, name, folder, cutoff_time, icpms_pit_depth_um=np.nan):
            """Save a multi-panel diagnostic plot for one sample, including element profiles, ratios, and optional depth scale."""
            if df.empty: return
            time = df['Time']
            elem_cols = [c for c in df.columns if c in self.elements]
            phase_cols = [c for c in df.columns if c in PHASE_GROUPS.keys()]
            if "Excess_SiO2_Pct" in df.columns:
                phase_cols.append("Excess_SiO2_Pct")
            
            # U/Pb age columns to plot
            upb_cols = [c for c in ['206Pb/238U Age (Ma)', '207Pb/235U Age (Ma)'] if c in df.columns]
            
            all_plot_cols = elem_cols + phase_cols + upb_cols
            
            # Skip profiles that contain no real data (all zero, all NaN, or all non-positive)
            all_plot_cols = [c for c in all_plot_cols if df[c].abs().sum() > 0 and df[c].notna().any()]
            
            num_vars = len(all_plot_cols)
            if num_vars == 0: return
    
            # FIX: The height is now 2 inches multiplied by the number of plots
            # This prevents the "compressed" or "unreadable" look.
            fig, axes = plt.subplots(num_vars, 1, figsize=(10, 2 * num_vars), sharex=True)
            if num_vars == 1: axes = [axes]
            
            fig.suptitle(f"Sample: {name} (Time Resolved Data)", fontsize=14, fontweight='bold')
            
            for i, col_name in enumerate(all_plot_cols):
                ax = axes[i]
                y_vals = df[col_name]
                
                if col_name in elem_cols:
                    unit = "wt%" if col_name in OUTPUT_WTPCT else "ppm"
                    color = 'tab:blue'
                    label = f"{col_name} ({unit})"
                elif col_name in upb_cols:
                    unit = "Ma"
                    color = 'tab:red'
                    label = col_name
                else:
                    unit = "%"
                    color = 'tab:orange' if "Excess" in col_name else 'tab:green'
                    display_name = col_name.replace("_Pct", "").replace("_", " ")
                    if "Excess" in col_name:
                        label = f"{display_name} ({unit})"
                    else:
                        label = f"{display_name} Phase ({unit})"
                
                ax.plot(time, y_vals, label=label, color=color, linewidth=1)
                
                # ROI cutoff line has been removed from here
                
                ax.set_ylabel(unit, fontsize=9)
                ax.legend(loc='upper right', fontsize=8)
                ax.grid(True, which='both', linestyle='--', linewidth=0.5, alpha=0.7)
                
            axes[-1].set_xlabel("Time (s)")
    
            # Secondary x-axis below: depth (µm)
            depth_um_axis = self._compute_depth_axis_um(df['Time'].values, icpms_pit_depth_um)
            if depth_um_axis is not None:
                t_vals = np.asarray(df['Time'].values, dtype=float)
                t0, t1 = float(np.nanmin(t_vals)), float(t_vals[-1])
                d0, d1 = float(depth_um_axis[0]), float(depth_um_axis[-1])
                
                if np.isfinite(t0) and np.isfinite(t1) and (t1 != t0):
                    slope = (d1 - d0) / (t1 - t0)
                    secax = axes[-1].secondary_xaxis(
                        'bottom',
                        functions=(
                            lambda tt, _t0=t0, _d0=d0, _m=slope: _d0 + (np.asarray(tt) - _t0) * _m,
                            lambda dd, _t0=t0, _d0=d0, _m=slope: _t0 + (np.asarray(dd) - _d0) / _m if _m != 0 else np.asarray(dd) * np.nan,
                        )
                    )
                    secax.set_xlabel("Depth (µm)")
                    secax.spines['bottom'].set_position(('outward', 35))
    
            plt.tight_layout(rect=[0, 0.05, 1, 0.98])
            out_path = os.path.join(folder, f"{name}.png")
            # Each saved sample plot shows time-resolved concentrations, U-Pb ratios,
            # and a depth axis when pit-depth metadata are available.
            plt.savefig(out_path, dpi=300, bbox_inches='tight')
            plt.close(fig)

# ----------------------------------------------------------------------
# GUI & EXECUTION 
# ----------------------------------------------------------------------

def get_qt_app():
    """Ensures a QApplication instance exists for the file dialogs."""
    app = QApplication.instance()
    if app is None:
        app = QApplication(sys.argv)
    return app

def select_files_gui():
    """Open a file dialog for selecting all FIN2 files from the analytical session."""
    get_qt_app()
    file_paths, _ = QFileDialog.getOpenFileNames(
        None,
        'Select .FIN2 Files (Standards AND Samples)',
        '',
        'FIN2 Files (*.FIN2);;All files (*.*)'
    )
    return file_paths

def select_metadata_gui():
    """Open a file dialog for selecting an optional metadata workbook."""
    get_qt_app()
    path, _ = QFileDialog.getOpenFileName(
        None,
        'Select Metadata Excel (Optional)',
        '',
        'Excel Files (*.xlsx)'
    )
    return path

def select_output_gui():
    """Open a folder-selection dialog for choosing where outputs should be written."""
    get_qt_app()
    path = QFileDialog.getExistingDirectory(None, 'Select Output Folder')
    return path

def save_master_excel(results_df, baselines_df, folder, gj1_data=None):
    """Write the master results workbook, including results, baseline data, and optional GJ-1 calibration summaries."""
    output_path = os.path.join(folder, "Master_Results_Zircon_Weighted.xlsx")
    wb = Workbook()
    
    ws1 = wb.active
    ws1.title = "Results"
    for r in dataframe_to_rows(results_df, index=False, header=True):
        ws1.append(r)
        
    ws2 = wb.create_sheet("Baselines")
    if 'Analysis Name' not in baselines_df.columns:
        baselines_df = baselines_df.reset_index()
    for r in dataframe_to_rows(baselines_df, index=False, header=True):
        ws2.append(r)

    # GJ-1 standard summary (U/Pb calibration)
    if gj1_data:
        ws3 = wb.create_sheet("GJ1 Standards")
        gj1_df = pd.DataFrame(gj1_data)
        for r in dataframe_to_rows(gj1_df, index=False, header=True):
            ws3.append(r)

        ws4 = wb.create_sheet("UPb Summary")
        ff_arr = np.array([d['ff_206_238'] for d in gj1_data])
        summary = [
            ("GJ-1 accepted age (Ma)", GJ1_AGE_MA),
            ("GJ-1 true 206Pb/238U",   f"{GJ1_TRUE_206_238:.8f}"),
            ("N GJ-1 analyses",         len(gj1_data)),
            ("Mean FF",                 f"{np.mean(ff_arr):.6f}"),
            ("2SD FF (%)",              f"{2*np.std(ff_arr,ddof=1)/np.mean(ff_arr)*100:.2f}"),
            ("2SE FF (%)",              f"{2*np.std(ff_arr,ddof=1)/np.sqrt(len(ff_arr))/np.mean(ff_arr)*100:.2f}"),
        ]
        ws4.append(["Parameter", "Value"])
        for k, v in summary:
            ws4.append([k, v])

    wb.save(output_path)
    print(f"Master file saved to: {output_path}")

def main():
    """Run the complete GUI-based batch reduction workflow from configuration validation to final Excel export."""
    try:
        validate_configuration()
    except ValueError as exc:
        print(f"Configuration error: {exc}")
        return

    print(f"Downhole correction method: {DOWNHOLE_CORRECTION_METHOD}")

    # 1. Start the master application and save it to 'app' so it doesn't get deleted
    app = get_qt_app()

    print("Select FIN2 Data Files...")
    files = select_files_gui()
    if not files: 
        print("No files selected. Exiting.")
        return

    print("Select Metadata File (Cancel if none)...")
    meta_path = select_metadata_gui()
    metadata_df = pd.DataFrame()
    if meta_path:
        metadata_df = pd.read_excel(meta_path)
    
    print("Select Output Folder...")
    out_folder = select_output_gui()
    if not out_folder: 
        print("No output folder selected. Exiting.")
        return

    batch = LaserAblationBatch()
    batch.load_files(files)
    
    if not batch.standards:
        print(f"Error: No {STANDARD_NAME_START} standards found (filename must start with '{STANDARD_NAME_START}')")
        return

    batch.process_baselines_and_standards(out_folder)
    batch.process_gj1_standards(out_folder)
    batch.build_sample_downhole_correction(out_folder)
    results_df, baselines_df = batch.process_samples(metadata_df, out_folder)
    save_master_excel(results_df, baselines_df, out_folder, gj1_data=batch.ff_data)
    print("\n--- Processing Complete ---")

if __name__ == "__main__":
    main()

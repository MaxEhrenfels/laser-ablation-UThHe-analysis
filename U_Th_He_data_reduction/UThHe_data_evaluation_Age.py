#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Publication-ready (U-Th-Sm)/He age calculator for zircon spot-ablation data.

Purpose
-------
This script combines three Excel workbooks produced by preceding reduction
steps and calculates laser-ablation zircon (U-Th-Sm)/He dates for each analysis.

Basic instructions
------------------
1. Install the required Python packages:

       python -m pip install pandas openpyxl

2. Prepare three Excel workbooks with matching values in the "Analysis Name"
   column:

   a) ICP-MS parent-nuclide workbook, sheet "Results" by default.
      The script can use either the average columns

          U238 Conc, U238 Unc, Th232 Conc, Th232 Unc, Sm147 Conc, Sm147 Unc

      or the weighted columns

          U238 Weighted Conc, U238 Weighted Unc,
          Th232 Weighted Conc, Th232 Weighted Unc,
          Sm147 Weighted Conc, Sm147 Weighted Unc

   b) Quad/He workbook, sheet "Quantified" by default, containing

          Analysis Name, 4He (ncc), 4He Uncertainty (ncc)

   c) Pit-volume workbook, sheet "Sheet1" by default, containing

          Analysis Name, Pit Volume (um3), Pit Volume Uncertainty (um3)

      The micro symbol is also accepted in these two volume column names:

          Pit Volume (µm3), Pit Volume Uncertainty (µm3)

3. Set CONCENTRATION_MODE below to "average", "weighted", or "auto".

4. Run the script from a terminal or Python editor:

       python UThHe_data_evaluation_Zircon_Age_publication_ready.py

   File dialogs will ask for the ICP-MS workbook, the SFT/He workbook, the
   pit-volume workbook, and the output file name.

5. Optional command-line usage is also supported:

       python UThHe_data_evaluation_Zircon_Age_publication_ready.py \
           icpms.xlsx sft.xlsx volume.xlsx output.xlsx

Output
------
The output workbook contains the merged input columns plus four calculated
columns:

       4He (nmol/g)
       4He Uncertainty (nmol/g)
       Date (Ma)
       Date Uncertainty (Ma)

Important notes
---------------
- Ages are calculated from the standard U-Th-Sm/He ingrowth equation using
  238U, 235U inferred from the natural 238U/235U ratio, 232Th, and 147Sm.
- The calculation assumes present-day parent nuclide concentrations in atoms/g
  and radiogenic 4He in atoms/g.
- Helium concentration is calculated from measured 4He in ncc, pit volume, and
  zircon density. The default zircon density is 4.6 g/cm3.
- This script does not apply alpha-ejection/Ft corrections, blank corrections,
  matrix-specific calibration corrections, or common-He corrections. Apply
  those corrections upstream or add them explicitly if required.
- Analyses that are not present in all three input workbooks are reported and
  skipped.
"""

from __future__ import annotations

import math
import sys
from pathlib import Path
from typing import Dict, Mapping, Optional, Sequence, Tuple

import pandas as pd


# =============================================================================
# USER SETTINGS
# =============================================================================

# Choose which parent concentration columns to use:
#   "weighted" -> require weighted parent concentration and uncertainty columns
#   "average"  -> require average parent concentration and uncertainty columns
#   "auto"     -> use weighted columns if complete; otherwise use average columns
CONCENTRATION_MODE = "average"

# Default sheet names in the three input workbooks.
ICPMS_SHEET_NAME = "Results"
SFT_SHEET_NAME = "Quantified"
VOLUME_SHEET_NAME = "Sheet1"

# Zircon density used to convert pit volume and 4He amount to nmol/g.
DENSITY_ZIRCON_G_CM3 = 4.6


# =============================================================================
# INPUT / OUTPUT COLUMN NAMES
# =============================================================================

ANALYSIS_NAME_COL = "Analysis Name"

HE_NCC_COL = "4He (ncc)"
HE_NCC_UNC_COL = "4He Uncertainty (ncc)"
HE_NMOL_G_COL = "4He (nmol/g)"
HE_NMOL_G_UNC_COL = "4He Uncertainty (nmol/g)"

# The original workflow used the micro symbol. ASCII aliases are accepted below
# to make the script easier to use across operating systems and editors.
PIT_VOLUME_COL_ALIASES = ("Pit Volume (µm3)", "Pit Volume (um3)")
PIT_VOLUME_UNC_COL_ALIASES = (
    "Pit Volume Uncertainty (µm3)",
    "Pit Volume Uncertainty (um3)",
)

DATE_COL = "Date (Ma)"
DATE_UNC_COL = "Date Uncertainty (Ma)"

PARENT_KEYS = ("U238", "Th232", "Sm147")

AVERAGE_CONC_COLUMNS: Dict[str, str] = {
    "U238": "U238 Conc",
    "Th232": "Th232 Conc",
    "Sm147": "Sm147 Conc",
}
AVERAGE_UNC_COLUMNS: Dict[str, str] = {
    "U238": "U238 Unc",
    "Th232": "Th232 Unc",
    "Sm147": "Sm147 Unc",
}
WEIGHTED_CONC_COLUMNS: Dict[str, str] = {
    "U238": "U238 Weighted Conc",
    "Th232": "Th232 Weighted Conc",
    "Sm147": "Sm147 Weighted Conc",
}
WEIGHTED_UNC_COLUMNS: Dict[str, str] = {
    "U238": "U238 Weighted Unc",
    "Th232": "Th232 Weighted Unc",
    "Sm147": "Sm147 Weighted Unc",
}


# =============================================================================
# CONSTANTS
# =============================================================================

# Decay constants in yr^-1.
LAMBDA_238 = 1.55125e-10
LAMBDA_235 = 9.8485e-10
LAMBDA_232 = 4.9475e-11
LAMBDA_147 = 6.54e-12

# Natural abundance ratio used to infer 235U atoms from measured 238U atoms.
U238_U235_RATIO = 137.818

# Avogadro constant in atoms/mol. Kept at the same precision as the original
# working script to preserve numerical consistency with prior reductions.
AVOGADRO = 6.022e23

# Conversion from ideal-gas ncc to mol. The original script used 22.414689 cm3
# per mol and multiplied ncc by 1e-12, which is algebraically equivalent to
# ncc * 1e-9 / 22414.689.
MOLAR_VOLUME_STP_CM3_PER_MOL = 22414.689

# Parent concentration conversion factors. These constants are the ppm
# represented by one atom/g, so atoms/g = ppm / factor.
U238_PPM_PER_ATOM_PER_G = 3.95267353e-16
TH232_PPM_PER_ATOM_PER_G = 3.85320492e-16
SM147_PPM_PER_ATOM_PER_G = 2.43957938e-16

# Newton-Raphson controls. The 5 Ga cap prevents unphysical values and protects
# the exponential terms from numerical overflow for poor or malformed inputs.
MAX_AGE_YR = 5.0e9
MAX_NEWTON_STEPS = 100
HE_RESIDUAL_RTOL = 1.0e-6
AGE_STEP_RTOL = 1.0e-12


# =============================================================================
# UNIT CONVERSION AND VALIDATION HELPERS
# =============================================================================


def is_finite_number(value: object) -> bool:
    """Return True if a spreadsheet value can be converted to a finite float."""
    try:
        value_float = float(value)
    except (TypeError, ValueError):
        return False
    return math.isfinite(value_float)


def first_existing_column(df: pd.DataFrame, aliases: Sequence[str]) -> str:
    """Return the first column alias found in a dataframe, or raise an error."""
    for column in aliases:
        if column in df.columns:
            return column
    alias_text = ", ".join(aliases)
    raise ValueError(f"Missing required column. Expected one of: {alias_text}")


def columns_available(df: pd.DataFrame, columns: Mapping[str, str]) -> bool:
    """Return True when all requested columns exist and are not entirely empty."""
    return all(column in df.columns and not df[column].isna().all() for column in columns.values())


def require_columns(df: pd.DataFrame, columns: Sequence[str], source_name: str) -> None:
    """Raise a clear error if a dataframe is missing any required columns."""
    missing_columns = [column for column in columns if column not in df.columns]
    if missing_columns:
        missing_text = ", ".join(missing_columns)
        raise ValueError(f"{source_name} data are missing required column(s): {missing_text}")


def helium_ncc_and_volume_to_nmol_g(
    he_ncc: float,
    pit_volume_um3: float,
    density_g_cm3: float = DENSITY_ZIRCON_G_CM3,
) -> float:
    """
    Convert measured 4He and ablation-pit volume to 4He concentration in nmol/g.

    The calculation follows the original workflow:
    1 ncc = 1e-9 cm3 gas at STP, and 1 um3 = 1e-12 cm3. Therefore sample mass
    is pit_volume_um3 * 1e-12 * density_g_cm3.
    """
    he_mol = he_ncc * 1.0e-9 / MOLAR_VOLUME_STP_CM3_PER_MOL
    sample_mass_g = pit_volume_um3 * 1.0e-12 * density_g_cm3
    he_mol_g = he_mol / sample_mass_g
    return he_mol_g * 1.0e9


def helium_nmol_g_to_atoms_g(he_nmol_g: float) -> float:
    """Convert 4He concentration from nmol/g to atoms/g."""
    return he_nmol_g * 1.0e-9 * AVOGADRO


def parent_ppm_to_atoms_g(parent_ppm: float, ppm_per_atom_per_g: float) -> float:
    """Convert parent-nuclide concentration from ppm by mass to atoms/g."""
    return parent_ppm / ppm_per_atom_per_g


def ppm_uncertainty_to_atoms_g(
    parent_ppm: float,
    parent_ppm_uncertainty: float,
    parent_atoms_g: float,
) -> float:
    """Convert a parent-concentration uncertainty from ppm to atoms/g."""
    if parent_ppm == 0:
        return 0.0
    return (parent_ppm_uncertainty / parent_ppm) * parent_atoms_g


def relative_uncertainty(value: float, uncertainty: float) -> float:
    """Return uncertainty/value, using zero when the value itself is zero."""
    if value == 0:
        return 0.0
    return uncertainty / value


# =============================================================================
# AGE EQUATION AND UNCERTAINTY PROPAGATION
# =============================================================================


def helium_from_parents(
    age_yr: float,
    u238_atoms_g: float,
    th232_atoms_g: float,
    sm147_atoms_g: float,
) -> float:
    """
    Calculate accumulated radiogenic 4He atoms/g for a trial age.

    The 238U, 235U, 232Th, and 147Sm chains produce 8, 7, 6, and 1 alpha
    particles, respectively. Each alpha particle becomes one 4He atom. The 235U
    abundance is inferred from measured 238U using the natural 238U/235U ratio.
    """
    u235_atoms_g = u238_atoms_g / U238_U235_RATIO

    return (
        8.0 * u238_atoms_g * math.expm1(LAMBDA_238 * age_yr)
        + 7.0 * u235_atoms_g * math.expm1(LAMBDA_235 * age_yr)
        + 6.0 * th232_atoms_g * math.expm1(LAMBDA_232 * age_yr)
        + sm147_atoms_g * math.expm1(LAMBDA_147 * age_yr)
    )


def helium_production_rate(
    age_yr: float,
    u238_atoms_g: float,
    th232_atoms_g: float,
    sm147_atoms_g: float,
) -> float:
    """
    Calculate dHe/dt for the U-Th-Sm/He ingrowth equation at a given age.

    This derivative is used by both the Newton-Raphson age solver and the
    first-order uncertainty propagation.
    """
    u235_atoms_g = u238_atoms_g / U238_U235_RATIO

    return (
        8.0 * u238_atoms_g * LAMBDA_238 * math.exp(LAMBDA_238 * age_yr)
        + 7.0 * u235_atoms_g * LAMBDA_235 * math.exp(LAMBDA_235 * age_yr)
        + 6.0 * th232_atoms_g * LAMBDA_232 * math.exp(LAMBDA_232 * age_yr)
        + sm147_atoms_g * LAMBDA_147 * math.exp(LAMBDA_147 * age_yr)
    )


def calc_he_age(
    he_atoms_g: float,
    u238_atoms_g: float,
    th232_atoms_g: float,
    sm147_atoms_g: float,
) -> float:
    """
    Solve the U-Th-Sm/He ingrowth equation for age in years.

    The equation is nonlinear because parent nuclides decay through time. The
    function therefore starts from a linear production-rate estimate and refines
    the solution by Newton-Raphson iteration.
    """
    input_values = (he_atoms_g, u238_atoms_g, th232_atoms_g, sm147_atoms_g)
    if not all(math.isfinite(value) for value in input_values):
        return float("nan")

    if he_atoms_g <= 0 or (u238_atoms_g == 0 and th232_atoms_g == 0 and sm147_atoms_g == 0):
        return 0.0

    production_rate_initial = helium_production_rate(
        age_yr=0.0,
        u238_atoms_g=u238_atoms_g,
        th232_atoms_g=th232_atoms_g,
        sm147_atoms_g=sm147_atoms_g,
    )
    if production_rate_initial == 0:
        return 0.0

    age_yr = he_atoms_g / production_rate_initial
    age_yr = min(age_yr, MAX_AGE_YR)

    for _ in range(MAX_NEWTON_STEPS):
        try:
            he_calculated = helium_from_parents(age_yr, u238_atoms_g, th232_atoms_g, sm147_atoms_g)
            dhe_dt = helium_production_rate(age_yr, u238_atoms_g, th232_atoms_g, sm147_atoms_g)
        except OverflowError:
            return float("nan")

        if dhe_dt == 0:
            return 0.0

        residual = he_calculated - he_atoms_g
        if abs(residual) < HE_RESIDUAL_RTOL * max(he_atoms_g, 1.0):
            break

        age_new = age_yr - residual / dhe_dt
        age_new = max(age_new, 0.0)

        if age_new > MAX_AGE_YR:
            return float("nan")

        if abs(age_new - age_yr) < AGE_STEP_RTOL * max(age_yr, 1.0):
            age_yr = age_new
            break

        age_yr = age_new

    return age_yr


def calc_he_age_uncertainty(
    age_yr: float,
    he_atoms_g_uncertainty: float,
    u238_atoms_g: float,
    u238_atoms_g_uncertainty: float,
    th232_atoms_g: float,
    th232_atoms_g_uncertainty: float,
    sm147_atoms_g: float,
    sm147_atoms_g_uncertainty: float,
) -> float:
    """
    Calculate one-sigma age uncertainty in years by first-order propagation.

    The calculation treats He, U238, Th232, and Sm147 uncertainties as
    independent and propagates them through the implicit U-Th-Sm/He age equation
    using partial derivatives. Covariances are not included.
    """
    input_values = (
        age_yr,
        he_atoms_g_uncertainty,
        u238_atoms_g,
        u238_atoms_g_uncertainty,
        th232_atoms_g,
        th232_atoms_g_uncertainty,
        sm147_atoms_g,
        sm147_atoms_g_uncertainty,
    )
    if not all(math.isfinite(value) for value in input_values):
        return float("nan")

    if age_yr <= 0:
        return 0.0

    try:
        dhe_dt = helium_production_rate(age_yr, u238_atoms_g, th232_atoms_g, sm147_atoms_g)
        dhe_du238 = (
            8.0 * math.expm1(LAMBDA_238 * age_yr)
            + (7.0 / U238_U235_RATIO) * math.expm1(LAMBDA_235 * age_yr)
        )
        dhe_dth232 = 6.0 * math.expm1(LAMBDA_232 * age_yr)
        dhe_dsm147 = math.expm1(LAMBDA_147 * age_yr)
    except OverflowError:
        return float("nan")

    if dhe_dt == 0:
        return 0.0

    variance_age = (
        (he_atoms_g_uncertainty / dhe_dt) ** 2
        + ((dhe_du238 / dhe_dt) * u238_atoms_g_uncertainty) ** 2
        + ((dhe_dth232 / dhe_dt) * th232_atoms_g_uncertainty) ** 2
        + ((dhe_dsm147 / dhe_dt) * sm147_atoms_g_uncertainty) ** 2
    )

    return math.sqrt(max(variance_age, 0.0))


# =============================================================================
# DATAFRAME MERGING AND AGE CALCULATION
# =============================================================================


def choose_concentration_mode(
    df: pd.DataFrame,
    requested_mode: str = "auto",
) -> Tuple[Dict[str, str], Dict[str, str], str]:
    """
    Choose parent concentration and uncertainty columns for U, Th, and Sm.

    The function validates the requested concentration mode and returns two
    dictionaries that map parent keys (U238, Th232, Sm147) to the selected
    concentration and uncertainty column names.
    """
    weighted_ok = columns_available(df, WEIGHTED_CONC_COLUMNS) and columns_available(df, WEIGHTED_UNC_COLUMNS)
    average_ok = columns_available(df, AVERAGE_CONC_COLUMNS) and columns_available(df, AVERAGE_UNC_COLUMNS)

    mode = requested_mode.lower().strip()

    if mode == "weighted":
        if not weighted_ok:
            raise ValueError(
                "CONCENTRATION_MODE is set to 'weighted', but one or more "
                "weighted concentration or uncertainty columns are missing or empty."
            )
        return WEIGHTED_CONC_COLUMNS, WEIGHTED_UNC_COLUMNS, "weighted"

    if mode == "average":
        if not average_ok:
            raise ValueError(
                "CONCENTRATION_MODE is set to 'average', but one or more average "
                "concentration or uncertainty columns are missing or empty."
            )
        return AVERAGE_CONC_COLUMNS, AVERAGE_UNC_COLUMNS, "average"

    if mode == "auto":
        if weighted_ok:
            return WEIGHTED_CONC_COLUMNS, WEIGHTED_UNC_COLUMNS, "weighted"
        if average_ok:
            return AVERAGE_CONC_COLUMNS, AVERAGE_UNC_COLUMNS, "average"
        raise ValueError(
            "Could not find a complete set of parent concentration columns. "
            "Expected either weighted columns or average columns for U238, Th232, and Sm147."
        )

    raise ValueError("CONCENTRATION_MODE must be 'weighted', 'average', or 'auto'.")


def calculate_row_results(
    row: pd.Series,
    conc_cols: Mapping[str, str],
    unc_cols: Mapping[str, str],
    pit_volume_col: str,
    pit_volume_unc_col: str,
) -> Tuple[float, float, float, float]:
    """
    Calculate helium concentration, age, and uncertainties for one analysis.

    Returns
    -------
    tuple
        (he_nmol_g, he_nmol_g_uncertainty, age_ma, age_uncertainty_ma).
    """
    required_columns = [
        HE_NCC_COL,
        HE_NCC_UNC_COL,
        pit_volume_col,
        pit_volume_unc_col,
        *conc_cols.values(),
        *unc_cols.values(),
    ]
    required_values = [row[column] for column in required_columns]

    if not all(is_finite_number(value) for value in required_values):
        return float("nan"), float("nan"), float("nan"), float("nan")

    he_ncc = float(row[HE_NCC_COL])
    he_ncc_uncertainty = float(row[HE_NCC_UNC_COL])
    pit_volume_um3 = float(row[pit_volume_col])
    pit_volume_uncertainty_um3 = float(row[pit_volume_unc_col])

    if he_ncc <= 0 or pit_volume_um3 <= 0:
        return float("nan"), float("nan"), float("nan"), float("nan")

    he_nmol_g = helium_ncc_and_volume_to_nmol_g(
        he_ncc=he_ncc,
        pit_volume_um3=pit_volume_um3,
        density_g_cm3=DENSITY_ZIRCON_G_CM3,
    )
    he_relative_uncertainty = math.sqrt(
        relative_uncertainty(he_ncc, he_ncc_uncertainty) ** 2
        + relative_uncertainty(pit_volume_um3, pit_volume_uncertainty_um3) ** 2
    )
    he_nmol_g_uncertainty = he_nmol_g * he_relative_uncertainty

    he_atoms_g = helium_nmol_g_to_atoms_g(he_nmol_g)
    he_atoms_g_uncertainty = helium_nmol_g_to_atoms_g(he_nmol_g_uncertainty)

    u238_ppm = float(row[conc_cols["U238"]])
    th232_ppm = float(row[conc_cols["Th232"]])
    sm147_ppm = float(row[conc_cols["Sm147"]])

    u238_ppm_uncertainty = float(row[unc_cols["U238"]])
    th232_ppm_uncertainty = float(row[unc_cols["Th232"]])
    sm147_ppm_uncertainty = float(row[unc_cols["Sm147"]])

    u238_atoms_g = parent_ppm_to_atoms_g(u238_ppm, U238_PPM_PER_ATOM_PER_G)
    th232_atoms_g = parent_ppm_to_atoms_g(th232_ppm, TH232_PPM_PER_ATOM_PER_G)
    sm147_atoms_g = parent_ppm_to_atoms_g(sm147_ppm, SM147_PPM_PER_ATOM_PER_G)

    u238_atoms_g_uncertainty = ppm_uncertainty_to_atoms_g(
        parent_ppm=u238_ppm,
        parent_ppm_uncertainty=u238_ppm_uncertainty,
        parent_atoms_g=u238_atoms_g,
    )
    th232_atoms_g_uncertainty = ppm_uncertainty_to_atoms_g(
        parent_ppm=th232_ppm,
        parent_ppm_uncertainty=th232_ppm_uncertainty,
        parent_atoms_g=th232_atoms_g,
    )
    sm147_atoms_g_uncertainty = ppm_uncertainty_to_atoms_g(
        parent_ppm=sm147_ppm,
        parent_ppm_uncertainty=sm147_ppm_uncertainty,
        parent_atoms_g=sm147_atoms_g,
    )

    age_yr = calc_he_age(he_atoms_g, u238_atoms_g, th232_atoms_g, sm147_atoms_g)
    age_yr_uncertainty = calc_he_age_uncertainty(
        age_yr=age_yr,
        he_atoms_g_uncertainty=he_atoms_g_uncertainty,
        u238_atoms_g=u238_atoms_g,
        u238_atoms_g_uncertainty=u238_atoms_g_uncertainty,
        th232_atoms_g=th232_atoms_g,
        th232_atoms_g_uncertainty=th232_atoms_g_uncertainty,
        sm147_atoms_g=sm147_atoms_g,
        sm147_atoms_g_uncertainty=sm147_atoms_g_uncertainty,
    )

    return he_nmol_g, he_nmol_g_uncertainty, age_yr / 1.0e6, age_yr_uncertainty / 1.0e6


def report_missing_analyses(
    icpms_df: pd.DataFrame,
    sft_df: pd.DataFrame,
    volume_df: pd.DataFrame,
) -> None:
    """Print analyses that are missing from one or more input dataframes."""
    icpms_names = set(icpms_df[ANALYSIS_NAME_COL])
    sft_names = set(sft_df[ANALYSIS_NAME_COL])
    volume_names = set(volume_df[ANALYSIS_NAME_COL])
    all_names = icpms_names | sft_names | volume_names

    for analysis_name in sorted(all_names):
        missing_sources = []
        if analysis_name not in sft_names:
            missing_sources.append("SFT/He")
        if analysis_name not in icpms_names:
            missing_sources.append("ICP-MS")
        if analysis_name not in volume_names:
            missing_sources.append("Volume")

        if missing_sources:
            print(
                f"Warning: {analysis_name} is missing {', '.join(missing_sources)} data; "
                "analysis will be skipped."
            )


def combine_dataframes(
    icpms_df: pd.DataFrame,
    sft_df: pd.DataFrame,
    volume_df: pd.DataFrame,
    concentration_mode: str = CONCENTRATION_MODE,
) -> pd.DataFrame:
    """
    Merge ICP-MS, SFT/He, and pit-volume data and calculate zircon dates.

    Dataframes are joined by "Analysis Name" using an inner join. Analyses that
    are not present in all three dataframes are reported and skipped.
    """
    require_columns(icpms_df, [ANALYSIS_NAME_COL], "ICP-MS")
    require_columns(sft_df, [ANALYSIS_NAME_COL, HE_NCC_COL, HE_NCC_UNC_COL], "SFT/He")
    require_columns(volume_df, [ANALYSIS_NAME_COL], "Volume")

    pit_volume_col = first_existing_column(volume_df, PIT_VOLUME_COL_ALIASES)
    pit_volume_unc_col = first_existing_column(volume_df, PIT_VOLUME_UNC_COL_ALIASES)

    report_missing_analyses(icpms_df, sft_df, volume_df)

    combined_df = (
        sft_df.merge(icpms_df, on=ANALYSIS_NAME_COL, how="inner")
        .merge(volume_df, on=ANALYSIS_NAME_COL, how="inner")
    )

    conc_cols, unc_cols, selected_mode = choose_concentration_mode(combined_df, concentration_mode)
    print(f"Using {selected_mode} parent concentrations for all samples.")

    he_nmol_g_list = []
    he_nmol_g_unc_list = []
    date_ma_list = []
    date_ma_unc_list = []

    for index, row in combined_df.iterrows():
        he_nmol_g, he_nmol_g_unc, age_ma, age_ma_unc = calculate_row_results(
            row=row,
            conc_cols=conc_cols,
            unc_cols=unc_cols,
            pit_volume_col=pit_volume_col,
            pit_volume_unc_col=pit_volume_unc_col,
        )

        if math.isnan(age_ma) or math.isnan(age_ma_unc):
            analysis_name = row.get(ANALYSIS_NAME_COL, index)
            print(
                f"Warning: {analysis_name} has missing, non-numeric, or invalid input data; "
                "calculated columns set to NaN."
            )

        he_nmol_g_list.append(he_nmol_g)
        he_nmol_g_unc_list.append(he_nmol_g_unc)
        date_ma_list.append(age_ma)
        date_ma_unc_list.append(age_ma_unc)

    output_df = combined_df.copy()
    insert_calculated_columns(output_df, pit_volume_unc_col, he_nmol_g_list, he_nmol_g_unc_list, date_ma_list, date_ma_unc_list)

    return output_df


def insert_calculated_columns(
    df: pd.DataFrame,
    pit_volume_unc_col: str,
    he_nmol_g: Sequence[float],
    he_nmol_g_uncertainty: Sequence[float],
    dates_ma: Sequence[float],
    date_uncertainties_ma: Sequence[float],
) -> None:
    """Insert calculated columns near related input columns in the output table."""
    if HE_NMOL_G_COL in df.columns:
        df.drop(columns=[HE_NMOL_G_COL], inplace=True)
    if HE_NMOL_G_UNC_COL in df.columns:
        df.drop(columns=[HE_NMOL_G_UNC_COL], inplace=True)
    if DATE_COL in df.columns:
        df.drop(columns=[DATE_COL], inplace=True)
    if DATE_UNC_COL in df.columns:
        df.drop(columns=[DATE_UNC_COL], inplace=True)

    he_insert_position = df.columns.get_loc(HE_NCC_UNC_COL) + 1
    df.insert(he_insert_position, HE_NMOL_G_COL, he_nmol_g)
    df.insert(he_insert_position + 1, HE_NMOL_G_UNC_COL, he_nmol_g_uncertainty)

    age_insert_position = df.columns.get_loc(pit_volume_unc_col) + 1
    df.insert(age_insert_position, DATE_COL, dates_ma)
    df.insert(age_insert_position + 1, DATE_UNC_COL, date_uncertainties_ma)


def process_files(
    icpms_path: Path,
    sft_path: Path,
    volume_path: Path,
    output_path: Path,
) -> Path:
    """
    Read three input workbooks, calculate dates, and write the output workbook.

    Parameters
    ----------
    icpms_path
        Path to the ICP-MS parent-nuclide workbook.
    sft_path
        Path to the SFT/He workbook.
    volume_path
        Path to the pit-volume workbook.
    output_path
        Path where the output .xlsx workbook should be written.

    Returns
    -------
    pathlib.Path
        The output path that was written.
    """
    icpms_df = pd.read_excel(icpms_path, sheet_name=ICPMS_SHEET_NAME)
    sft_df = pd.read_excel(sft_path, sheet_name=SFT_SHEET_NAME)
    volume_df = pd.read_excel(volume_path, sheet_name=VOLUME_SHEET_NAME)

    output_df = combine_dataframes(icpms_df, sft_df, volume_df, CONCENTRATION_MODE)
    output_df.to_excel(output_path, index=False)

    return Path(output_path)


# =============================================================================
# USER INTERFACE AND SCRIPT ENTRY POINT
# =============================================================================


def choose_input_file(title: str) -> Optional[Path]:
    """Open a file dialog and return the selected input Excel path."""
    import tkinter as tk
    from tkinter import filedialog

    root = tk.Tk()
    root.withdraw()
    try:
        selected = filedialog.askopenfilename(
            title=title,
            filetypes=[("Excel files", "*.xlsx"), ("All files", "*.*")],
        )
    finally:
        root.destroy()

    return Path(selected) if selected else None


def choose_output_file() -> Optional[Path]:
    """Open a file dialog and return the selected output Excel path."""
    import tkinter as tk
    from tkinter import filedialog

    root = tk.Tk()
    root.withdraw()
    try:
        selected = filedialog.asksaveasfilename(
            defaultextension=".xlsx",
            filetypes=[("Excel files", "*.xlsx"), ("All files", "*.*")],
            title="Save results as",
        )
    finally:
        root.destroy()

    return Path(selected) if selected else None


def print_usage() -> None:
    """Print command-line usage instructions."""
    script_name = Path(sys.argv[0]).name
    print(f"Usage: python {script_name} [icpms.xlsx sft.xlsx volume.xlsx output.xlsx]")
    print("If no paths are supplied, file dialogs will be used.")


def main(argv: Optional[Sequence[str]] = None) -> int:
    """
    Script entry point.

    Supports either interactive file dialogs or explicit command-line paths. The
    function returns a process exit code so the script can be used cleanly from
    terminals, IDEs, or automated workflows.
    """
    args = list(sys.argv[1:] if argv is None else argv)

    if len(args) not in (0, 4):
        print_usage()
        return 2

    if len(args) == 4:
        icpms_path = Path(args[0])
        sft_path = Path(args[1])
        volume_path = Path(args[2])
        output_path = Path(args[3])
    else:
        icpms_path = choose_input_file("Select the Excel file containing the ICP-MS data")
        if icpms_path is None:
            print("No ICP-MS input file selected. Exiting.")
            return 0

        sft_path = choose_input_file("Select the Excel file containing the SFT/He data")
        if sft_path is None:
            print("No SFT/He input file selected. Exiting.")
            return 0

        volume_path = choose_input_file("Select the Excel file containing the pit-volume data")
        if volume_path is None:
            print("No volume input file selected. Exiting.")
            return 0

        output_path = choose_output_file()
        if output_path is None:
            print("No output file selected. Exiting.")
            return 0

    try:
        written_path = process_files(icpms_path, sft_path, volume_path, output_path)
    except Exception as exc:
        print(f"ERROR: {exc}")
        return 1

    print(f"Results saved to {written_path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

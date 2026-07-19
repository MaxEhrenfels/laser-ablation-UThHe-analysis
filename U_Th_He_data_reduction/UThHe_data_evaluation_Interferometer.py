#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Laser-ablation pit volume calculator for PLY point-cloud files.

Purpose
-------
This script estimates the volume of laser-ablation pits from 3-D point-cloud
data exported as `.ply` files. If your interferometer (or any other 3D measurement that you have) export a different
file type, you need to convert it first.
The point clouds should also already be cropped, so they only contain the pit itself, and the surrounding surface.
Having parts of other pits or holes in the polish in the dataset will add to the volume!
It was written for laser-ablation (U-Th)/He workflows, where positive z is assumed to increase downward into the pit.
The script:

1. loads one or more `.ply` files,
2. estimates and removes the surrounding grain-surface plane,
3. identifies pit-bottom depth from kernel-density-estimate (KDE) peaks in z,
4. integrates pit volume from a Delaunay mesh of the corrected pit surface,
5. optionally applies a "popcorn" correction for droplet-like material at the
   bottom of the ablation pit. This is somewhat experimental.
6. writes a summary Excel workbook.

Basic use
---------
1. Install required packages:
   `pip install numpy scipy pandas matplotlib seaborn open3d openpyxl`
2. Set the USER SETTINGS below. The default configuration reproduces the
   regular volume calculation; set `CORRECT_POPCORN = 1` only when popcorn
   correction is desired.
3. Run this file with Python:
   `python Volume_Calculator_publication_ready.py`
4. Use the file dialog to select one or more cropped `.ply` files.
5. Choose an output `.xlsx` file when prompted.

Inputs and outputs
------------------
Input coordinates are assumed to be in micrometers. Reported depths are in
micrometers (µm), and volumes are in cubic micrometers (µm3). The output table
contains the regular pit volume and, if enabled, a popcorn-corrected volume.


Original author: Max Ehrenfels
Created: June 29, 2023
Last substantive update: April 20, 2026
"""

import os
import math
from tkinter import Tk, filedialog

import open3d as o3d
import numpy as np
from scipy.spatial import Delaunay, cKDTree
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.signal import find_peaks
import pandas as pd


# =============================================================================
# USER SETTINGS / TUNING PARAMETERS
# =============================================================================

# -------------------------
# Plot and debug switches (1 = on, 0 = off)
# -------------------------
# PLOT_DEBUG_POINTCLOUDS: 3-D view of the raw cloud and the separated surface/pit clouds.
PLOT_DEBUG_POINTCLOUDS = 0
# PLOT_DEBUG_CONTOUR_RAW: XY contour map of raw, uncorrected pit-cloud z values.
PLOT_DEBUG_CONTOUR_RAW = 0
# PLOT_DEBUG_CONTOUR_CORRECTED: XY contour map after subtracting the estimated surface height.
PLOT_DEBUG_CONTOUR_CORRECTED = 0
# PLOT_DEBUG_KDE_PIT_RAW: KDE of raw pit-cloud z values used to estimate maximum pit depth.
PLOT_DEBUG_KDE_PIT_RAW = 0
# PLOT_DEBUG_KDE_PLANE: KDE of surface-plane z values used to identify the surface datum.
PLOT_DEBUG_KDE_PLANE = 0
# PLOT_DEBUG_KDE_CORRECTED: KDE of surface-corrected pit z values used to identify pit bottom.
PLOT_DEBUG_KDE_CORRECTED = 0
# PLOT_DEBUG_CONTOUR_POPCORN: XY contour map after optional popcorn removal/refill.
PLOT_DEBUG_CONTOUR_POPCORN = 0
# PLOT_DEBUG_POPCORN_CLASSIFICATION: KDE plot showing the popcorn z-removal window.
PLOT_DEBUG_POPCORN_CLASSIFICATION = 0
# PLOT_DEBUG_MESH: 3-D Delaunay mesh used for the regular pit-volume calculation.
PLOT_DEBUG_MESH = 0
# PLOT_DEBUG_MESH_POPCORN: 3-D Delaunay mesh used for the popcorn-corrected volume.
PLOT_DEBUG_MESH_POPCORN = 0
# PRINT_DEBUG_POPCORN: text diagnostics for KDE peaks, removal limits, and point counts.
PRINT_DEBUG_POPCORN = 0

# -------------------------
# Pit depth definitions
# -------------------------
# The script computes and reports both depth definitions:
# 1) Pit Bottom         -> highest-density peak from corrected stockpile KDE
# 2) Maximum Pit Depth  -> deepest peak from uncorrected stockpile KDE
CORRECTED_Z_FLOOR_MIN_Z = 0.0

# -------------------------
# Optional popcorn correction
# -------------------------
# The regular volume path is preserved. Popcorn correction is computed as an
# additional volume using a KDE-window approach:
# 1) identify the shallow stockpile peak near the grain surface
# 2) identify the deepest stockpile peak near the Maximum Pit Depth
# 3) find the valley to the right of the shallow peak
# 4) find the valley to the left of the deep peak
# 5) remove ALL points between those two valley bounds
CORRECT_POPCORN = 0

# Popcorn correction uses the full surface-corrected stockpile point cloud.
# These settings control the KDE-window approach.
POPCORN_BOTTOM_MATCH_TOL_REL = 0.25      # accept a deep KDE peak if it lies within this fraction of Maximum Pit Depth
POPCORN_MIN_WINDOW_WIDTH_UM = 0.5        # minimum valid removal window width
POPCORN_INTERP_K = 12                    # number of XY neighbors for IDW refill
POPCORN_IDW_POWER = 2.0                  # IDW power for interpolating removed popcorn points

POPCORN_MAX_INTERP_DIST_FACTOR = 4.0     # max XY search distance = factor * spacing before fallback to NN

# Surface cleanup / repair after popcorn removal
CLEAN_SURFACE_ISLANDS = 1
SURFACE_ISLAND_MAX_SIZE = 200             # remove tiny surface fragments only if they lie inside the pit footprint
FILL_SURFACE_HOLES = 1
SURFACE_HOLE_FILL_ITERS = 2             # conservative iterations; does not dilate the surface outward
SURFACE_HOLE_MIN_NEIGHBORS = 1          # require this many occupied neighbors (out of 8) to fill a hole cell
SURFACE_HOLE_INTERP_K = 8
SURFACE_HOLE_IDW_POWER = 2.0

# -------------------------
# Adaptive XY radius filter
# -------------------------
APPLY_XY_RADIUS_FILTER = 0
XY_FILTER_RADIUS = 5.0
XY_FILTER_NEIGHBOR_FRACTION = 1 / 3  # threshold = max_neighbors * fraction

# -------------------------
# Deep-point removal filter
# -------------------------
# This is used only for the regular volume path.
APPLY_DEEP_Z_FILTER = 1
DEEP_Z_FILTER_FACTOR = 2

# -------------------------
# Plane segmentation / floor detection
# -------------------------
PLANE_SEED_PERCENTILE = 70
PLANE_MIN_DIST_THRESHOLD = 0.4
PLANE_DIST_THRESHOLD_MULTIPLIER = 3.0
PLANE_RANSAC_N = 10
PLANE_NUM_ITERATIONS = 10000
FLOOR_INLIER_DISTANCE = 3  # z-distance used to identify surface-plane inliers
MIN_ACCEPTABLE_NORMAL_Z = 0.8

# -------------------------
# KDE settings
# -------------------------
KDE_BW_PIT = 0.5
KDE_BW_CORRECTED = KDE_BW_PIT
KDE_BW_PLANE = 5

# -------------------------
# Z filtering after surface subtraction
# -------------------------
MIN_Z_AFTER_SURFACE_SUBTRACTION = 0.3

# -------------------------
# Downsampling / meshing
# -------------------------
VOXEL_SIZE_MULTIPLIER = 1.0

# -------------------------
# Bootstrap-based volume uncertainty
# -------------------------
APPLY_BOOTSTRAP_UNCERTAINTY = 1
N_BOOT = 30
BOOT_FRACTION = 0.5
MIN_POINTS_FOR_BOOTSTRAP = 5
MIN_VALID_BOOTSTRAPS = 5
BOOT_SIGMA_MULTIPLIER = 10.0
SYSTEMATIC_REL = 0.02
FALLBACK_REL_UNCERTAINTY = 0.03

# -------------------------
# Output
# -------------------------
REMOVE_SUFFIX_FROM_FILENAME = '_crop.ply'


# =============================================================================
# HELPER FUNCTIONS
# =============================================================================


def adaptive_xy_radius_filter(points, radius=5.0, neighbor_fraction=1/3):
    """
    Perform an adaptive XY-only radius filter on a numpy array of points.
    Returns the filtered points and the estimated grid spacing.
    """
    xy = points[:, :2]
    tree_xy = cKDTree(xy)

    dists, _ = tree_xy.query(xy, k=2)
    grid_spacing = np.median(dists[:, 1])

    max_neighbors = int(np.pi * (radius ** 2) / (grid_spacing ** 2))
    neighbor_thresh = max(1, int(max_neighbors * neighbor_fraction))

    mask = np.array([
        len(tree_xy.query_ball_point(pt, radius)) >= neighbor_thresh
        for pt in xy
    ])

    filtered = points[mask]
    return filtered, grid_spacing



def estimate_xy_spacing(points):
    """Estimate XY spacing from nearest-neighbor distances."""
    if points.shape[0] < 2:
        return np.nan

    tree_xy = cKDTree(points[:, :2])
    dists, _ = tree_xy.query(points[:, :2], k=2)
    return np.median(dists[:, 1])



def get_triangles_vertices(triangles, vertices):
    """Return xyz coordinates for each triangle from Delaunay vertex indices."""
    triangles_vertices = []
    for triangle in triangles:
        triangles_vertices.append([
            vertices[triangle[0]],
            vertices[triangle[1]],
            vertices[triangle[2]],
        ])
    return np.array(triangles_vertices)



def volume_under_triangle(triangle):
    """Compute the vertical prism volume under one triangular mesh face."""
    p1, p2, p3 = triangle
    x1, y1, z1 = p1
    x2, y2, z2 = p2
    x3, y3, z3 = p3

    return abs(
        (z1 + z2 + z3)
        * (x1 * y2 - x2 * y1 + x2 * y3 - x3 * y2 + x3 * y1 - x1 * y3)
        / 6.0
    )



def compute_volume_from_points(points_array, plot_mesh=0):
    """
    Compute volume by triangulating XY coordinates and integrating to z = 0.

    The corrected pit cloud is treated as a height field: Delaunay
    triangulation is performed in the XY plane, and the volume under each
    triangular face is summed as a vertical prism.
    """
    if points_array.shape[0] < 3:
        raise ValueError(
            "Insufficient data points for Delaunay triangulation. "
            "Check to see if the point cloud is empty!"
        )

    xy_catalog = points_array[:, :2]
    tri = Delaunay(xy_catalog)

    if plot_mesh:
        mesh = o3d.geometry.TriangleMesh()
        mesh.vertices = o3d.utility.Vector3dVector(points_array)
        mesh.triangles = o3d.utility.Vector3iVector(tri.simplices)
        mesh.compute_vertex_normals()
        o3d.visualization.draw_geometries([mesh])

    triangles = tri.simplices

    triangle_vertices = get_triangles_vertices(triangles, points_array)
    return sum(volume_under_triangle(triangle) for triangle in triangle_vertices)



def get_kde_xy(data, bw_adjust):
    """Return x/y arrays from a seaborn KDE without displaying a figure."""
    fig, ax = plt.subplots()
    sns.kdeplot(data, bw_adjust=bw_adjust, ax=ax)
    lines = ax.get_lines()

    if not lines:
        plt.close(fig)
        raise ValueError("KDE failed; no density line was returned.")

    kde_x, kde_y = lines[0].get_data()
    plt.close(fig)
    return kde_x, kde_y



def plot_kde(data, bw_adjust, xlabel='Z', ylabel='Density', title='KDE Plot'):
    """Display a one-dimensional KDE diagnostic plot."""
    sns.kdeplot(data, bw_adjust=bw_adjust)
    plt.xlabel(xlabel)
    plt.ylabel(ylabel)
    plt.title(title)
    plt.show()


def find_local_min_between(kde_x, kde_y, left_x, right_x):
    """Return x-position of the minimum KDE value between two x bounds."""
    if right_x <= left_x:
        return None

    mask = (kde_x >= left_x) & (kde_x <= right_x)
    if not np.any(mask):
        return None

    x_sub = kde_x[mask]
    y_sub = kde_y[mask]
    if x_sub.size == 0:
        return None

    return float(x_sub[np.argmin(y_sub)])


def compute_popcorn_kde_window(z_values, maximum_pit_depth, bw_adjust):
    """
    Define a popcorn-removal z window from the surface-corrected stockpile KDE.

    The lower bound is the valley to the right of the shallowest KDE peak
    (surface-associated stockpile peak).
    The upper bound is the valley to the left of the deepest KDE peak that is
    reasonably consistent with Maximum Pit Depth.
    All points between those two valleys are treated as popcorn.
    """
    z_values = np.asarray(z_values, dtype=float)
    kde_x, kde_y = get_kde_xy(z_values, bw_adjust=bw_adjust)
    peaks, _ = find_peaks(kde_y)

    diagnostics = {
        'kde_x': kde_x,
        'kde_y': kde_y,
        'peak_positions': [],
        'peak_heights': [],
        'surface_peak_z': np.nan,
        'bottom_peak_z': np.nan,
        'surface_valley_z': np.nan,
        'bottom_valley_z': np.nan,
        'window_lower_z': np.nan,
        'window_upper_z': np.nan,
        'window_width_z': np.nan,
        'matched_bottom_peak': False,
        'n_peaks': int(len(peaks)),
    }

    if len(peaks) < 2:
        return None, diagnostics

    peak_positions = np.asarray(kde_x[peaks], dtype=float)
    peak_heights = np.asarray(kde_y[peaks], dtype=float)

    diagnostics['peak_positions'] = peak_positions.tolist()
    diagnostics['peak_heights'] = peak_heights.tolist()

    order = np.argsort(peak_positions)
    peak_positions = peak_positions[order]
    peak_heights = peak_heights[order]

    surface_peak_z = float(peak_positions[0])

    tol_abs = max(POPCORN_MIN_WINDOW_WIDTH_UM, POPCORN_BOTTOM_MATCH_TOL_REL * maximum_pit_depth)
    close_to_bottom = np.where(np.abs(peak_positions - maximum_pit_depth) <= tol_abs)[0]
    if close_to_bottom.size > 0:
        bottom_idx = close_to_bottom[np.argmin(np.abs(peak_positions[close_to_bottom] - maximum_pit_depth))]
        diagnostics['matched_bottom_peak'] = True
    else:
        bottom_idx = len(peak_positions) - 1
        diagnostics['matched_bottom_peak'] = False

    bottom_peak_z = float(peak_positions[bottom_idx])

    diagnostics['surface_peak_z'] = surface_peak_z
    diagnostics['bottom_peak_z'] = bottom_peak_z

    if bottom_peak_z <= surface_peak_z:
        return None, diagnostics

    surface_valley_z = find_local_min_between(kde_x, kde_y, surface_peak_z, peak_positions[1])
    if surface_valley_z is None:
        return None, diagnostics

    if bottom_idx == 0:
        return None, diagnostics

    bottom_left_neighbor_z = peak_positions[bottom_idx - 1]
    bottom_valley_z = find_local_min_between(kde_x, kde_y, bottom_left_neighbor_z, bottom_peak_z)
    if bottom_valley_z is None:
        return None, diagnostics

    diagnostics['surface_valley_z'] = float(surface_valley_z)
    diagnostics['bottom_valley_z'] = float(bottom_valley_z)

    window_lower_z = float(surface_valley_z)
    window_upper_z = float(bottom_valley_z)
    window_width_z = window_upper_z - window_lower_z

    diagnostics['window_lower_z'] = window_lower_z
    diagnostics['window_upper_z'] = window_upper_z
    diagnostics['window_width_z'] = window_width_z

    if window_width_z < POPCORN_MIN_WINDOW_WIDTH_UM:
        return None, diagnostics

    if window_upper_z <= window_lower_z:
        return None, diagnostics

    return (window_lower_z, window_upper_z), diagnostics


def print_popcorn_kde_debug(diagnostics, points_before=None, removed_points=None,
                            refilled_points=None, regular_volume=None,
                            corrected_volume=None):
    """Print optional text diagnostics for the KDE-based popcorn correction."""
    if not PRINT_DEBUG_POPCORN:
        return

    print("[Popcorn debug] ----------------------------------------")
    print(f"[Popcorn debug] Number of KDE peaks found: {diagnostics.get('n_peaks', 0)}")
    print(f"[Popcorn debug] maximum_pit_depth = {diagnostics.get('maximum_pit_depth', np.nan):.4f} µm")

    peak_positions = diagnostics.get('peak_positions', [])
    peak_heights = diagnostics.get('peak_heights', [])
    for i, (pz, ph) in enumerate(zip(peak_positions, peak_heights)):
        print(f"[Popcorn debug] Peak {i:02d}: z={pz:.4f} µm, height={ph:.6f}")

    print(f"[Popcorn debug] surface peak z  = {diagnostics.get('surface_peak_z', np.nan):.4f} µm")
    print(f"[Popcorn debug] bottom peak z   = {diagnostics.get('bottom_peak_z', np.nan):.4f} µm")
    print(f"[Popcorn debug] matched bottom? = {diagnostics.get('matched_bottom_peak', False)}")
    print(f"[Popcorn debug] surface valley  = {diagnostics.get('surface_valley_z', np.nan):.4f} µm")
    print(f"[Popcorn debug] bottom valley   = {diagnostics.get('bottom_valley_z', np.nan):.4f} µm")
    print(f"[Popcorn debug] removal window  = {diagnostics.get('window_lower_z', np.nan):.4f} to {diagnostics.get('window_upper_z', np.nan):.4f} µm")
    print(f"[Popcorn debug] window width    = {diagnostics.get('window_width_z', np.nan):.4f} µm")

    if points_before is not None and removed_points is not None:
        print(f"[Popcorn debug] Point counts:")
        print(f"[Popcorn debug]   before removal : {points_before.shape[0]}")
        print(f"[Popcorn debug]   removed       : {removed_points.shape[0]}")
        print(f"[Popcorn debug]   kept          : {points_before.shape[0] - removed_points.shape[0]}")
        if removed_points.shape[0] > 0:
            print(f"[Popcorn debug] Removed z-range: {removed_points[:, 2].min():.4f} to {removed_points[:, 2].max():.4f} µm")

    if refilled_points is not None and refilled_points.shape[0] > 0:
        print(f"[Popcorn debug] Refilled z-range: {refilled_points[:, 2].min():.4f} to {refilled_points[:, 2].max():.4f} µm")

    if regular_volume is not None and corrected_volume is not None and np.isfinite(corrected_volume):
        dv = corrected_volume - regular_volume
        rel = 100.0 * dv / regular_volume if regular_volume != 0 else np.nan
        print(f"[Popcorn debug] Volume change   : {dv:.4f} µm3 ({rel:.6f}%)")


def plot_kde_with_popcorn_window(z_values, bw_adjust, diagnostics):
    """Plot the corrected z KDE and shade the popcorn removal interval."""
    sns.kdeplot(z_values, bw_adjust=bw_adjust)
    plt.xlabel('Z')
    plt.ylabel('Density')
    plt.title('KDE Plot with Popcorn Window')

    if np.isfinite(diagnostics.get('window_lower_z', np.nan)) and np.isfinite(diagnostics.get('window_upper_z', np.nan)):
        plt.axvspan(
            diagnostics['window_lower_z'],
            diagnostics['window_upper_z'],
            color='steelblue',
            alpha=0.25
        )

    if np.isfinite(diagnostics.get('surface_peak_z', np.nan)):
        plt.axvline(diagnostics['surface_peak_z'], linestyle='--', linewidth=1.0)
    if np.isfinite(diagnostics.get('bottom_peak_z', np.nan)):
        plt.axvline(diagnostics['bottom_peak_z'], linewidth=1.2)
    if np.isfinite(diagnostics.get('surface_valley_z', np.nan)):
        plt.axvline(diagnostics['surface_valley_z'], linestyle='--', linewidth=1.0)
    if np.isfinite(diagnostics.get('bottom_valley_z', np.nan)):
        plt.axvline(diagnostics['bottom_valley_z'], linestyle='--', linewidth=1.0)

    plt.show()



def remove_points_in_mask(points, remove_mask):
    """Split points into kept and removed groups based on a boolean mask."""
    kept_points = points[~remove_mask]
    removed_points = points[remove_mask]
    return kept_points, removed_points



def interpolate_removed_points_from_source(source_points, query_points,
                                           xy_spacing, k=12, power=2.0):
    """
    Interpolate z at query XY positions from source points using inverse-distance weighting.

    This is used to refill cells removed by the popcorn correction. The XY
    coordinates of the removed points are preserved; only their z values are
    replaced by an estimate from nearby source points.
    """
    if query_points.shape[0] == 0:
        return np.empty((0, 3), dtype=float)

    if source_points.shape[0] < 3:
        raise ValueError(
            "Too few source points remain for interpolation."
        )

    tree_xy = cKDTree(source_points[:, :2])
    k_use = min(k, source_points.shape[0])
    dists, inds = tree_xy.query(query_points[:, :2], k=k_use)

    if k_use == 1:
        dists = dists[:, np.newaxis]
        inds = inds[:, np.newaxis]

    eps = 1e-12
    max_interp_dist = np.inf
    if np.isfinite(xy_spacing) and xy_spacing > 0:
        max_interp_dist = POPCORN_MAX_INTERP_DIST_FACTOR * xy_spacing

    interp_z = np.zeros(query_points.shape[0], dtype=float)

    for i in range(query_points.shape[0]):
        this_dists = np.asarray(dists[i], dtype=float)
        this_inds = np.asarray(inds[i], dtype=int)
        this_neighbor_pts = source_points[this_inds]

        valid = np.isfinite(this_dists)
        if np.any(this_dists <= eps):
            interp_z[i] = this_neighbor_pts[np.argmin(this_dists), 2]
            continue

        if np.isfinite(max_interp_dist):
            close = valid & (this_dists <= max_interp_dist)
        else:
            close = valid

        if not np.any(close):
            close = valid

        used_dists = this_dists[close]
        used_pts = this_neighbor_pts[close]
        weights = 1.0 / np.maximum(used_dists, eps) ** power
        interp_z[i] = np.sum(weights * used_pts[:, 2]) / np.sum(weights)

    interp_points = query_points.copy().astype(float)
    interp_points[:, 2] = interp_z
    return interp_points.astype(float)



def xy_grid_keys(points, xy_spacing):
    """Return integer XY grid keys for points on an approximately regular XY grid."""
    if points.shape[0] == 0:
        return np.empty((0, 2), dtype=int)

    if not np.isfinite(xy_spacing) or xy_spacing <= 0:
        xy_spacing = estimate_xy_spacing(points)

    if not np.isfinite(xy_spacing) or xy_spacing <= 0:
        raise ValueError("Could not determine a valid XY spacing for grid merge.")

    keys = np.rint(points[:, :2] / xy_spacing).astype(int)
    return keys





def points_to_grid_dict(points, xy_spacing):
    """
    Collapse points onto the XY grid and store one representative point per grid cell.
    The representative Z is the median of all points falling in that cell.
    """
    if points.shape[0] == 0:
        return {}

    keys = xy_grid_keys(points, xy_spacing)
    cell_dict = {}

    for i, key in enumerate(keys):
        key_t = tuple(int(v) for v in key)
        if key_t not in cell_dict:
            cell_dict[key_t] = {
                'x': [],
                'y': [],
                'z': [],
            }
        cell_dict[key_t]['x'].append(float(points[i, 0]))
        cell_dict[key_t]['y'].append(float(points[i, 1]))
        cell_dict[key_t]['z'].append(float(points[i, 2]))

    out = {}
    for key_t, vals in cell_dict.items():
        out[key_t] = np.array([
            np.median(vals['x']),
            np.median(vals['y']),
            np.median(vals['z']),
        ], dtype=float)

    return out


def grid_dict_to_points(grid_dict):
    """Convert a grid dictionary back to an (N, 3) float array."""
    if not grid_dict:
        return np.empty((0, 3), dtype=float)
    return np.vstack(list(grid_dict.values())).astype(float)


def neighbor_keys_8(key_t):
    """Return the 8-neighborhood around an integer XY grid key."""
    i, j = key_t
    return [
        (i - 1, j - 1), (i, j - 1), (i + 1, j - 1),
        (i - 1, j),                 (i + 1, j),
        (i - 1, j + 1), (i, j + 1), (i + 1, j + 1),
    ]


def connected_components_from_key_set(key_set, connectivity=8):
    """
    Connected components on a discrete XY key set.
    connectivity = 4 or 8
    """
    if not key_set:
        return []

    key_set = set(key_set)
    visited = set()
    components = []

    for start in key_set:
        if start in visited:
            continue

        stack = [start]
        visited.add(start)
        comp = []

        while stack:
            key = stack.pop()
            comp.append(key)

            if connectivity == 4:
                nbs = [(key[0]-1, key[1]), (key[0]+1, key[1]), (key[0], key[1]-1), (key[0], key[1]+1)]
            else:
                nbs = neighbor_keys_8(key)

            for nb in nbs:
                if nb in key_set and nb not in visited:
                    visited.add(nb)
                    stack.append(nb)

        components.append(comp)

    return components


def cleanup_and_fill_surface_points(surface_points, completed_pit_points, xy_spacing):
    """
    Clean the shallow surface cloud conservatively after popcorn removal.

    1) Keep the original shallow surface points.
    2) Remove only tiny surface islands that lie inside the pit footprint.
    3) Fill only tiny enclosed holes in the surface grid using neighboring
       surface points. The pit footprint is excluded from hole filling so the
       pit opening is not dilated inward.
    """
    diagnostics = {
        'n_surface_raw': int(surface_points.shape[0]),
        'n_surface_after_unique': 0,
        'n_surface_components_inside_pit': 0,
        'n_surface_points_removed_islands': 0,
        'n_surface_hole_cells_filled': 0,
        'n_surface_final': 0,
    }

    if surface_points.shape[0] == 0:
        return np.empty((0, 3), dtype=float), diagnostics

    surface_dict = points_to_grid_dict(surface_points, xy_spacing)
    diagnostics['n_surface_after_unique'] = len(surface_dict)
    pit_key_set = set(points_to_grid_dict(completed_pit_points, xy_spacing).keys())

    # ------------------------------------------------------------------
    # Remove tiny surface islands that lie inside the pit footprint
    # ------------------------------------------------------------------
    if CLEAN_SURFACE_ISLANDS and SURFACE_ISLAND_MAX_SIZE >= 1 and pit_key_set:
        surface_keys_inside_pit = {k for k in surface_dict.keys() if k in pit_key_set}
        components_inside_pit = connected_components_from_key_set(surface_keys_inside_pit, connectivity=8)
        diagnostics['n_surface_components_inside_pit'] = len(components_inside_pit)

        remove_keys = set()
        for comp in components_inside_pit:
            if len(comp) <= SURFACE_ISLAND_MAX_SIZE:
                remove_keys.update(comp)

        diagnostics['n_surface_points_removed_islands'] = len(remove_keys)
        for key_t in remove_keys:
            surface_dict.pop(key_t, None)

    # ------------------------------------------------------------------
    # Conservatively fill tiny holes in the surface grid only.
    # This does not use dilation. A cell is filled only if it is surrounded
    # by surface neighbors and is NOT part of the pit footprint.
    # ------------------------------------------------------------------
    if FILL_SURFACE_HOLES and surface_dict:
        for _ in range(max(1, int(SURFACE_HOLE_FILL_ITERS))):
            occupied = set(surface_dict.keys())
            candidate_keys = set()

            for key_t in occupied:
                for nb in neighbor_keys_8(key_t):
                    if nb in occupied:
                        continue
                    if nb in pit_key_set:
                        continue
                    candidate_keys.add(nb)

            fill_keys = []
            for cand in candidate_keys:
                neighbor_count = sum((nb in occupied) for nb in neighbor_keys_8(cand))
                if neighbor_count >= SURFACE_HOLE_MIN_NEIGHBORS:
                    fill_keys.append(cand)

            if not fill_keys:
                break

            source_surface = grid_dict_to_points(surface_dict)
            query_points = np.zeros((len(fill_keys), 3), dtype=float)
            for i, key_t in enumerate(fill_keys):
                query_points[i, 0] = key_t[0] * xy_spacing
                query_points[i, 1] = key_t[1] * xy_spacing
                query_points[i, 2] = 0.0

            filled_points = interpolate_removed_points_from_source(
                source_surface,
                query_points,
                xy_spacing=xy_spacing,
                k=SURFACE_HOLE_INTERP_K,
                power=SURFACE_HOLE_IDW_POWER,
            )

            for key_t, pt in zip(fill_keys, filled_points):
                surface_dict[key_t] = np.asarray(pt, dtype=float)

            diagnostics['n_surface_hole_cells_filled'] += len(fill_keys)

    surface_clean = grid_dict_to_points(surface_dict)
    diagnostics['n_surface_final'] = int(surface_clean.shape[0])
    return surface_clean, diagnostics



def merge_surface_and_pit_points(surface_points, pit_points, xy_spacing):
    """
    Merge surface and pit points on the XY grid.

    Surface points are kept preferentially. Pit points are only inserted at XY
    grid positions that are not already occupied by a surface point.
    """
    surface_dict = points_to_grid_dict(surface_points, xy_spacing)
    pit_dict = points_to_grid_dict(pit_points, xy_spacing)

    if not surface_dict and not pit_dict:
        return np.empty((0, 3), dtype=float), {
            'n_surface_points': 0,
            'n_pit_points_input': 0,
            'n_pit_points_added': 0,
            'n_pit_points_skipped_overlap': 0,
        }

    occupied = set(surface_dict.keys())
    pit_to_add = {}

    for key_t, pt in pit_dict.items():
        if key_t in occupied:
            continue
        occupied.add(key_t)
        pit_to_add[key_t] = pt

    merged_dict = {}
    merged_dict.update(surface_dict)
    merged_dict.update(pit_to_add)

    diagnostics = {
        'n_surface_points': int(len(surface_dict)),
        'n_pit_points_input': int(len(pit_dict)),
        'n_pit_points_added': int(len(pit_to_add)),
        'n_pit_points_skipped_overlap': int(len(pit_dict) - len(pit_to_add)),
    }
    return grid_dict_to_points(merged_dict), diagnostics



def refill_removed_points_pit_only(kept_points, removed_points, xy_spacing,
                                   z_low, z_high, k=12, power=2.0):
    """
    Refill the removed popcorn band using only the preserved pit points.

    The shallow surface is not interpolated. Instead:
    1) preserve all shallow/surface-side kept points (z < z_low)
    2) preserve all deep pit kept points (z > z_high)
    3) interpolate the removed band only from deep pit points
    4) clean tiny surface islands inside the pit and fill tiny surface holes
       using only surface points
    5) merge the completed pit back with the surface using the XY grid, with the
       surface taking precedence wherever both exist
    """
    surface_points = kept_points[kept_points[:, 2] < z_low].astype(float)
    pit_seed_points = kept_points[kept_points[:, 2] > z_high].astype(float)

    diagnostics = {
        'n_surface_points_raw': int(surface_points.shape[0]),
        'n_pit_seed_points': int(pit_seed_points.shape[0]),
        'n_removed_points': int(removed_points.shape[0]),
        'used_full_kept_fallback': False,
        'surface_clean_diag': None,
        'merge_diag': None,
        'completed_pit_points': None,
    }

    if removed_points.shape[0] == 0:
        surface_clean, surface_clean_diag = cleanup_and_fill_surface_points(
            surface_points=surface_points,
            completed_pit_points=pit_seed_points,
            xy_spacing=xy_spacing,
        )
        merged_points, merge_diag = merge_surface_and_pit_points(
            surface_points=surface_clean,
            pit_points=pit_seed_points,
            xy_spacing=xy_spacing,
        )
        diagnostics['surface_clean_diag'] = surface_clean_diag
        diagnostics['merge_diag'] = merge_diag
        diagnostics['completed_pit_points'] = pit_seed_points.astype(float)
        return np.empty((0, 3), dtype=float), merged_points, diagnostics

    if pit_seed_points.shape[0] >= 3:
        refilled_points = interpolate_removed_points_from_source(
            pit_seed_points,
            removed_points,
            xy_spacing=xy_spacing,
            k=k,
            power=power,
        )
    else:
        diagnostics['used_full_kept_fallback'] = True
        refilled_points = interpolate_removed_points_from_source(
            kept_points,
            removed_points,
            xy_spacing=xy_spacing,
            k=k,
            power=power,
        )

    completed_pit = np.vstack((pit_seed_points, refilled_points)).astype(float)

    surface_clean, surface_clean_diag = cleanup_and_fill_surface_points(
        surface_points=surface_points,
        completed_pit_points=completed_pit,
        xy_spacing=xy_spacing,
    )
    merged_points, merge_diag = merge_surface_and_pit_points(
        surface_points=surface_clean,
        pit_points=completed_pit,
        xy_spacing=xy_spacing,
    )

    diagnostics['surface_clean_diag'] = surface_clean_diag
    diagnostics['merge_diag'] = merge_diag
    diagnostics['completed_pit_points'] = completed_pit.astype(float)

    return refilled_points.astype(float), merged_points.astype(float), diagnostics


def compute_volume_and_uncertainty_from_point_cloud(points, voxel_size, plot_mesh=0):
    """
    Downsample a point cloud, compute volume, and estimate uncertainty.

    The point cloud is voxel-downsampled before meshing. When enabled, the
    uncertainty combines a bootstrap resampling term with a small systematic
    relative term. If too few valid bootstrap replicates are available, the
    fallback relative uncertainty is used.
    """
    if points.shape[0] < 3:
        raise ValueError("Not enough points remain for meshing.")

    pcd = o3d.geometry.PointCloud()
    pcd.points = o3d.utility.Vector3dVector(points[:, :3])
    downpcd = pcd.voxel_down_sample(voxel_size=voxel_size)
    xyz = np.asarray(downpcd.points)

    if xyz.shape[0] < 3:
        raise ValueError("Not enough points remain after downsampling for meshing.")

    pit_volume = compute_volume_from_points(xyz, plot_mesh=plot_mesh)

    boot_volumes = []
    n_points = xyz.shape[0]

    if APPLY_BOOTSTRAP_UNCERTAINTY and n_points >= MIN_POINTS_FOR_BOOTSTRAP:
        n_boot_points = max(3, int(BOOT_FRACTION * n_points))

        for _ in range(N_BOOT):
            idx = np.random.choice(n_points, size=n_boot_points, replace=True)
            xyz_boot = xyz[idx, :]

            try:
                v_boot = compute_volume_from_points(xyz_boot, plot_mesh=0)
                boot_volumes.append(v_boot)
            except Exception:
                continue

    if APPLY_BOOTSTRAP_UNCERTAINTY and len(boot_volumes) >= MIN_VALID_BOOTSTRAPS:
        boot_sigma = np.std(boot_volumes, ddof=0) * BOOT_SIGMA_MULTIPLIER
        boot_rel = boot_sigma / pit_volume if pit_volume > 0 else 0.0
        total_rel = boot_rel + SYSTEMATIC_REL
        pit_volume_err = total_rel * pit_volume
    else:
        pit_volume_err = FALLBACK_REL_UNCERTAINTY * pit_volume

    return pit_volume, pit_volume_err, xyz




# Note: An earlier experimental lower-envelope popcorn classifier was removed
# during publication cleanup because it was unused by the active workflow. The
# active popcorn correction is the KDE-window approach implemented above.


# =============================================================================
# MAIN ANALYSIS FUNCTION
# =============================================================================


def analyze_ply_file(ply_file):
    """
    Analyze one PLY file and return pit geometry, volume, and uncertainty.

    Major steps are: read the point cloud, segment the surrounding surface
    plane, rotate/subtract the surface so z = 0 is the surface datum, identify
    pit-depth metrics from KDE peaks, compute the regular volume, optionally
    compute a popcorn-corrected volume, and return one row of output values.
    """
    # -------------------------------------------------------------------------
    # Read point cloud
    # -------------------------------------------------------------------------
    pcd = o3d.io.read_point_cloud(ply_file)
    pcd = pcd.remove_non_finite_points()

    if PLOT_DEBUG_POINTCLOUDS:
        axes = o3d.geometry.TriangleMesh.create_coordinate_frame()
        o3d.visualization.draw_geometries([pcd, axes])

    all_pts = np.asarray(pcd.points)

    # -------------------------------------------------------------------------
    # Plane segmentation
    # Since larger z = deeper, keep points below the 70th percentile in z
    # to preferentially select the shallowest part of the surface
    # -------------------------------------------------------------------------
    z_seed_thresh = np.percentile(all_pts[:, 2], PLANE_SEED_PERCENTILE)
    seed_inds = np.where(all_pts[:, 2] < z_seed_thresh)[0]
    seed_pcd = pcd.select_by_index(seed_inds)
    seed_pts = np.asarray(seed_pcd.points)

    if seed_pts.shape[0] < 2:
        raise ValueError("Not enough seed points for plane segmentation.")

    avg_spacing = np.median(np.linalg.norm(np.diff(seed_pts, axis=0), axis=1))
    dist_threshold = max(
        PLANE_MIN_DIST_THRESHOLD,
        PLANE_DIST_THRESHOLD_MULTIPLIER * avg_spacing
    )

    plane_model, seed_inliers = seed_pcd.segment_plane(
        distance_threshold=dist_threshold,
        ransac_n=PLANE_RANSAC_N,
        num_iterations=PLANE_NUM_ITERATIONS
    )

    a, b, c, d = plane_model

    if abs(c) < MIN_ACCEPTABLE_NORMAL_Z:
        print(
            f"Warning: segmented plane normal has low Z component "
            f"(c={c:.2f}); results may be incorrect"
        )

    norm = math.sqrt(a * a + b * b + c * c)
    distances = (all_pts[:, 0] * a + all_pts[:, 1] * b + all_pts[:, 2] * c + d) / norm
    floor_inds = np.where(np.abs(distances) < FLOOR_INLIER_DISTANCE)[0]

    plane_pcd = pcd.select_by_index(floor_inds)
    stockpile_pcd = pcd.select_by_index(floor_inds, invert=True)

    plane_pcd.paint_uniform_color([1.0, 0, 0])
    stockpile_pcd.paint_uniform_color([0, 0, 1.0])

    # -------------------------------------------------------------------------
    # Rotate plane to horizontal
    # -------------------------------------------------------------------------
    ab_norm = math.sqrt(a * a + b * b)

    if ab_norm == 0:
        R = np.eye(3)
    else:
        cos_t = c / math.sqrt(a * a + b * b + c * c)
        sin_t = math.sqrt((a * a + b * b) / (a * a + b * b + c * c))
        u1 = b / ab_norm
        u2 = -a / ab_norm

        R = np.array([
            [cos_t + u1 * u1 * (1 - cos_t), u1 * u2 * (1 - cos_t),  u2 * sin_t],
            [u1 * u2 * (1 - cos_t),         cos_t + u2 * u2 * (1 - cos_t), -u1 * sin_t],
            [-u2 * sin_t,                   u1 * sin_t,                    cos_t]
        ])

    z_shift = -d / c

    plane_pcd.translate((0, 0, z_shift))
    stockpile_pcd.translate((0, 0, z_shift))

    plane_pcd.rotate(R, center=(0, 0, 0))
    stockpile_pcd.rotate(R, center=(0, 0, 0))

    if PLOT_DEBUG_POINTCLOUDS:
        axes = o3d.geometry.TriangleMesh.create_coordinate_frame()
        o3d.visualization.draw_geometries([plane_pcd, stockpile_pcd, axes])

    # -------------------------------------------------------------------------
    # Convert to arrays
    # -------------------------------------------------------------------------
    points_plane = np.asarray(plane_pcd.points)
    points = np.asarray(stockpile_pcd.points)

    if points.shape[0] == 0:
        raise ValueError("No stockpile points remain after plane segmentation.")

    if points_plane.shape[0] == 0:
        raise ValueError("No plane points remain after plane segmentation.")

    z = points[:, 2]
    z_plane = points_plane[:, 2]

    # -------------------------------------------------------------------------
    # Optional raw contour
    # -------------------------------------------------------------------------
    if PLOT_DEBUG_CONTOUR_RAW and len(points) >= 3:
        x = points[:, 0]
        y = points[:, 1]
        plt.tricontourf(x, y, z, levels=100, cmap='viridis')
        plt.gca().set_aspect('equal')
        plt.xlabel('X')
        plt.ylabel('Y')
        plt.colorbar()
        plt.title('Raw point cloud contour')
        plt.show()

    # -------------------------------------------------------------------------
    # Optional raw KDE plots
    # -------------------------------------------------------------------------
    if PLOT_DEBUG_KDE_PIT_RAW:
        plot_kde(
            z,
            bw_adjust=KDE_BW_PIT,
            xlabel='Z',
            ylabel='Density',
            title='KDE Plot of Raw Stockpile Z Values'
        )

    if PLOT_DEBUG_KDE_PLANE:
        plot_kde(
            z_plane,
            bw_adjust=KDE_BW_PLANE,
            xlabel='Z_plane',
            ylabel='Density',
            title='KDE Plot of Plane Z Values'
        )

    # -------------------------------------------------------------------------
    # Define z_surface from plane KDE
    # z_surface = tallest peak in plane KDE
    # -------------------------------------------------------------------------
    kde_x_plane, kde_y_plane = get_kde_xy(z_plane, bw_adjust=KDE_BW_PLANE)
    peaks_plane, _ = find_peaks(kde_y_plane)

    if len(peaks_plane) == 0:
        raise ValueError("No peaks found in plane KDE; cannot determine z_surface.")

    peaks_plane_positions = kde_x_plane[peaks_plane]
    peaks_plane_height = kde_y_plane[peaks_plane]

    sorted_peaks_plane = sorted(
        zip(peaks_plane_positions, peaks_plane_height),
        key=lambda ph: ph[1]
    )
    z_surface = sorted_peaks_plane[-1][0]

    # -------------------------------------------------------------------------
    # Legacy z_floor from uncorrected stockpile KDE
    # z_floor = deepest KDE peak
    # -------------------------------------------------------------------------
    kde_x_raw, kde_y_raw = get_kde_xy(z, bw_adjust=KDE_BW_PIT)
    peaks_pit_raw, _ = find_peaks(kde_y_raw)

    if len(peaks_pit_raw) == 0:
        raise ValueError("No peaks found in stockpile KDE; cannot determine z_floor.")

    peaks_pit_raw_positions = kde_x_raw[peaks_pit_raw]
    peaks_pit_raw_height = kde_y_raw[peaks_pit_raw]

    sorted_peaks_pit_raw = sorted(
        zip(peaks_pit_raw_positions, peaks_pit_raw_height),
        key=lambda ph: ph[0]
    )
    z_floor_legacy = sorted_peaks_pit_raw[-1][0]
    pit_depth_legacy = z_floor_legacy - z_surface

    # -------------------------------------------------------------------------
    # Correct stockpile z by subtracting z_surface
    # -------------------------------------------------------------------------
    points[:, 2] -= z_surface
    points_full_corrected = points.copy().astype(float)
    z_new = points_full_corrected[:, 2]

    # -------------------------------------------------------------------------
    # Corrected z_floor from corrected stockpile KDE
    # z_floor = highest-density peak among peaks with z > threshold
    # -------------------------------------------------------------------------
    kde_x_corr, kde_y_corr = get_kde_xy(z_new, bw_adjust=KDE_BW_CORRECTED)
    peaks_pit_corr, _ = find_peaks(kde_y_corr)

    if len(peaks_pit_corr) == 0:
        raise ValueError("No peaks found in corrected stockpile KDE; cannot determine z_floor.")

    peaks_pit_corr_positions = kde_x_corr[peaks_pit_corr]
    peaks_pit_corr_height = kde_y_corr[peaks_pit_corr]

    min_pit_bottom_depth = 0.1 * pit_depth_legacy

    valid_corr_peaks = [
        (pos, height)
        for pos, height in zip(peaks_pit_corr_positions, peaks_pit_corr_height)
        if pos > CORRECTED_Z_FLOOR_MIN_Z and pos >= min_pit_bottom_depth
    ]

    if len(valid_corr_peaks) == 0:
        raise ValueError(
            "No corrected stockpile KDE peaks found that satisfy both "
            f"z > {CORRECTED_Z_FLOOR_MIN_Z} and z >= 0.1 * Maximum Pit Depth "
            f"({min_pit_bottom_depth:.2f} µm); cannot determine z_floor."
        )

    z_floor_corrected = max(valid_corr_peaks, key=lambda ph: ph[1])[0]
    pit_depth_corrected = z_floor_corrected

    # -------------------------------------------------------------------------
    # Keep both pit depth definitions
    # -------------------------------------------------------------------------
    pit_bottom = pit_depth_corrected
    maximum_pit_depth = pit_depth_legacy

    print()
    print(os.path.basename(ply_file))
    print(f"z_surface: {z_surface:.2f}")
    print(f"Pit Bottom: {pit_bottom:.2f}")
    print(f"Maximum Pit Depth: {maximum_pit_depth:.2f}")

    # -------------------------------------------------------------------------
    # Optional corrected KDE plot
    # -------------------------------------------------------------------------
    if PLOT_DEBUG_KDE_CORRECTED:
        plot_kde(
            z_new,
            bw_adjust=KDE_BW_CORRECTED,
            xlabel='Z',
            ylabel='Density',
            title='KDE Plot of Surface-Corrected Z Values'
        )

    # -------------------------------------------------------------------------
    # Optional corrected contour
    # -------------------------------------------------------------------------
    if PLOT_DEBUG_CONTOUR_CORRECTED and len(points_full_corrected) >= 3:
        x = points_full_corrected[:, 0]
        y = points_full_corrected[:, 1]
        plt.tricontourf(x, y, z_new, levels=100, cmap='viridis')
        plt.gca().set_aspect('equal')
        plt.xlabel('X')
        plt.ylabel('Y')
        plt.colorbar()
        plt.title('Corrected point cloud contour')
        plt.show()

    # -------------------------------------------------------------------------
    # Build regular-volume dataset
    # -------------------------------------------------------------------------
    points_regular = points_full_corrected.copy()

    if APPLY_DEEP_Z_FILTER:
        max_allowed_z = z_floor_corrected * DEEP_Z_FILTER_FACTOR
        points_regular = points_regular[points_regular[:, 2] <= max_allowed_z]

    points_regular = points_regular[
        points_regular[:, 2] >= MIN_Z_AFTER_SURFACE_SUBTRACTION
    ]

    if points_regular.shape[0] == 0:
        raise ValueError("No points remain after z filtering in regular volume path.")

    if APPLY_XY_RADIUS_FILTER:
        filtered_pts, grid_spacing_regular = adaptive_xy_radius_filter(
            points_regular,
            radius=XY_FILTER_RADIUS,
            neighbor_fraction=XY_FILTER_NEIGHBOR_FRACTION
        )

        if filtered_pts.shape[0] == 0:
            raise ValueError("No points remain after XY radius filtering.")

        points_regular = filtered_pts
    else:
        grid_spacing_regular = None

    if grid_spacing_regular is None or not np.isfinite(grid_spacing_regular):
        grid_spacing_regular = estimate_xy_spacing(points_regular)

    voxel_size = avg_spacing * VOXEL_SIZE_MULTIPLIER

    # -------------------------------------------------------------------------
    # Regular volume from filtered dataset
    # -------------------------------------------------------------------------
    pit_volume, pit_volume_err, xyz_regular = compute_volume_and_uncertainty_from_point_cloud(
        points_regular,
        voxel_size=voxel_size,
        plot_mesh=PLOT_DEBUG_MESH
    )
    pit_diameter = 2 * math.sqrt(pit_volume / (math.pi * pit_bottom))

    print(f"Equivalent pit diameter: {pit_diameter:.2f}")
    print(f"The volume of the pit is: {pit_volume:.2f} um3")

    # -------------------------------------------------------------------------
    # Optional popcorn correction on the full, untruncated corrected pit
    # -------------------------------------------------------------------------
    popcorn_corrected_volume = np.nan
    popcorn_corrected_volume_err = np.nan
    popcorn_corrected_diameter = np.nan
    popcorn_removed_points = 0
    popcorn_components_removed = 0
    popcorn_z_range_text = ''

    if CORRECT_POPCORN:
        points_popcorn_base = points_full_corrected.copy()
        points_popcorn_base = points_popcorn_base[
            points_popcorn_base[:, 2] >= MIN_Z_AFTER_SURFACE_SUBTRACTION
        ]

        if APPLY_XY_RADIUS_FILTER:
            filtered_pts_pop, grid_spacing_popcorn = adaptive_xy_radius_filter(
                points_popcorn_base,
                radius=XY_FILTER_RADIUS,
                neighbor_fraction=XY_FILTER_NEIGHBOR_FRACTION
            )
            if filtered_pts_pop.shape[0] == 0:
                raise ValueError("No points remain after XY radius filtering in popcorn path.")
            points_popcorn_base = filtered_pts_pop
        else:
            grid_spacing_popcorn = None

        if grid_spacing_popcorn is None or not np.isfinite(grid_spacing_popcorn):
            grid_spacing_popcorn = estimate_xy_spacing(points_popcorn_base)

        popcorn_window, popcorn_diag = compute_popcorn_kde_window(
            z_values=points_popcorn_base[:, 2],
            maximum_pit_depth=maximum_pit_depth,
            bw_adjust=KDE_BW_CORRECTED
        )
        popcorn_diag['maximum_pit_depth'] = float(maximum_pit_depth)

        if PLOT_DEBUG_POPCORN_CLASSIFICATION:
            plot_kde_with_popcorn_window(
                z_values=points_popcorn_base[:, 2],
                bw_adjust=KDE_BW_CORRECTED,
                diagnostics=popcorn_diag
            )

        if popcorn_window is not None:
            z_low, z_high = popcorn_window
            popcorn_mask = (
                (points_popcorn_base[:, 2] >= z_low) &
                (points_popcorn_base[:, 2] <= z_high)
            )
            kept_points, removed_points = remove_points_in_mask(points_popcorn_base, popcorn_mask)
            popcorn_removed_points = removed_points.shape[0]

            if removed_points.shape[0] > 0:
                popcorn_z_range_text = f"{z_low:.2f}-{z_high:.2f}"
                print(f"[Popcorn debug] grid_spacing used for refill = {grid_spacing_popcorn:.4f} µm")

                if kept_points.shape[0] < 3:
                    raise ValueError(
                        "Popcorn correction removed too many points; not enough data remain."
                    )

                refilled_points, popcorn_points, refill_diag = refill_removed_points_pit_only(
                    kept_points,
                    removed_points,
                    xy_spacing=grid_spacing_popcorn,
                    z_low=z_low,
                    z_high=z_high,
                    k=POPCORN_INTERP_K,
                    power=POPCORN_IDW_POWER
                )

                merge_diag = refill_diag['merge_diag']
                surface_clean_diag = refill_diag['surface_clean_diag']
                print(
                    "[Popcorn debug] Pit-only refill: "
                    f"surface raw = {refill_diag['n_surface_points_raw']}, "
                    f"pit seed pts = {refill_diag['n_pit_seed_points']}, "
                    f"removed pts = {refill_diag['n_removed_points']}, "
                    f"fallback-to-all = {refill_diag['used_full_kept_fallback']}"
                )
                print(
                    "[Popcorn debug] Surface cleanup: "
                    f"surface unique = {surface_clean_diag['n_surface_after_unique']}, "
                    f"inside-pit comps = {surface_clean_diag['n_surface_components_inside_pit']}, "
                    f"island pts removed = {surface_clean_diag['n_surface_points_removed_islands']}, "
                    f"hole cells filled = {surface_clean_diag['n_surface_hole_cells_filled']}, "
                    f"surface final = {surface_clean_diag['n_surface_final']}"
                )
                print(
                    "[Popcorn debug] Surface/pit merge: "
                    f"surface kept = {merge_diag['n_surface_points']}, "
                    f"pit input = {merge_diag['n_pit_points_input']}, "
                    f"pit added = {merge_diag['n_pit_points_added']}, "
                    f"pit skipped overlap = {merge_diag['n_pit_points_skipped_overlap']}"
                )
                completed_pit_points = refill_diag['completed_pit_points']

                print(
                    "[Popcorn debug] Volume cloud: "
                    f"pit-only points = {completed_pit_points.shape[0]}, "
                    f"merged debug points = {popcorn_points.shape[0]}"
                )

                if PLOT_DEBUG_CONTOUR_POPCORN and len(popcorn_points) >= 3:
                    x = popcorn_points[:, 0]
                    y = popcorn_points[:, 1]
                    z_plot = popcorn_points[:, 2]
                    plt.tricontourf(x, y, z_plot, levels=100, cmap='viridis')
                    plt.gca().set_aspect('equal')
                    plt.xlabel('X')
                    plt.ylabel('Y')
                    plt.colorbar()
                    plt.title('Popcorn-corrected point cloud contour')
                    plt.show()

                # IMPORTANT: compute the popcorn-corrected volume from the pit cloud only.
                # The merged surface+pit cloud is used only for debug visualization, because
                # including shallow surface points in the meshing step would greatly inflate
                # the integrated volume.
                (
                    popcorn_corrected_volume,
                    popcorn_corrected_volume_err,
                    xyz_popcorn,
                ) = compute_volume_and_uncertainty_from_point_cloud(
                    completed_pit_points,
                    voxel_size=voxel_size,
                    plot_mesh=PLOT_DEBUG_MESH_POPCORN
                )

                popcorn_corrected_diameter = 2 * math.sqrt(
                    popcorn_corrected_volume / (math.pi * maximum_pit_depth)
                )

                print_popcorn_kde_debug(
                    diagnostics=popcorn_diag,
                    points_before=points_popcorn_base,
                    removed_points=removed_points,
                    refilled_points=refilled_points,
                    regular_volume=pit_volume,
                    corrected_volume=popcorn_corrected_volume,
                )

                print(f"Popcorn removed z-range: {popcorn_z_range_text}")
                print(f"Popcorn points removed/refilled: {popcorn_removed_points}")
                print(
                    "Popcorn-corrected pit volume: "
                    f"{popcorn_corrected_volume:.2f} um3"
                )
            else:
                popcorn_corrected_volume = pit_volume
                popcorn_corrected_volume_err = pit_volume_err
                popcorn_corrected_diameter = pit_diameter
                print_popcorn_kde_debug(
                    diagnostics=popcorn_diag,
                    points_before=points_popcorn_base,
                    removed_points=np.empty((0, 3), dtype=float),
                    refilled_points=np.empty((0, 3), dtype=float),
                    regular_volume=pit_volume,
                    corrected_volume=pit_volume,
                )
                print("Popcorn window found, but no points fell inside it. Corrected volume equals regular volume.")
        else:
            popcorn_corrected_volume = pit_volume
            popcorn_corrected_volume_err = pit_volume_err
            popcorn_corrected_diameter = pit_diameter
            print_popcorn_kde_debug(
                diagnostics=popcorn_diag,
                points_before=points_popcorn_base,
                removed_points=np.empty((0, 3), dtype=float),
                refilled_points=np.empty((0, 3), dtype=float),
                regular_volume=pit_volume,
                corrected_volume=pit_volume,
            )
            print("No valid popcorn KDE window found. Popcorn-corrected volume equals regular volume.")

    return (
        pit_bottom,
        maximum_pit_depth,
        pit_diameter,
        pit_volume,
        pit_volume_err,
        popcorn_corrected_diameter,
        popcorn_corrected_volume,
        popcorn_corrected_volume_err,
        popcorn_components_removed,
        popcorn_removed_points,
        popcorn_z_range_text,
    )


# =============================================================================
# INTERACTIVE RUNNER
# =============================================================================

RESULT_COLUMNS = [
    'Analysis Name',
    'Pit Bottom (µm)',
    'Maximum Pit Depth (µm)',
    'Equivalent Pit Diameter (µm)',
    'Pit Volume (µm3)',
    'Pit Volume Uncertainty (µm3)',
    'Popcorn Corrected Equivalent Pit Diameter (µm)',
    'Popcorn Corrected Pit Volume (µm3)',
    'Popcorn Corrected Pit Volume Uncertainty (µm3)',
    'Popcorn Clusters Removed',
    'Popcorn Points Removed/Refilled',
    'Popcorn Removed Z Range (µm)',
]


def format_analysis_name(file_path):
    """Return the output analysis name after removing the optional suffix."""
    file_name = os.path.basename(file_path)
    if REMOVE_SUFFIX_FROM_FILENAME and file_name.endswith(REMOVE_SUFFIX_FROM_FILENAME):
        file_name = file_name.replace(REMOVE_SUFFIX_FROM_FILENAME, '')
    return file_name


def analyze_files(file_paths):
    """Analyze each selected file and return a list of output-table rows."""
    results = []

    for file_path in file_paths:
        try:
            (
                pit_bottom,
                maximum_pit_depth,
                pit_diameter,
                pit_volume,
                pit_volume_err,
                popcorn_corrected_diameter,
                popcorn_corrected_volume,
                popcorn_corrected_volume_err,
                popcorn_components_removed,
                popcorn_removed_points,
                popcorn_z_range_text,
            ) = analyze_ply_file(file_path)

            results.append((
                format_analysis_name(file_path),
                pit_bottom,
                maximum_pit_depth,
                pit_diameter,
                pit_volume,
                pit_volume_err,
                popcorn_corrected_diameter,
                popcorn_corrected_volume,
                popcorn_corrected_volume_err,
                popcorn_components_removed,
                popcorn_removed_points,
                popcorn_z_range_text,
            ))

        except Exception as exc:
            print(f"Error processing file {file_path}: {exc}")

    return results


def results_to_dataframe(results):
    """Convert analysis results into the Excel-ready pandas DataFrame."""
    return pd.DataFrame(results, columns=RESULT_COLUMNS)


def choose_input_files():
    """Open a file dialog for selecting one or more PLY point-cloud files."""
    return filedialog.askopenfilenames(
        title='Select .ply files',
        filetypes=[('PLY files', '*.ply')]
    )


def choose_output_file():
    """Open a file dialog for choosing the Excel output file."""
    return filedialog.asksaveasfilename(
        defaultextension='.xlsx',
        filetypes=[('Excel files', '*.xlsx')],
        title='Save the results as'
    )


def main():
    """Run the interactive point-cloud volume workflow."""
    Tk().withdraw()
    file_paths = choose_input_files()

    if not file_paths:
        print('No files selected.')
        return

    results = analyze_files(file_paths)
    if not results:
        print('No files were processed successfully.')
        return

    output_file = choose_output_file()
    if not output_file:
        print('No output file selected. Analysis results not saved.')
        return

    df = results_to_dataframe(results)
    df.to_excel(output_file, index=False)
    print('Analysis completed. Results written to:', output_file)


if __name__ == '__main__':
    main()

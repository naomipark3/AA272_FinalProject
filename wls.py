"""Weighted least squares (WLS) positioning with C/N0-based weights (this was built specifically from
Groves & Jiang 2013, J. Navigation 66:653).

The pseudorange error variance is modeled as sigma^2 = C_CN0 * 10^(-CN0/10) [m^2], where C_CN0 = 1.1e4 m^2. (this 
is detailed in the Groves & Jiang paper and our writeup). 
Weights are 1/sigma^2, so strong signals count more than weak (likely obstructed/multipath) ones in our case.

Optional consistency check (same paper, Sec. 3): if the weighted residual sum of squares exceeds a chi-square
threshold, drop the measurement with the largest normalized residual and re-solve, down to 5 satellites.

Same pipeline as ols.py: uncorrected OLS -> iono/tropo corrections -> elevation mask -> WLS.
Writes <name>_wls.csv next to each table and prints the error vs. truth if a <site>_ref.json is present.
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import chi2

import corrections
from ols import report, run_ols

C_CN0 = 1.1e4  # m^2


def cn0_variance(cn0):
    return C_CN0 * 10 ** (-np.asarray(cn0, float) / 10)


def solve_epoch_weighted(sat_pos, rho, w, x0, iters=10, tol=1e-4):
    """Gauss-Newton WLS. w: (N,) weights = 1/sigma^2. Returns [x,y,z,b], residuals, G."""
    x = x0.copy()
    for _ in range(iters):
        los = sat_pos - x[:3]
        r = np.linalg.norm(los, axis=1)
        G = np.column_stack([-los / r[:, None], np.ones(len(rho))])
        GtW = G.T * w
        dx = np.linalg.solve(GtW @ G, GtW @ (rho - (r + x[3])))
        x += dx
        if np.linalg.norm(dx) < tol:
            break
    return x, rho - (np.linalg.norm(sat_pos - x[:3], axis=1) + x[3]), G


def run_wls(table: pd.DataFrame, consistency_check=False, p_fa=0.01) -> pd.DataFrame:
    rho_col = "rho_m" if "rho_m" in table else None
    rows, x = [], np.zeros(4)
    for t, g in table.groupby("t_gps"):
        if len(g) < 4:
            continue
        sat = g[["sat_x", "sat_y", "sat_z"]].to_numpy()
        rho = g[rho_col].to_numpy() if rho_col else (g.pseudorange_m + g.sat_clk_m).to_numpy()
        cn0 = g.cn0.fillna(g.cn0.median()).to_numpy()
        var = cn0_variance(cn0)
        keep = np.ones(len(g), bool)
        while True:
            xk, res, G = solve_epoch_weighted(sat[keep], rho[keep], 1 / var[keep], x)
            dof = keep.sum() - 4
            if not consistency_check or dof < 2:
                break
            if res @ (res / var[keep]) <= chi2.ppf(1 - p_fa, dof):
                break
            worst = np.flatnonzero(keep)[np.argmax(np.abs(res) / np.sqrt(var[keep]))]
            keep[worst] = False
        x = xk  # warm start for next epoch
        Q = np.linalg.inv(G.T @ G)
        lat, lon, h = corrections.geodetic(*x[:3])
        rows.append({
            "t_gps": t, "x": x[0], "y": x[1], "z": x[2], "clock_bias_m": x[3],
            "lat_deg": np.degrees(lat), "lon_deg": np.degrees(lon), "h_m": h,
            "n_sats": int(keep.sum()), "n_excluded": int((~keep).sum()),
            "pdop": np.sqrt(np.trace(Q[:3, :3])), "res_rms_m": np.sqrt(np.mean(res**2)),
            "mean_cn0": cn0[keep].mean(),
        })
    return pd.DataFrame(rows)


#EDIT BASED ON THE SPECIFIC DATA WE'RE WORKING WITH
TABLE_PATH = "cors_algorithm_data/p222_2026_310/p2223100_blocked_table.csv"  # *_table.csv file, or folder searched recursively
CORRECT = True                      # apply iono/tropo corrections and elevation mask
ELEV_MASK_DEG = 10
CONSISTENCY_CHECK = False           # drop inconsistent measurements (chi-square test)
KLOBUCHAR_FALLBACK = "gnss_logs/11_05_22_15_44/gnss_log_2026_11_05_22_15_44.txt"

if __name__ == "__main__":
    root = Path(__file__).parent  # relative paths resolve from the project folder
    path = root / TABLE_PATH
    tables = [path] if path.is_file() else sorted(path.rglob("*_table.csv"))
    for tp in tables:
        print(f"Table: {tp.name}\n")
        table = pd.read_csv(tp)
        refs = list(tp.parent.glob("*_ref.json"))
        ref = np.array(json.loads(refs[0].read_text())["ecef_m"]) if refs else None

        name = "WLS uncorrected"
        if CORRECT:
            klob, src = corrections.find_klobuchar(tp.parent, root / KLOBUCHAR_FALLBACK)
            print(f"Klobuchar coefficients from: {src.name if src else 'none found, skipping ionosphere'}")
            table = corrections.correct(table, run_ols(table), klob)
            table = table[table.el >= ELEV_MASK_DEG]
            name = f"WLS corrected ({ELEV_MASK_DEG} deg elevation mask)"
        if CONSISTENCY_CHECK:
            name += ", consistency check on"

        sol = run_wls(table, CONSISTENCY_CHECK)
        report(name, sol, ref)
        if CONSISTENCY_CHECK:
            print(f"Measurements excluded: {sol.n_excluded.sum()} ({(sol.n_excluded > 0).mean() * 100:.1f} percent of epochs)\n")

        out = tp.with_name(tp.name.replace("_table.csv", "_wls.csv"))
        sol.to_csv(out, index=False)
        print(f"Saved: {out.name}\n")
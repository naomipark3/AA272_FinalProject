"""Ordinary least squares (OLS) positioning: one fix per epoch from a rinex_adapter table.

Unknowns per epoch: receiver ECEF x, y, z and receiver clock bias b, all in meters.
With CORRECT on: solve uncorrected, use that position to compute iono/tropo corrections (corrections.py),
apply the elevation mask, and solve again. Writes <name>_ols.csv next to each table.
If a <site>_ref.json is in the same folder, prints the error vs. truth.
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd

import corrections

def solve_epoch(sat_pos, rho, x0, iters=10, tol=1e-4):
    """Gauss-Newton OLS. sat_pos (N,3), rho (N,) corrected pseudoranges. Returns [x,y,z,b], residuals, G."""
    x = x0.copy()
    for _ in range(iters):
        los = sat_pos - x[:3]
        r = np.linalg.norm(los, axis=1)
        G = np.column_stack([-los / r[:, None], np.ones(len(rho))])
        dx = np.linalg.lstsq(G, rho - (r + x[3]), rcond=None)[0]
        x += dx
        if np.linalg.norm(dx) < tol:
            break
    return x, rho - (np.linalg.norm(sat_pos - x[:3], axis=1) + x[3]), G


def enu_matrix(lat, lon):
    sl, cl, so, co = np.sin(lat), np.cos(lat), np.sin(lon), np.cos(lon)
    return np.array([[-so, co, 0], [-sl * co, -sl * so, cl], [cl * co, cl * so, sl]])


def run_ols(table: pd.DataFrame) -> pd.DataFrame:
    rho_col = "rho_m" if "rho_m" in table else None
    rows, x = [], np.zeros(4)
    for t, g in table.groupby("t_gps"):
        if len(g) < 4:
            continue
        sat = g[["sat_x", "sat_y", "sat_z"]].to_numpy()
        rho = g[rho_col].to_numpy() if rho_col else (g.pseudorange_m + g.sat_clk_m).to_numpy()
        x, res, G = solve_epoch(sat, rho, x)  # warm start from previous epoch
        Q = np.linalg.inv(G.T @ G)
        lat, lon, h = corrections.geodetic(*x[:3])
        rows.append({
            "t_gps": t, "x": x[0], "y": x[1], "z": x[2], "clock_bias_m": x[3],
            "lat_deg": np.degrees(lat), "lon_deg": np.degrees(lon), "h_m": h,
            "n_sats": len(g), "pdop": np.sqrt(np.trace(Q[:3, :3])), "res_rms_m": np.sqrt(np.mean(res**2)),
        })
    return pd.DataFrame(rows)


def _vec(v):
    return "(" + ", ".join(f"{x:.2f}" for x in v) + ")"


def report(name, sol: pd.DataFrame, ref_ecef=None) -> None:
    print(f"Solution: {name}")
    print(f"Fixes: {len(sol)}")
    print(f"Median satellites: {sol.n_sats.median():.0f}")
    print(f"Median PDOP: {sol.pdop.median():.2f}")
    print(f"Median residual RMS: {sol.res_rms_m.median():.2f} m")
    if ref_ecef is not None:
        lat, lon, _ = corrections.geodetic(*ref_ecef)
        enu = (sol[["x", "y", "z"]].to_numpy() - ref_ecef) @ enu_matrix(lat, lon).T
        horiz = np.hypot(enu[:, 0], enu[:, 1])
        print(f"Mean error East/North/Up: {_vec(enu.mean(0))} m")
        print(f"Std of error East/North/Up: {_vec(enu.std(0))} m")
        print(f"Horizontal error that 95 percent of epochs are within: {np.percentile(horiz, 95):.2f} m")
        print(f"3D RMS error: {np.sqrt((enu**2).sum(1).mean()):.2f} m")
    print()


#EDIT BASED ON THE SPECIFIC DATA WE'RE WORKING WITH
TABLE_PATH = "cors_algorithm_data/p222_2026_310/p2223100_blocked_table.csv"  # *_table.csv file, or folder searched recursively
CORRECT = True                      # apply iono/tropo corrections and elevation mask
ELEV_MASK_DEG = 10
KLOBUCHAR_FALLBACK = "gnss_logs/11_05_22_15_44/gnss_log_2026_11_05_22_15_44.txt"  # used if the folder has no coefficients

if __name__ == "__main__":
    root = Path(__file__).parent  # relative paths resolve from the project folder
    path = root / TABLE_PATH
    tables = [path] if path.is_file() else sorted(path.rglob("*_table.csv"))
    for tp in tables:
        print(f"Table: {tp.name}\n")
        table = pd.read_csv(tp)
        refs = list(tp.parent.glob("*_ref.json"))
        ref = np.array(json.loads(refs[0].read_text())["ecef_m"]) if refs else None

        sol = run_ols(table)
        report("uncorrected", sol, ref)
        if CORRECT:
            klob, src = corrections.find_klobuchar(tp.parent, root / KLOBUCHAR_FALLBACK)
            print(f"Klobuchar coefficients from: {src.name if src else 'none found, skipping ionosphere'}")
            table = corrections.correct(table, sol, klob)
            sol = run_ols(table[table.el >= ELEV_MASK_DEG])
            report(f"corrected ({ELEV_MASK_DEG} deg elevation mask)", sol, ref)

        out = tp.with_name(tp.name.replace("_table.csv", "_ols.csv"))
        sol.to_csv(out, index=False)
        print(f"Saved: {out.name}\n")
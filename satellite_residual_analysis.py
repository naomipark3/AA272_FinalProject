from pathlib import Path
import numpy as np
import pandas as pd

from rinex_adapter import build_table
from ols import run_ols, solve_epoch
import corrections

root = Path(__file__).parent
folder = root / "gnss_logs"
nav = folder / "brdc3270.26n"

#experimental configurations
trials = {
    "14_59_19": "Clear",
    "15_07_56": "A4 - 90",
    "15_13_59": "A3 - 90",
    "15_22_10": "A2 - 90",
    "15_28_21": "A1.5 - 90",
    "15_37_41": "A1.5 - 70",
    "15_45_04": "A1.5 - 40",
    "15_51_46": "A1.5 - 20",
    "15_58_44": "Blocked"
}

#read Klobuchar coefficients
coeffs = {}

with open(nav) as f:
    for line in f:
        label = line[60:].strip()

        if label in ("ION ALPHA", "ION BETA"):
            coeffs[label] = np.array([
                float(v.replace("D", "E"))
                for v in line[:60].split()
            ])

        if label == "END OF HEADER":
            break

klob = (coeffs["ION ALPHA"], coeffs["ION BETA"])

all_results = []

#process each experimental trial
for timestamp, trial in trials.items():

    obs = folder / f"gnss_log_2026_11_23_{timestamp}.26o"

    #build satellite measurement table
    table = build_table(obs, nav, systems=("G",))

    #initial OLS solution
    sol = run_ols(table)

    #apply atmospheric corrections
    table = corrections.correct(table, sol, klob)

    #apply elevation mask
    table = table[table.el >= 10]

    rows = []
    x = np.zeros(4)

    #extract individual satellite residuals
    for t, g in table.groupby("t_gps"):
        if len(g) < 4:
            continue
        sat = g[["sat_x", "sat_y", "sat_z"]].to_numpy()
        rho = g["rho_m"].to_numpy()
        x, res, G = solve_epoch(sat, rho, x)

        for i, (_, satellite) in enumerate(g.iterrows()):
            rows.append({
                "trial": trial,
                "t_gps": t,
                "sv": satellite.sv,
                "cn0": satellite.cn0,
                "elevation_deg": satellite.el,
                "azimuth_deg": satellite.az,
                "residual_m": res[i],
                "abs_residual_m": abs(res[i])
            })

    results = pd.DataFrame(rows)
    all_results.append(results)

    #validation statistics
    epoch_rms = results.groupby("t_gps")["residual_m"].apply(lambda r: np.sqrt(np.mean(r**2)))

    print(f"\nTrial: {trial}")
    print(f"Measurements: {len(results)}")
    print(f"Epochs: {len(epoch_rms)}")
    print(f"Mean C/N0: {results.cn0.mean():.4f} dB-Hz")
    print(f"Mean epoch RMS residual: {epoch_rms.mean():.4f} m")

#combine all nine trials
combined = pd.concat(all_results, ignore_index=True)

out = folder / "all_satellite_residuals.csv"
combined.to_csv(out, index=False)

print(f"\nTotal measurements: {len(combined)}")
print(f"Saved to: {out}")
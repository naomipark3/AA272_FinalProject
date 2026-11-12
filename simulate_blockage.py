"""Simulated obstruction on a table with a known reference position (e.g. CORS) so we can initially
test how well OLS is working in comparison to WLS. 

Satellites inside a patch of sky (azimuth/elevation window) get what an obstruction would typically cause:
a C/N0 drop and a positive range error (reflected signals travel a longer path). Each blocked satellite gets
its own constant range error, drawn uniformly from RANGE_ERROR_M. Everything else is untouched.

Writes <name>_blocked_table.csv next to the input (**within the same overarching folder), with an extra
`blocked` column, so ols.py and wls.py run on it unchanged and report error against the same <site>_ref.json.
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd

import corrections

# Edit these based on the data we want to generate blockage for. 
TABLE_PATH = "cors_algorithm_data/p222_2026_310/p2223100_table.csv"
AZ_RANGE_DEG = (90, 180)   # blocked azimuths (clockwise from north)
EL_RANGE_DEG = (10, 40)    # blocked elevations
CN0_DROP_DB = 12
RANGE_ERROR_M = (10, 50)   # per-satellite constant error, uniform in this range
SEED = 0

if __name__ == "__main__":
    root = Path(__file__).parent  # relative paths resolve from the project folder
    tp = root / TABLE_PATH
    table = pd.read_csv(tp)
    ref = np.array(json.loads(next(tp.parent.glob("*_ref.json")).read_text())["ecef_m"])

    el, az = corrections.elev_az(np.tile(ref, (len(table), 1)), table[["sat_x", "sat_y", "sat_z"]].to_numpy())
    el, az = np.degrees(el), np.degrees(az)
    blocked = (az >= AZ_RANGE_DEG[0]) & (az <= AZ_RANGE_DEG[1]) & (el >= EL_RANGE_DEG[0]) & (el <= EL_RANGE_DEG[1])

    rng = np.random.default_rng(SEED)
    sv_error = {sv: rng.uniform(*RANGE_ERROR_M) for sv in sorted(table.sv.unique())}
    table["blocked"] = blocked
    table.loc[blocked, "cn0"] -= CN0_DROP_DB
    table.loc[blocked, "pseudorange_m"] += table.loc[blocked, "sv"].map(sv_error)

    out = tp.with_name(tp.name.replace("_table.csv", "_blocked_table.csv"))
    table.to_csv(out, index=False)
    per_epoch = table.groupby("t_gps").blocked.sum()
    print(f"Blocked measurements: {blocked.sum()} of {len(table)} ({blocked.mean() * 100:.1f} percent)")
    print(f"Epochs with at least one blocked satellite: {(per_epoch > 0).mean() * 100:.1f} percent")
    print(f"Blocked satellites: {', '.join(sorted(table.loc[blocked, 'sv'].unique()))}")
    print(f"Saved: {out.name}")
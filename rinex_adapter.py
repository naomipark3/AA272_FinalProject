"""Converts RINEX observations and broadcast navigation data into a measurement table for the
OLS/WLS solver. This script basically allows us to 

Output columns (one row per epoch per satellite):
    t_gps          receive time, seconds since GPS epoch (1980-01-06)
    sv, system     e.g. 'G05', 'G'
    pseudorange_m  raw code pseudorange
    cn0            C/N0 [dB-Hz] (NaN if not in file)
    sat_x/y/z      satellite ECEF at transmit time, rotated into the receive-time ECEF frame [m]
    sat_clk_m      satellite clock correction incl. relativistic term and L1 group delay [m];
                   corrected range = pseudorange_m + sat_clk_m
attrs: iono (Klobuchar alpha/beta), approx_pos (header ECEF), source file.

Adding a constellation: add a System to SYSTEMS. Kepler-model systems (Galileo, BeiDou MEO/IGSO)
need only constants; GLONASS and BeiDou GEO need their own `orbit` function.
"""
import gzip
import io
from dataclasses import dataclass
from pathlib import Path
from typing import Callable

import georinex as gr
import numpy as np
import pandas as pd

C = 299_792_458.0
GPS_EPOCH = np.datetime64("1980-01-06T00:00:00", "ns")
WEEK = 604_800.0


def kepler(eph: pd.DataFrame, tk: np.ndarray, mu: float, we: float):
    """Broadcast Keplerian orbit (IS-GPS-200 Table 20-IV). Returns ECEF (N,3) and eccentric anomaly."""
    A = eph.sqrtA.values ** 2
    ecc = eph.Eccentricity.values
    M = eph.M0.values + (np.sqrt(mu / A**3) + eph.DeltaN.values) * tk
    E = M.copy()
    for _ in range(10):
        E = M + ecc * np.sin(E)
    v = np.arctan2(np.sqrt(1 - ecc**2) * np.sin(E), np.cos(E) - ecc)
    phi = v + eph.omega.values
    s2, c2 = np.sin(2 * phi), np.cos(2 * phi)
    u = phi + eph.Cus.values * s2 + eph.Cuc.values * c2
    r = A * (1 - ecc * np.cos(E)) + eph.Crs.values * s2 + eph.Crc.values * c2
    i = eph.Io.values + eph.IDOT.values * tk + eph.Cis.values * s2 + eph.Cic.values * c2
    Om = eph.Omega0.values + (eph.OmegaDot.values - we) * tk - we * eph.Toe.values
    xp, yp = r * np.cos(u), r * np.sin(u)
    xyz = np.column_stack([
        xp * np.cos(Om) - yp * np.cos(i) * np.sin(Om),
        xp * np.sin(Om) + yp * np.cos(i) * np.cos(Om),
        yp * np.sin(i),
    ])
    return xyz, E


@dataclass(frozen=True)
class System:
    name: str
    codes: tuple          # pseudorange obs codes, preferred first (RINEX 3 then RINEX 2 names)
    mu: float
    we: float
    tgd: str              # nav field holding the L1 group delay
    t_offset: float = 0.0  # system time minus GPS time [s]
    orbit: Callable = kepler


SYSTEMS = {
    "G": System("GPS", ("C1C", "C1"), 3.986005e14, 7.2921151467e-5, "TGD"),
}


def _open_text(path: Path):
    return gzip.open(path, "rt") if path.suffix == ".gz" else open(path)


def _header(path: Path) -> str:
    lines = []
    with _open_text(path) as f:
        for line in f:
            lines.append(line)
            if "END OF HEADER" in line:
                break
    return "".join(lines)


def _load(path: Path, systems):
    """georinex load; RINEX 4 obs is relabeled 3.05 (identical record format for obs)."""
    hdr = _header(path)
    if float(hdr[:9]) >= 4 and "OBSERVATION DATA" in hdr[:80]:
        with _open_text(path) as f:
            txt = f.read()
        return gr.load(io.StringIO("     3.05" + txt[9:]), use=set(systems)), hdr
    return gr.load(path, use=set(systems)), hdr


def _to_gps_seconds(t) -> np.ndarray:
    return (np.asarray(t, "datetime64[ns]") - GPS_EPOCH) / np.timedelta64(1, "s")


def load_obs(path, systems=("G",)) -> pd.DataFrame:
    path = Path(path)
    obs, hdr = _load(path, systems)
    ts = obs.attrs.get("time_system", "GPS")
    # GnssLogger writes GPS-time epochs but labels them GLO (verified against TimeNanos - FullBiasNanos).
    if ts != "GPS" and not (ts == "GLO" and "GnssLogger" in hdr):
        raise NotImplementedError(f"obs time system {ts!r}")

    frames = []
    for s in systems:
        sub = obs.sel(sv=[v for v in obs.sv.values if v[0] == s])
        if not sub.sv.size:
            continue
        pr = cn0 = None
        for code in SYSTEMS[s].codes:
            if code in sub:
                pr = sub[code] if pr is None else pr.combine_first(sub[code])
                scode = "S" + code[1:]
                if scode in sub:
                    cn0 = sub[scode] if cn0 is None else cn0.combine_first(sub[scode])
        if pr is None:
            continue
        df = pr.to_dataframe(name="pseudorange_m")[["pseudorange_m"]]
        df["cn0"] = cn0.to_dataframe(name="cn0")["cn0"] if cn0 is not None else np.nan
        frames.append(df.reset_index())
    df = pd.concat(frames).dropna(subset=["pseudorange_m"])
    df["t_gps"] = _to_gps_seconds(df.pop("time"))
    df["system"] = df.sv.str[0]
    df.attrs.update(approx_pos=obs.attrs.get("position"), source=str(path))
    return df[["t_gps", "sv", "system", "pseudorange_m", "cn0"]].reset_index(drop=True)


def load_nav(path, systems=("G",)) -> pd.DataFrame:
    nav, _ = _load(Path(path), systems)
    df = nav.to_dataframe().dropna(subset=["sqrtA"]).reset_index()
    df = df[df.health == 0]
    df["system"] = df.sv.str[0]
    df["t_toc"] = _to_gps_seconds(df.time) - df.system.map(lambda s: SYSTEMS[s].t_offset)
    df.attrs["iono"] = {k: v for k, v in nav.attrs.items() if k.startswith("ionospheric_corr")}
    return df


def build_table(obs_path, nav_path, systems=("G",), max_age_s=4 * 3600) -> pd.DataFrame:
    obs, nav = load_obs(obs_path, systems), load_nav(nav_path, systems)
    df = pd.merge_asof(
        obs.sort_values("t_gps"),
        nav.drop(columns="system").sort_values("t_toc"),
        left_on="t_gps", right_on="t_toc", by="sv",
        direction="nearest", tolerance=max_age_s,
    ).dropna(subset=["sqrtA"])

    out = []
    for s, g in df.groupby("system"):
        sysm = SYSTEMS[s]
        t_tx = g.t_gps.values - g.pseudorange_m.values / C
        dtoc = t_tx - g.t_toc.values
        dt_sv = g.SVclockBias.values + g.SVclockDrift.values * dtoc + g.SVclockDriftRate.values * dtoc**2
        t_tx = t_tx - dt_sv
        tk = ((t_tx + sysm.t_offset) % WEEK) - g.Toe.values
        tk = (tk + WEEK / 2) % WEEK - WEEK / 2
        xyz, E = sysm.orbit(g, tk, sysm.mu, sysm.we)
        rel = -2 * np.sqrt(sysm.mu) / C**2 * g.Eccentricity.values * g.sqrtA.values * np.sin(E)
        theta = sysm.we * (g.t_gps.values - t_tx)
        c, sn = np.cos(theta), np.sin(theta)
        g = g.assign(
            sat_x=c * xyz[:, 0] + sn * xyz[:, 1],
            sat_y=-sn * xyz[:, 0] + c * xyz[:, 1],
            sat_z=xyz[:, 2],
            sat_clk_m=C * (dt_sv + rel - g[sysm.tgd].fillna(0).values),
        )
        out.append(g)

    cols = ["t_gps", "sv", "system", "pseudorange_m", "cn0", "sat_x", "sat_y", "sat_z", "sat_clk_m"]
    table = pd.concat(out)[cols].sort_values(["t_gps", "sv"]).reset_index(drop=True)
    table.attrs.update(obs.attrs, iono=nav.attrs["iono"])
    return table


def add_elev_az(table: pd.DataFrame, rx_ecef) -> pd.DataFrame:
    """Elevation/azimuth [deg] of each satellite from a receiver ECEF position."""
    x, y, z = rx_ecef
    lon = np.arctan2(y, x)
    lat = np.arctan2(z, np.hypot(x, y) * (1 - 6.69437999014e-3))  # geodetic approx, fine for el/az
    d = table[["sat_x", "sat_y", "sat_z"]].values - np.asarray(rx_ecef)
    sl, cl, so, co = np.sin(lat), np.cos(lat), np.sin(lon), np.cos(lon)
    e = -so * d[:, 0] + co * d[:, 1]
    n = -sl * co * d[:, 0] - sl * so * d[:, 1] + cl * d[:, 2]
    u = cl * co * d[:, 0] + cl * so * d[:, 1] + sl * d[:, 2]
    return table.assign(el=np.degrees(np.arctan2(u, np.hypot(e, n))),
                        az=np.degrees(np.arctan2(e, n)) % 360)


def find_nav(folder: Path) -> Path:
    """Broadcast nav file in a folder (uncompressed preferred)."""
    hits = [p for pat in ("*_MN.rnx*", "*_GN.rnx*", "*.[0-9][0-9][nN]*") for p in sorted(folder.glob(pat))]
    if not hits:
        raise FileNotFoundError(f"no nav file in {folder} (run fetch_rinex.py first)")
    return min(hits, key=lambda p: p.suffix == ".gz")


#EDIT BASED ON THE SPECIFIC DATA WE'RE WORKING WITH
OBS_PATH = r"cors_algorithm_data\p222_2026_310"  # obs file, or directory searched recursively
SYSTEMS_TO_USE = ("G",)

if __name__ == "__main__":
    import re
    root = Path(__file__).parent  # relative paths resolve from the project folder
    path = root / OBS_PATH
    pat = re.compile(r"(\.\d\d[oO]|_MO\.rnx)(\.gz)?$")
    files = [path] if path.is_file() else sorted(p for p in path.rglob("*") if pat.search(p.name))
    for obs in files:
        table = build_table(obs, find_nav(obs.parent), SYSTEMS_TO_USE)
        out = obs.parent / f"{obs.name.split('.')[0]}_table.csv"
        table.to_csv(out, index=False)
        print(f"{obs.name}: {len(table)} rows, {table.t_gps.nunique()} epochs -> {out.name}")
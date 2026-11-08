"""Atmospheric corrections shared by OLS and WLS (basically applies the ionospheric
and tropospheric corrections). The functions in this file are called in ols.py to
properly apply the atmospheric corrections. 

correct(table, rx, klob) adds columns to a rinex_adapter table:
    el, az     satellite elevation/azimuth from the receiver [deg]
    iono_m     Klobuchar ionospheric delay (GPS L1) [m]
    tropo_m    Saastamoinen hydrostatic + nominal wet delay with a simple mapping function [m]
    rho_m      corrected pseudorange = pseudorange_m + sat_clk_m - iono_m - tropo_m
`rx` gives the receiver position per epoch (columns t_gps, x, y, z), e.g. an uncorrected OLS solution;
tens of meters of position error has negligible effect on these corrections.
"""
from pathlib import Path

import numpy as np
import pandas as pd

C = 299_792_458.0
A, E2 = 6378137.0, 6.69437999014e-3  # WGS84


def geodetic(x, y, z):
    lon = np.arctan2(y, x)
    p = np.hypot(x, y)
    lat = np.arctan2(z, p * (1 - E2))
    for _ in range(5):
        N = A / np.sqrt(1 - E2 * np.sin(lat) ** 2)
        h = p / np.cos(lat) - N
        lat = np.arctan2(z, p * (1 - E2 * N / (N + h)))
    return lat, lon, h


def elev_az(rx, sat):
    """rx, sat: (N,3) ECEF. Returns elevation, azimuth [rad]."""
    lat, lon, _ = geodetic(*rx.T)
    d = sat - rx
    sl, cl, so, co = np.sin(lat), np.cos(lat), np.sin(lon), np.cos(lon)
    e = -so * d[:, 0] + co * d[:, 1]
    n = -sl * co * d[:, 0] - sl * so * d[:, 1] + cl * d[:, 2]
    u = cl * co * d[:, 0] + cl * so * d[:, 1] + sl * d[:, 2]
    return np.arctan2(u, np.hypot(e, n)), np.arctan2(e, n) % (2 * np.pi)


def klobuchar(alpha, beta, lat, lon, el, az, tow):
    """IS-GPS-200 Fig. 20-4. Angles in rad, tow in s. Returns L1 delay [m]."""
    E, phi_u, lam_u = el / np.pi, lat / np.pi, lon / np.pi  # semicircles
    psi = 0.0137 / (E + 0.11) - 0.022
    phi_i = np.clip(phi_u + psi * np.cos(az), -0.416, 0.416)
    lam_i = lam_u + psi * np.sin(az) / np.cos(phi_i * np.pi)
    phi_m = phi_i + 0.064 * np.cos((lam_i - 1.617) * np.pi)
    t = (4.32e4 * lam_i + tow) % 86400
    amp = np.maximum(np.polyval(alpha[::-1], phi_m), 0)
    per = np.maximum(np.polyval(beta[::-1], phi_m), 72000)
    x = 2 * np.pi * (t - 50400) / per
    F = 1 + 16 * (0.53 - E) ** 3
    return C * F * np.where(np.abs(x) < 1.57, 5e-9 + amp * (1 - x**2 / 2 + x**4 / 24), 5e-9)


def tropo(lat, h, el, zwd=0.1):
    """Saastamoinen zenith hydrostatic delay (standard-atmosphere pressure) + nominal wet delay, mapped to elevation."""
    P = 1013.25 * (1 - 2.2557e-5 * h) ** 5.2568
    zhd = 0.0022768 * P / (1 - 0.00266 * np.cos(2 * lat) - 0.00028 * h / 1000)
    return (zhd + zwd) * 1.001 / np.sqrt(0.002001 + np.sin(el) ** 2)


def correct(table: pd.DataFrame, rx: pd.DataFrame, klob=None) -> pd.DataFrame:
    t = table.merge(rx[["t_gps", "x", "y", "z"]], on="t_gps", how="inner")
    rxp, sat = t[["x", "y", "z"]].to_numpy(), t[["sat_x", "sat_y", "sat_z"]].to_numpy()
    el, az = elev_az(rxp, sat)
    lat, lon, h = geodetic(*rxp.T)
    iono = klobuchar(*klob, lat, lon, el, az, t.t_gps.to_numpy() % 604800) if klob is not None else 0.0
    t = t.drop(columns=["x", "y", "z"]).assign(
        el=np.degrees(el), az=np.degrees(az), iono_m=iono, tropo_m=tropo(lat, h, el))
    t["rho_m"] = t.pseudorange_m + t.sat_clk_m - t.iono_m - t.tropo_m
    return t


def _parse_floats(s):
    return [float(v) for v in s.replace("D", "E").split()]


def klobuchar_from_file(path):
    """Klobuchar (alpha, beta) from a RINEX 2/3 nav header or a GnssLogger .txt. Returns None if absent."""
    path = Path(path)
    with open(path) as f:
        if path.suffix == ".txt":
            hdr = None
            for line in f:
                if line.startswith("# Raw,"):
                    hdr = line[2:].strip().split(",")
                elif line.startswith("Raw,") and hdr:
                    row = dict(zip(hdr, line.strip().split(",")))
                    try:
                        return (np.array([float(row[f"KlobucharAlpha{i}"]) for i in range(4)]),
                                np.array([float(row[f"KlobucharBeta{i}"]) for i in range(4)]))
                    except (KeyError, ValueError):
                        continue
            return None
        vals = {}
        for line in f:
            label = line[60:].strip()
            if label in ("ION ALPHA", "ION BETA"):
                vals[label[-4:].strip()] = _parse_floats(line[:60])[:4]
            elif label == "IONOSPHERIC CORR" and line[:4] in ("GPSA", "GPSB"):
                vals["ALPHA" if line[3] == "A" else "BETA"] = _parse_floats(line[4:60])[:4]
            elif label == "END OF HEADER":
                break
    return (np.array(vals["ALPHA"]), np.array(vals["BETA"])) if len(vals) == 2 else None


def find_klobuchar(folder, fallback=None):
    """First Klobuchar coefficients found in a folder's nav files or GnssLogger logs, else in `fallback`."""
    folder = Path(folder)
    candidates = [*sorted(folder.glob("*_MN.rnx")), *sorted(folder.glob("*.[0-9][0-9][nN]")),
                  *sorted(folder.glob("gnss_log_*.txt"))]
    if fallback:
        candidates.append(Path(fallback))
    for p in candidates:
        if p.exists() and (k := klobuchar_from_file(p)) is not None:
            return k, p
    return None, None
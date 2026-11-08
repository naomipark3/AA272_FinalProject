"""Download the broadcast nav file (and optionally a CORS obs file) for the day of a RINEX obs file.

Usage: set OBS_PATH and CORS_SITE at the bottom, then run the file.

Files are decompressed (gzip / Hatanaka) to plain RINEX; existing files are not re-downloaded.
Requires: pip install hatanaka truststore
"""
import gzip
import re
import urllib.request
from datetime import datetime
from pathlib import Path

import hatanaka

try:
    import truststore  # use the OS certificate store (fixes SSL verify errors on Windows)
    truststore.inject_into_ssl()
except ImportError:
    pass

S3 = "https://noaa-cors-pds.s3.amazonaws.com"  # NOAA CORS archive (geodesy.noaa.gov/corsdata retired Nov 2026)
NOAA = S3 + "/rinex/{y}/{doy}"
NAV_SOURCES = [
    "https://igs.bkg.bund.de/root_ftp/IGS/BRDC/{y}/{doy}/BRDC00WRD_S_{y}{doy}0000_01D_MN.rnx.gz",  # all constellations
    NOAA + "/brdc{doy}0.{yy}n.gz",                                                                 # GPS only
]
HEADERS = {"User-Agent": "aa272-gnss-project"}


def first_obs_date(obs_path) -> datetime:
    path = Path(obs_path)
    with (gzip.open(path, "rt") if path.suffix == ".gz" else open(path)) as f:
        for line in f:
            if "TIME OF FIRST OBS" in line:
                y, m, d = map(int, line.split()[:3])
                return datetime(y, m, d)
    raise ValueError(f"no TIME OF FIRST OBS in {path}")


def _fmt(url, date):
    return url.format(y=date.year, yy=f"{date.year % 100:02d}", doy=f"{date.timetuple().tm_yday:03d}")


def _download(url, out_dir) -> Path:
    out_dir.mkdir(parents=True, exist_ok=True)
    dest = out_dir / url.rsplit("/", 1)[1]
    if not dest.exists():
        with urllib.request.urlopen(urllib.request.Request(url, headers=HEADERS), timeout=60) as r:
            dest.write_bytes(r.read())
    return hatanaka.decompress_on_disk(dest)


def _cached(out_dir, pattern):
    hits = sorted(out_dir.glob(pattern)) if out_dir.exists() else []
    return next((p for p in hits if not p.name.endswith((".gz", ".Z"))), None)


def fetch_nav(date, out_dir="data/nav") -> Path:
    out_dir = Path(out_dir)
    doy = f"{date.timetuple().tm_yday:03d}"
    if hit := _cached(out_dir, f"*{date.year}{doy}*MN.rnx*") or _cached(out_dir, f"brdc{doy}0.*n"):
        return hit
    errors = []
    for src in NAV_SOURCES:
        try:
            return _download(_fmt(src, date), out_dir)
        except Exception as e:
            errors.append(f"{_fmt(src, date)}: {e}")
    raise RuntimeError("nav download failed:\n  " + "\n  ".join(errors))


def fetch_cors(site, date, out_dir="data/cors") -> Path:
    """Daily obs file for a NOAA CORS site (4-char ID, e.g. 'p222'). Prefers RINEX 3, falls back to RINEX 2."""
    site = site.lower()
    url = _fmt(NOAA, date) + f"/{site}/"
    prefix = url[len(S3) + 1:]
    with urllib.request.urlopen(urllib.request.Request(f"{S3}/?list-type=2&prefix={prefix}", headers=HEADERS), timeout=60) as r:
        names = {k.rsplit("/", 1)[1] for k in re.findall(r"<Key>([^<]+)</Key>", r.read().decode())}
    rnx3 = sorted(n for n in names if n.lower().startswith(site) and re.search(r"_MO\.(crx|rnx)\.gz$", n))
    rnx2 = sorted(n for n in names if re.fullmatch(rf"{site}\d{{3}}0\.\d\d[od]\.gz", n))
    if not (rnx3 or rnx2):
        raise FileNotFoundError(f"no daily obs file in {url}")
    return _download(url + (rnx3 or rnx2)[0], Path(out_dir))


def obs_files(path) -> list[Path]:
    """A single obs file, or every RINEX obs file under a directory."""
    path = Path(path)
    if path.is_file():
        return [path]
    pat = re.compile(r"(\.\d\d[oO]|_MO\.rnx)(\.gz)?$")
    return sorted(p for p in path.rglob("*") if pat.search(p.name))


#EDIT BASED ON THE SPECIFIC DATA WE'RE WORKING WITH
OBS_PATH = r"gnss_logs\11_05_22_15_44"   # obs file, or directory searched recursively
CORS_SITE = None                         # e.g. "p222", or None to skip
NAV_DIR = None                           # None = next to each obs file; or a folder relative to project
CORS_DIR = None                          # same convention

if __name__ == "__main__":
    root = Path(__file__).parent  # relative paths resolve from the project folder
    files = obs_files(root / OBS_PATH)
    if not files:
        raise FileNotFoundError(f"no RINEX obs files at {root / OBS_PATH}")
    for obs in files:
        date = first_obs_date(obs)
        print(obs.name, "nav: ", fetch_nav(date, root / NAV_DIR if NAV_DIR else obs.parent))
        if CORS_SITE:
            print(obs.name, "cors:", fetch_cors(CORS_SITE, date, root / CORS_DIR if CORS_DIR else obs.parent))
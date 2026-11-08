"""Download everything needed for the OLS dry run on CORS data into one folder called: cors_algorithm_data/<site>_<yyyy>_<doy>/
This script is basically used to generate the CORS data that will purely be used for testing that the results of OLS and WLS algorithms
are sensible and acceptable (and we can then apply these algorithms on the GNSS logger data).
The file structure is listed as follows:
    <obs file>            daily CORS observations (30 s)
    <nav file>            broadcast ephemeris for the same day
    <site>_20.coord.txt   NGS reference coordinates (raw)
    <site>_ref.json       reference ARP position in ECEF, propagated to the obs date

Usage: set SITE and DATE at the bottom, then run the file. Requires fetch_rinex.py in the same folder.
"""
import json
import re
import urllib.request
from datetime import datetime
from pathlib import Path

from fetch_rinex import HEADERS, S3, fetch_cors, fetch_nav

COORD_URL = S3 + "/coord/coord_20/{site}_20.coord.txt"


def fetch_reference(site, date, out_dir) -> dict:
    """ITRF2020 ARP position from the NGS coord file, moved to `date` with the station velocity."""
    url = COORD_URL.format(site=site.lower())
    with urllib.request.urlopen(urllib.request.Request(url, headers=HEADERS), timeout=60) as r:
        text = r.read().decode()
    (out_dir / url.rsplit("/", 1)[1]).write_text(text)

    num = r"(-?\d+\.\d+)"
    pos = re.search(rf"ITRF2020 POSITION \(EPOCH {num}\).*?\bX\s*=\s*{num}.*?\bY\s*=\s*{num}.*?\bZ\s*=\s*{num}", text, re.S)
    vel = re.search(rf"ITRF2020 VELOCITY.*?VX\s*=\s*{num}.*?VY\s*=\s*{num}.*?VZ\s*=\s*{num}", text, re.S)
    if not (pos and vel):
        raise ValueError(f"could not parse ITRF2020 position/velocity from {url}")

    epoch0 = float(pos[1])
    xyz0, v = [float(x) for x in pos.groups()[1:]], [float(x) for x in vel.groups()]
    t = date.year + (date.timetuple().tm_yday - 0.5) / 365.25  # mid-day, decimal year
    ref = {
        "site": site.lower(),
        "frame": "ITRF2020 (ARP)",
        "epoch": round(t, 4),
        "ecef_m": [x + vx * (t - epoch0) for x, vx in zip(xyz0, v)],
        "source": url,
    }
    (out_dir / f"{site.lower()}_ref.json").write_text(json.dumps(ref, indent=2))
    return ref


#EDIT BASED ON THE SPECIFIC DATA WE'RE WORKING WITH
SITE = "p222"        # NOAA CORS station ID (pick one from the NGS CORS map)
DATE = "2026-11-06"  # UTC day; matching the phone recording keeps conditions comparable
OUT_ROOT = "cors_algorithm_data"

if __name__ == "__main__":
    root = Path(__file__).parent  # relative paths resolve from the project folder
    date = datetime.strptime(DATE, "%Y-%m-%d")
    out = root / OUT_ROOT / f"{SITE.lower()}_{date.year}_{date.timetuple().tm_yday:03d}"
    out.mkdir(parents=True, exist_ok=True)

    print("obs:", fetch_cors(SITE, date, out))
    print("nav:", fetch_nav(date, out))
    ref = fetch_reference(SITE, date, out)
    print("ref:", [round(x, 3) for x in ref["ecef_m"]], ref["frame"], ref["epoch"])
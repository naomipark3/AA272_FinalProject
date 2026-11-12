# AA272 Final Project: GNSS Obstruction Study

This project compares OLS and WLS positioning on GNSS data from Android phones (recorded with GNSS Logger) under different obstruction conditions, using CORS reference stations to validate the algorithms first. 

## Files

`rinex_adapter.py` takes a RINEX observation file and the nav file in the same folder, and writes a measurement table (`<obs name>_table.csv`) next to the observation file. Each row is one satellite at one epoch, with columns `t_gps, sv, system, pseudorange_m, cn0, sat_x, sat_y, sat_z, sat_clk_m`, and the corrected range is `pseudorange_m + sat_clk_m`. Set `OBS_PATH` to a single file or a folder (folders are searched recursively). It works for both phone and CORS data and is currently GPS-only. This
basically just generates the csv file for every trial run of GNSS logger data that we will run OLS and WLS on. 

`fetch_rinex.py` takes a phone recording (a file or a folder) and downloads the broadcast nav file for that day into the same folder, so the recording can be run through the adapter. Once we have the nav data, the next step is running rinex_adapter.py on the obs and nav data together.

`fetch_cors_data.py` takes a CORS station ID and a date, and downloads that station's daily observation file, the nav file, and the station's NGS reference coordinates into `cors_algorithm_data/`. The reference position is saved as `<site>_ref.json` (ITRF2020 ECEF, in meters) and is the ground truth for checking OLS/WLS results (i.e. making sure the algorithm is producing sensible results before testing the algorithm out on GNSS Logger data).

simulate_blockage.py fakes an obstruction on the P222 data so we can test WLS against a known true position. Any satellite inside a chosen patch of sky (by default azimuth 90–180°, elevation 10–40°) has its C/N₀ lowered by 12 dB and its pseudorange lengthened by a constant 10–50 m. This mimics what an obstruction typically does: the signal gets weaker and, if it’s reflected, travels a longer path. The modified data is saved as p2223100_blocked_table.csv with a blocked column marking the affected measurements, and ols.py and wls.py run on it without any changes.

`simulate_blockage.py` fakes an obstruction on the P222 data so we can test WLS against a known true position. Any satellite inside a chosen patch of sky (by default azimuth 90–180°, elevation 10–40°) has its C/N0 lowered by 12 dB and its pseudorange lengthened by a constant 10–50 m. This mimics what an obstruction typically does: the signal gets weaker and, if it's reflected, travels a longer path. The modified data is saved as `<name>_blocked_table.csv` with a `blocked` column marking the affected measurements, and `ols.py` and `wls.py` run on it without any changes. On P222, the blockage pushed the OLS 3D RMS error from 3.08 m to 21.28 m, while WLS only went from 2.78 m to 3.50 m. Note that every corrupted signal here is also a weak one, so the simulation favors WLS by design; the field experiment tests whether real obstructions behave the same way.

`ols.py` takes the _table.csv files (a single file or a folder) and solves for the receiver position and clock bias at every epoch with at least 4 satellites, using ordinary least squares. It solves once without corrections, uses that position to compute the atmospheric corrections, drops satellites below the elevation mask (10° by default), and solves again. Results are saved as `<name>_ols.csv` next to the table (one row per epoch: position in ECEF and lat/lon/height, clock bias, satellite count, PDOP, and residual RMS). If a `_ref.json` is in the same folder, it also prints the error against the true position in East/North/Up.

`wls.py` works the same way as `ols.py` (same corrections, elevation mask, inputs, and output columns), but solves with weighted least squares, saving results as `<name>_wls.csv`. Each pseudorange is weighted by its C/N0 using the Groves & Jiang (2013) model, σ² = 1.1×10⁴ · 10^(−C/N0/10) m², so weak, likely obstructed signals count much less (about 100× less at 25 dB-Hz than at 45 dB-Hz). Setting `CONSISTENCY_CHECK = True` adds the paper's chi-square test, which drops the measurement with the largest normalized residual and re-solves whenever the measurements don't fit together, never going below 5 satellites. The output adds `mean_cn0` and `n_excluded` columns.

`corrections.py` holds the atmospheric corrections shared by OLS and WLS. Given a table and a receiver position, it adds each satellite's elevation and azimuth, its ionospheric and tropospheric delay, and a corrected range (rho_m) that the solvers use instead of the raw pseudorange.

## Data organization

Each phone recording gets its own folder in `gnss_logs/`, named after the recording time, and each CORS station-day gets its own folder in `cors_algorithm_data/`. Each folder holds everything needed to process that dataset (observations, nav file, and the adapted table). This hopefully prevents us from mixing up data and trial runs?? 

```
AA272_FinalProject/
  gnss_logs/
    11_05_22_15_44/              #one folder per phone recording
      gnss_log_..._.26o / .txt / .nmea   #this is the data we took
      BRDC00WRD_S_..._MN.rnx     #nav file (from fetch_rinex.py)
      gnss_log_..._table.csv     #adapted table (from rinex_adapter.py)
```

## Setup
(I think I will probably make a requirements.txt file for this in a bit to avoid dependency issues...)
`pip install georinex pandas numpy hatanaka truststore`
NOTE: `georinex` must be version 1.16.2 or newer. I ran into some issues when it wasn't...
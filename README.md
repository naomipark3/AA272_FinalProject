# AA272 Final Project: GNSS Obstruction Study

This project compares OLS and WLS positioning on GNSS data from Android phones (recorded with GNSS Logger) under different obstruction conditions, using CORS reference stations to validate the algorithms first. 

## Files

`rinex_adapter.py` takes a RINEX observation file and the nav file in the same folder, and writes a measurement table (`<obs name>_table.csv`) next to the observation file. Each row is one satellite at one epoch, with columns `t_gps, sv, system, pseudorange_m, cn0, sat_x, sat_y, sat_z, sat_clk_m`, and the corrected range is `pseudorange_m + sat_clk_m`. Set `OBS_PATH` to a single file or a folder (folders are searched recursively). It works for both phone and CORS data and is currently GPS-only. This
basically just generates the csv file for every trial run of GNSS logger data that we will run OLS and WLS on. 

`fetch_rinex.py` takes a phone recording (a file or a folder) and downloads the broadcast nav file for that day into the same folder, so the recording can be run through the adapter. Once we have the nav data, the next step is running rinex_adapter.py on the obs and nav data together.

`fetch_cors_data.py` takes a CORS station ID and a date, and downloads that station's daily observation file, the nav file, and the station's NGS reference coordinates into `cors_algorithm_data/`. The reference position is saved as `<site>_ref.json` (ITRF2020 ECEF, in meters) and is the ground truth for checking OLS/WLS results (i.e. making sure the algorithm is producing sensible results before testing the algorithm out on GNSS Logger data).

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
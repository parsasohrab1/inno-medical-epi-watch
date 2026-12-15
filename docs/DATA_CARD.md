# Data card — inno-medical-epi-watch

## Public evaluation data (maturity level 5)

- **Name:** CDC FluView ILINet (outpatient influenza-like illness)
- **Access:** Delphi Epidata FluView API — https://api.delphi.cmu.edu/epidata/fluview/
- **CDC portal:** https://gis.cdc.gov/grasp/fluview/fluportaldashboard.html
- **Licence:** U.S. Government public domain / CDC surveillance data redistributed by Delphi
- **Local files:** `data/public/fluview_ilinet_weekly.csv` (+ raw JSON, ignored in git if large)
- **Provenance:** `data/public/DATA_MANIFEST.json` records URL, regions, epiweek range, UTC download time, sha256
- **Primary signal:** `ili_pct` (percent of outpatient visits with ILI)
- **Geography:** HHS regions 1–10 and national (`nat`)
- **Time:** epiweeks 201040–201939 (pre-COVID primary window)
- **Allowed use:** software validation / reproducible research
- **Not allowed / not claimed:** clinical decision-making, patient-level inference, hospital HAI surveillance

## Synthetic lab fixtures

- **Source:** `python3 -m inno_medical_epi_watch generate --seed N` (deterministic)
- **Path:** `data/sample/*.csv`
- **Purpose:** unit tests and regression of detectors only — **not** maturity level 5 evidence

# inno-medical-epi-watch (EpiWatch)

Epidemiological monitoring & early-warning prototype for outpatient influenza-like illness (ILI) time series.

**Maturity level 5** — validated prototype on **real public CDC FluView ILINet** data (via Delphi Epidata), with a one-command reproducible pipeline, held-out temporal and external-geography evaluation, baselines, bootstrap uncertainty, figures, and `docs/results.json`.  
This is a **software methods** study. It is **not** clinical decision support, not Ministry deployment, not closed-loop control, and **not** hospital HAI cluster detection (that product line is HAI Sentinel).

## Maturity level 5 evidence

| Item | Detail |
|---|---|
| Dataset | CDC FluView ILINet outpatient ILI% / visit counts, HHS regions 1–10 + national, epiweeks 201040–201939 |
| Source URL | https://api.delphi.cmu.edu/epidata/fluview/ (CDC FluView portal: https://gis.cdc.gov/grasp/fluview/fluportaldashboard.html) |
| Licence | U.S. Government public domain / CDC surveillance redistributed by Delphi |
| Manifest | `data/public/DATA_MANIFEST.json` (download timestamp, sha256) |
| One command | `PYTHONPATH=src python3 -m inno_medical_epi_watch maturity5` |
| Results | `docs/results.json`, `docs/MATURITY5.md`, `docs/figures/` |
| Protocols | Temporal held-out seasons 2015–2018; external geography HHS 6–10; national aggregate; controlled spike stress on real baselines |
| Baselines | Fixed seasonal residual (z=3), EWMA, rolling z-score |
| Method | Seasonal ±2-week baseline on ILI% with **conformal-calibrated** residual threshold targeting ≤1% summer FAR on calibration regions/seasons |

### Headline metrics (from the last local run; see `docs/results.json`)

- Conformal z ≈ **3.30** (HHS 1–5, seasons ≤2014, target summer FAR ≤1%)
- Temporal event recall vs CDC-style elevated windows: **0.590** (95% CI ≈ 0.48–0.69)
- Temporal summer FAR: **0.027** (95% CI ≈ 0.005–0.056)
- Forecast MAE gain (4-week) vs trailing mean: **0.184**
- External geography (HHS 6–10) recall / summer FAR: **0.147** / **0.005** (honest geographic transfer gap)
- Controlled spike stress recall / summer FAR: **0.662** / **0.016**

Re-run the command above to regenerate numbers and figures; manuscript packs must match `docs/results.json`.

## Quick start

```bash
pip install -r requirements.txt
export PYTHONPATH=src
python3 -m inno_medical_epi_watch maturity5   # download FluView + evaluate + figures
python3 -m unittest discover -s tests -v
# Optional synthetic lab checks (not maturity level 5):
python3 -m inno_medical_epi_watch validate
python3 -m inno_medical_epi_watch demo
```

## What is implemented

- Seasonal-baseline residual alerts on ILI% with conformal false-alarm calibration
- Short-horizon (4-week) count forecast helper
- Provincial/region report helper (synthetic demo path)
- Public FluView download + dedupe + checksum manifest
- Held-out / external evaluation harness writing `docs/results.json`

## Limits (read before citing)

- Public outpatient ILINet percentages are **not** culture-confirmed outbreaks.
- Reference “elevated” labels use a CDC-style off-season mean+2SD rule (≥2 consecutive weeks)—useful for software comparison, not a clinical gold standard.
- External-geography recall is substantially lower than temporal held-out recall; do not claim nationwide plug-and-play performance.
- COVID-era disruption is outside the primary 2010–2019 evaluation window.
- No plant/hospital deployment claims; no HAI antibiogram / ward-cluster claims (mutex with HAI Sentinel).

## Author

Mohammad Parsa Sohrabi (محمد پارسا سهرابی) — independent researcher.

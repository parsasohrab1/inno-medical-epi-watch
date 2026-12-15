# Maturity level 5 evidence (real FluView ILINet)

Validated prototype: seasonal-baseline ILI outbreak alerts with conformal false-alarm control on real CDC FluView ILINet public percentages (software study; not clinical use, not hospital HAI surveillance, not deployment).

## Headline metrics (temporal held-out seasons 2015–2018, HHS 1–10)

- Conformal z (calibrated on HHS 1–5, seasons ≤2014, target summer FAR ≤1%): **3.30**
- Event recall vs CDC-style elevated windows: **0.590** (95% bootstrap CI [0.476625, 0.6916666666666667])
- Summer false-alarm rate: **0.0265** (95% CI [0.004545454545454545, 0.05600000000000001])
- Median detection delay (weeks): **12.25**
- 4-week forecast MAE gain vs trailing mean: **0.184**
- External geography (HHS 6–10) recall / summer FAR: **0.147** / **0.0045**
- Controlled spike stress on real baselines: recall **0.662**, summer FAR **0.0158**

## Reproduce

```bash
pip install -r requirements.txt
export PYTHONPATH=src
python -m inno_medical_epi_watch maturity5
```

Numbers: `docs/results.json`. Figures: `docs/figures/`. Data manifest: `data/public/DATA_MANIFEST.json`.

## Limits

- Software study on public outpatient ILI counts — not clinical decision support, not closed-loop control,
  not Ministry of Health deployment, and not hospital HAI cluster detection (see HAI Sentinel mutex).
- Reference elevated labels are CDC-style statistical baselines, not culture-confirmed outbreaks.
- COVID-era disruption is excluded from the primary 2010–2019 window used here.

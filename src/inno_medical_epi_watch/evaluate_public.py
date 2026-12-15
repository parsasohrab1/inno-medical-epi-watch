"""Maturity level 5 evaluation on real FluView ILINet public series."""
from __future__ import annotations

import json
import math
import os
from collections import defaultdict

import numpy as np

from . import core
from .public_data import load_weekly_csv

HHS_REGIONS = [f"hhs{i}" for i in range(1, 11)]
CAL_REGIONS = [f"hhs{i}" for i in range(1, 6)]
EXT_REGIONS = [f"hhs{i}" for i in range(6, 11)]

OFF_SEASON_WEEKS = set(range(22, 36))
SEASON_START_WEEK = 40


def epiweek_year(ew: int) -> int:
    return ew // 100


def epiweek_week(ew: int) -> int:
    return ew % 100


def season_id(ew: int) -> int:
    """Flu season labelled by the autumn year (e.g. 2015 for 2015w40–2016w20)."""
    y, w = epiweek_year(ew), epiweek_week(ew)
    return y if w >= SEASON_START_WEEK else y - 1


def series_by_region(rows: list[dict], regions: list[str] | None = None) -> dict[str, dict]:
    buckets: dict[str, list[dict]] = defaultdict(list)
    for r in rows:
        region = r["region"]
        if regions is not None and region not in regions:
            continue
        buckets[region].append(r)
    out = {}
    for region, items in buckets.items():
        items = sorted(items, key=lambda x: int(x["epiweek"]))
        epiweeks = np.array([int(x["epiweek"]) for x in items], dtype=int)
        counts = np.array([int(float(x["num_ili"])) for x in items], dtype=float)
        ili = np.array([float(x["ili_pct"]) if x["ili_pct"] not in (None, "") else np.nan for x in items])
        out[region] = {"epiweeks": epiweeks, "counts": counts, "ili_pct": ili}
    return out


def cdc_elevated_mask(ili_pct: np.ndarray, epiweeks: np.ndarray) -> np.ndarray:
    """Reference elevated weeks: ILI% > off-season mean + 2 SD of prior seasons, ≥2 consecutive weeks."""
    n = len(ili_pct)
    elevated = np.zeros(n, dtype=bool)
    for i in range(n):
        sid = season_id(int(epiweeks[i]))
        hist = [
            float(ili_pct[j])
            for j in range(i)
            if season_id(int(epiweeks[j])) < sid
            and epiweek_week(int(epiweeks[j])) in OFF_SEASON_WEEKS
            and not math.isnan(float(ili_pct[j]))
        ]
        if len(hist) < 8 or math.isnan(float(ili_pct[i])):
            continue
        mu = float(np.mean(hist))
        sd = float(np.std(hist, ddof=1)) if len(hist) > 1 else 0.0
        thr = mu + 2.0 * sd
        elevated[i] = float(ili_pct[i]) > thr
    final = np.zeros(n, dtype=bool)
    run = 0
    for i in range(n):
        if elevated[i]:
            run += 1
        else:
            if run >= 2:
                final[i - run : i] = True
            run = 0
    if run >= 2:
        final[n - run : n] = True
    return final


def seasonal_stats(series: np.ndarray, t: int) -> tuple[float | None, float | None]:
    vals = []
    for k in (1, 2, 3):
        for j in range(-2, 3):
            idx = t - 52 * k + j
            if 0 <= idx < t and not math.isnan(float(series[idx])):
                vals.append(float(series[idx]))
    if len(vals) < 5:
        return None, None
    mu = float(np.mean(vals))
    sd = float(np.std(vals, ddof=1)) if len(vals) > 1 else 0.05
    return mu, max(sd, 0.05)


def seasonal_residual_alert(series: np.ndarray, t: int, z: float) -> tuple[bool, float, float]:
    mu, sd = seasonal_stats(series, t)
    if mu is None:
        return False, float("nan"), float("nan")
    thr = mu + z * sd
    return bool(float(series[t]) > thr), mu, thr


def seasonal_poisson_alert(series: np.ndarray, t: int, z: float) -> tuple[bool, float, float]:
    mu = core.expected(series, t)
    if mu is None or math.isnan(float(series[t])):
        return False, float("nan"), float("nan")
    thr = mu + z * math.sqrt(mu + 1.0)
    return bool(series[t] > thr), float(mu), float(thr)


def ewma_alert(series: np.ndarray, t: int, alpha: float = 0.3, z: float = 3.0) -> bool:
    if t < 12 or math.isnan(float(series[t])):
        return False
    hist = series[:t]
    hist = hist[~np.isnan(hist)]
    if len(hist) < 12:
        return False
    level = float(hist[0])
    for x in hist[1:]:
        level = alpha * float(x) + (1 - alpha) * level
    resid = hist - level
    sd = float(np.std(resid[-52:])) if len(resid) >= 52 else float(np.std(resid))
    return bool(float(series[t]) > level + z * (sd + 1e-6))


def zscore_alert(series: np.ndarray, t: int, z: float = 3.0) -> bool:
    if t < 52 or math.isnan(float(series[t])):
        return False
    window = series[t - 52 : t]
    window = window[~np.isnan(window)]
    if len(window) < 20:
        return False
    mu = float(np.mean(window))
    sd = float(np.std(window))
    return bool(float(series[t]) > mu + z * (sd + 1e-6))


def conformal_threshold(
    series_map: dict[str, dict],
    regions: list[str],
    max_season: int,
    target_far: float = 0.01,
    z_grid: np.ndarray | None = None,
    signal: str = "ili_pct",
) -> float:
    """Smallest z with empirical summer FAR on calibration seasons ≤ target_far."""
    if z_grid is None:
        z_grid = np.linspace(2.0, 8.0, 61)
    best = float(z_grid[-1])
    met = False
    for z in z_grid:
        fa = 0
        denom = 0
        for region in regions:
            s = series_map[region]
            series = s[signal]
            ews = s["epiweeks"]
            for t in range(156, len(series)):
                if season_id(int(ews[t])) > max_season:
                    continue
                if epiweek_week(int(ews[t])) not in OFF_SEASON_WEEKS:
                    continue
                hit, _, _ = seasonal_residual_alert(series, t, z)
                denom += 1
                fa += int(hit)
        far = fa / max(denom, 1)
        if far <= target_far:
            best = float(z)
            met = True
            break
    if not met:
        # fall back to most conservative grid point
        best = float(z_grid[-1])
    return best


def detect_series(
    series: np.ndarray,
    method: str,
    z: float = 4.0,
    start: int = 156,
) -> list[dict]:
    alerts = []
    for t in range(start, len(series)):
        if math.isnan(float(series[t])):
            continue
        if method in ("seasonal_residual", "conformal_seasonal"):
            hit, mu, thr = seasonal_residual_alert(series, t, z)
        elif method == "seasonal_poisson":
            hit, mu, thr = seasonal_poisson_alert(series, t, z)
        elif method == "ewma":
            hit = ewma_alert(series, t)
            mu = thr = float("nan")
        elif method == "rolling_zscore":
            hit = zscore_alert(series, t)
            mu = thr = float("nan")
        else:
            raise ValueError(method)
        if hit:
            alerts.append({"t": t, "observed": float(series[t]), "expected": mu, "threshold": thr})
    return alerts


def event_windows(mask: np.ndarray) -> list[tuple[int, int]]:
    wins = []
    i = 0
    n = len(mask)
    while i < n:
        if mask[i]:
            j = i
            while j + 1 < n and mask[j + 1]:
                j += 1
            wins.append((i, j))
            i = j + 1
        else:
            i += 1
    return wins


def evaluate_method_on_region(
    series: np.ndarray,
    counts: np.ndarray,
    epiweeks: np.ndarray,
    elevated: np.ndarray,
    method: str,
    z: float,
    min_season: int,
    max_season: int,
) -> dict:
    alerts = detect_series(series, method, z=z)
    alert_idx = {a["t"] for a in alerts if min_season <= season_id(int(epiweeks[a["t"]])) <= max_season}
    wins = [
        (a, b)
        for a, b in event_windows(elevated)
        if min_season <= season_id(int(epiweeks[a])) <= max_season
    ]

    detected = 0
    delays = []
    for a, b in wins:
        hits = sorted(t for t in alert_idx if a <= t <= b)
        if hits:
            detected += 1
            delays.append(hits[0] - a)

    fa = 0
    denom = 0
    for t in range(156, len(series)):
        sid = season_id(int(epiweeks[t]))
        if not (min_season <= sid <= max_season):
            continue
        if epiweek_week(int(epiweeks[t])) not in OFF_SEASON_WEEKS:
            continue
        if elevated[t]:
            continue
        denom += 1
        if t in alert_idx:
            fa += 1

    errs_m, errs_b = [], []
    for T in range(170, len(counts) - 4, 4):
        sid = season_id(int(epiweeks[T]))
        if not (min_season <= sid <= max_season):
            continue
        if elevated[max(0, T - 8) : T + 4].any():
            continue
        f = core.forecast(counts[:T], 4)
        a = counts[T : T + 4]
        errs_m.append(float(np.mean(np.abs(f - a))))
        errs_b.append(float(np.mean(np.abs(counts[T - 4 : T].mean() - a))))
    forecast_gain = None
    if errs_m and np.mean(errs_b) > 0:
        forecast_gain = 1.0 - float(np.mean(errs_m)) / float(np.mean(errs_b))

    return {
        "n_events": len(wins),
        "event_recall": detected / max(len(wins), 1),
        "median_detection_delay_weeks": float(np.median(delays)) if delays else None,
        "summer_false_alarm_rate": fa / max(denom, 1),
        "summer_false_alarms": fa,
        "summer_weeks": denom,
        "n_alerts_in_window": len(alert_idx),
        "forecast_gain": forecast_gain,
        "forecast_mae_model": float(np.mean(errs_m)) if errs_m else None,
        "forecast_mae_baseline": float(np.mean(errs_b)) if errs_b else None,
    }


def bootstrap_ci(values: list[float], n_boot: int = 1000, seed: int = 0) -> list[float]:
    vals = np.array([v for v in values if v is not None], dtype=float)
    if len(vals) == 0:
        return [float("nan"), float("nan")]
    rng = np.random.default_rng(seed)
    boots = [float(np.mean(rng.choice(vals, size=len(vals), replace=True))) for _ in range(n_boot)]
    return [float(np.quantile(boots, 0.025)), float(np.quantile(boots, 0.975))]


def summarize_regions(per_region: dict[str, dict], key: str) -> dict:
    vals = [per_region[r][key] for r in per_region if per_region[r].get(key) is not None]
    if not vals:
        return {"mean": None, "ci95": [None, None], "n": 0}
    return {
        "mean": float(np.mean(vals)),
        "ci95": bootstrap_ci(vals),
        "n": len(vals),
        "per_region": {r: per_region[r][key] for r in per_region},
    }


def run_evaluation(csv_path: str = "data/public/fluview_ilinet_weekly.csv") -> dict:
    rows = load_weekly_csv(csv_path)
    series_map = series_by_region(rows, HHS_REGIONS + ["nat"])
    elevated = {r: cdc_elevated_mask(series_map[r]["ili_pct"], series_map[r]["epiweeks"]) for r in series_map}

    z_conf = conformal_threshold(series_map, CAL_REGIONS, max_season=2014, target_far=0.01)
    methods = {
        "seasonal_residual_z3": ("seasonal_residual", 3.0),
        "conformal_seasonal": ("conformal_seasonal", z_conf),
        "ewma": ("ewma", 3.0),
        "rolling_zscore": ("rolling_zscore", 3.0),
    }

    def eval_block(regions: list[str], min_season: int, max_season: int, z_override: dict | None = None) -> dict:
        out = {}
        for name, (method, z_default) in methods.items():
            z = (z_override or {}).get(name, z_default)
            per = {}
            for region in regions:
                per[region] = evaluate_method_on_region(
                    series_map[region]["ili_pct"],
                    series_map[region]["counts"],
                    series_map[region]["epiweeks"],
                    elevated[region],
                    method,
                    z,
                    min_season,
                    max_season,
                )
            out[name] = {
                "z": z,
                "signal": "ili_pct",
                "event_recall": summarize_regions(per, "event_recall"),
                "median_detection_delay_weeks": summarize_regions(per, "median_detection_delay_weeks"),
                "summer_false_alarm_rate": summarize_regions(per, "summer_false_alarm_rate"),
                "forecast_gain": summarize_regions(per, "forecast_gain"),
                "per_region": per,
            }
        return out

    temporal = eval_block(HHS_REGIONS, 2015, 2018)
    z_ext = conformal_threshold(series_map, CAL_REGIONS, max_season=2016, target_far=0.01)
    external_geo = eval_block(EXT_REGIONS, 2015, 2018, z_override={"conformal_seasonal": z_ext})
    national = eval_block(["nat"], 2015, 2018, z_override={"conformal_seasonal": z_ext})
    stress = controlled_spike_stress(series_map, HHS_REGIONS, z_conf)

    return {
        "maturity_level": 5,
        "claim": (
            "Validated prototype: seasonal-baseline ILI outbreak alerts with conformal false-alarm "
            "control on real CDC FluView ILINet public percentages (software study; not clinical use, "
            "not hospital HAI surveillance, not deployment)."
        ),
        "mutex_note": (
            "Distinct from HAI Sentinel (hospital-acquired infection cluster scan + antibiograms). "
            "EpiWatch uses population outpatient ILINet syndromic percentages only."
        ),
        "dataset": {
            "name": "CDC FluView ILINet via Delphi Epidata",
            "csv": csv_path,
            "signal": "ili_pct (outpatient ILI visit percentage)",
            "regions_primary": HHS_REGIONS,
            "external_regions": EXT_REGIONS + ["nat"],
            "epiweek_range": [
                int(min(int(r["epiweek"]) for r in rows)),
                int(max(int(r["epiweek"]) for r in rows)),
            ],
            "n_rows": len(rows),
        },
        "label_definition": (
            "Reference elevated weeks: ILI% exceeds off-season (MMWR weeks 22–35) mean+2SD from prior "
            "seasons, lasting ≥2 consecutive weeks (CDC-style baseline; threshold family related but "
            "calendar construction differs from the seasonal ±2-week residual detector)."
        ),
        "conformal_z_temporal_cal": z_conf,
        "conformal_z_external_cal": z_ext,
        "protocols": {
            "temporal_heldout_seasons_2015_2018_all_hhs": temporal,
            "external_geography_hhs6_10": external_geo,
            "national_aggregate": national,
        },
        "controlled_spike_stress_on_real_baselines": stress,
        "headline": headline_from(temporal, external_geo, stress, z_conf),
    }


def controlled_spike_stress(series_map: dict[str, dict], regions: list[str], z: float, seed: int = 0) -> dict:
    rng = np.random.default_rng(seed)
    recalls = []
    fars = []
    for region in regions:
        ili = series_map[region]["ili_pct"].copy()
        ews = series_map[region]["epiweeks"]
        cand = [
            t
            for t in range(180, len(ili) - 2)
            if epiweek_week(int(ews[t])) in OFF_SEASON_WEEKS
            and season_id(int(ews[t])) >= 2012
            and not math.isnan(float(ili[t]))
        ]
        if len(cand) < 20:
            continue
        starts = sorted(rng.choice(cand, size=min(8, len(cand) // 4), replace=False).tolist())
        filtered = []
        for s in starts:
            if all(abs(s - p) >= 8 for p in filtered):
                filtered.append(s)
        truth = np.zeros(len(ili), dtype=bool)
        for s in filtered:
            ili[s : s + 3] = ili[s : s + 3] + rng.uniform(2.5, 4.0)
            truth[s : s + 3] = True
        alerts = detect_series(ili, "conformal_seasonal", z=z)
        alert_idx = {a["t"] for a in alerts}
        hit = sum(1 for s in filtered if any(s <= t <= s + 2 for t in alert_idx))
        recalls.append(hit / max(len(filtered), 1))
        denom = sum(
            1
            for t in range(156, len(ili))
            if epiweek_week(int(ews[t])) in OFF_SEASON_WEEKS and not truth[t] and not math.isnan(float(ili[t]))
        )
        fa = sum(1 for t in alert_idx if epiweek_week(int(ews[t])) in OFF_SEASON_WEEKS and not truth[t])
        fars.append(fa / max(denom, 1))
    return {
        "n_regions": len(recalls),
        "outbreak_recall_mean": float(np.mean(recalls)) if recalls else None,
        "outbreak_recall_ci95": bootstrap_ci(recalls) if recalls else [None, None],
        "summer_false_alarm_rate_mean": float(np.mean(fars)) if fars else None,
        "summer_false_alarm_rate_ci95": bootstrap_ci(fars) if fars else [None, None],
        "z": z,
        "note": "Spikes injected on real FluView ILI% baselines for controlled ground truth; not real outbreaks.",
    }


def headline_from(temporal: dict, external_geo: dict, stress: dict, z_conf: float) -> dict:
    conf = temporal["conformal_seasonal"]
    base = temporal["seasonal_residual_z3"]
    ewma = temporal["ewma"]
    return {
        "conformal_z": z_conf,
        "temporal_event_recall": conf["event_recall"]["mean"],
        "temporal_event_recall_ci95": conf["event_recall"]["ci95"],
        "temporal_summer_far": conf["summer_false_alarm_rate"]["mean"],
        "temporal_summer_far_ci95": conf["summer_false_alarm_rate"]["ci95"],
        "temporal_median_delay_weeks": conf["median_detection_delay_weeks"]["mean"],
        "temporal_forecast_gain": conf["forecast_gain"]["mean"],
        "vs_fixed_z3_summer_far": base["summer_false_alarm_rate"]["mean"],
        "vs_fixed_z3_recall": base["event_recall"]["mean"],
        "vs_ewma_summer_far": ewma["summer_false_alarm_rate"]["mean"],
        "vs_ewma_recall": ewma["event_recall"]["mean"],
        "external_geo_event_recall": external_geo["conformal_seasonal"]["event_recall"]["mean"],
        "external_geo_summer_far": external_geo["conformal_seasonal"]["summer_false_alarm_rate"]["mean"],
        "stress_recall": stress["outbreak_recall_mean"],
        "stress_far": stress["summer_false_alarm_rate_mean"],
    }


def make_figures(results: dict, series_csv: str, out_dir: str) -> list[str]:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    os.makedirs(out_dir, exist_ok=True)
    rows = load_weekly_csv(series_csv)
    series_map = series_by_region(rows, ["hhs3", "hhs7", "nat"])
    paths = []

    fig, axes = plt.subplots(3, 1, figsize=(10, 8), sharex=False)
    z = results["conformal_z_temporal_cal"]
    for ax, region in zip(axes, ["hhs3", "hhs7", "nat"]):
        s = series_map[region]
        elev = cdc_elevated_mask(s["ili_pct"], s["epiweeks"])
        alerts = detect_series(s["ili_pct"], "conformal_seasonal", z=z)
        x = np.arange(len(s["ili_pct"]))
        ax.plot(x, s["ili_pct"], color="#1f4e79", lw=1.0, label="ILI%")
        ymax = float(np.nanmax(s["ili_pct"])) * 1.05
        ax.fill_between(x, 0, ymax, where=elev, color="#f4c095", alpha=0.35, label="CDC-style elevated")
        ay = [a["t"] for a in alerts]
        ax.scatter(ay, s["ili_pct"][ay], s=12, c="#c0392b", label="EpiWatch alert", zorder=3)
        ax.set_ylabel("ILI% visits")
        ax.set_title(region.upper())
        ax.legend(loc="upper right", fontsize=8)
    axes[-1].set_xlabel("Week index since 2010w40")
    fig.suptitle("FluView ILINet ILI% with conformal seasonal alerts", y=0.98)
    fig.tight_layout()
    p1 = os.path.join(out_dir, "fig1_series_alerts.png")
    fig.savefig(p1, dpi=160)
    plt.close(fig)
    paths.append(p1)

    temporal = results["protocols"]["temporal_heldout_seasons_2015_2018_all_hhs"]
    names = list(temporal.keys())
    recalls = [temporal[n]["event_recall"]["mean"] for n in names]
    fars = [temporal[n]["summer_false_alarm_rate"]["mean"] for n in names]
    fig, ax = plt.subplots(figsize=(8, 4.5))
    x = np.arange(len(names))
    w = 0.35
    ax.bar(x - w / 2, recalls, w, label="Event recall", color="#1f4e79")
    ax.bar(x + w / 2, fars, w, label="Summer FAR", color="#c0392b")
    ax.set_xticks(x)
    ax.set_xticklabels(names, rotation=20, ha="right")
    ax.set_ylim(0, 1.05)
    ax.set_ylabel("Rate")
    ax.set_title("Temporal held-out (seasons 2015–2018): recall vs summer FAR")
    ax.legend()
    fig.tight_layout()
    p2 = os.path.join(out_dir, "fig2_method_comparison.png")
    fig.savefig(p2, dpi=160)
    plt.close(fig)
    paths.append(p2)

    ext = results["protocols"]["external_geography_hhs6_10"]["conformal_seasonal"]["per_region"]
    regs = sorted(ext)
    fig, ax = plt.subplots(figsize=(8, 4.5))
    ax.bar(regs, [ext[r]["event_recall"] for r in regs], color="#2e7d4f", label="Recall")
    ax.plot(regs, [ext[r]["summer_false_alarm_rate"] for r in regs], "o-", color="#c0392b", label="Summer FAR")
    ax.set_ylim(0, 1.05)
    ax.set_title("External geography (HHS 6–10): conformal seasonal detector")
    ax.legend()
    fig.tight_layout()
    p3 = os.path.join(out_dir, "fig3_external_geography.png")
    fig.savefig(p3, dpi=160)
    plt.close(fig)
    paths.append(p3)

    return paths


def write_results(results: dict, path: str = "docs/results.json") -> None:
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)

    def _clean(obj):
        if isinstance(obj, float):
            if math.isnan(obj) or math.isinf(obj):
                return None
            return obj
        if isinstance(obj, dict):
            return {k: _clean(v) for k, v in obj.items()}
        if isinstance(obj, list):
            return [_clean(v) for v in obj]
        if isinstance(obj, (np.floating,)):
            return _clean(float(obj))
        if isinstance(obj, (np.integer,)):
            return int(obj)
        return obj

    with open(path, "w", encoding="utf-8") as f:
        json.dump(_clean(results), f, indent=2)

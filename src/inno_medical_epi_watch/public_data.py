"""Download and cache CDC FluView ILINet series via Delphi Epidata (public domain)."""
from __future__ import annotations

import hashlib
import json
import os
import time
import urllib.error
import urllib.parse
import urllib.request
from typing import Iterable

DELPHI_FLUVIEW = "https://api.delphi.cmu.edu/epidata/fluview/"
SOURCE_NAME = "CDC FluView ILINet (via Delphi Epidata API)"
SOURCE_URL = "https://api.delphi.cmu.edu/epidata/fluview/"
LICENCE = "U.S. Government public domain / CDC FluView outpatient ILI surveillance; redistributed by Delphi Epidata"
DEFAULT_REGIONS = tuple(f"hhs{i}" for i in range(1, 11)) + ("nat",)
# Pre-COVID seasons for stable seasonality: 2010w40 through 2019w39
DEFAULT_EPIWEEK_START = 201040
DEFAULT_EPIWEEK_END = 201939


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _get_json(url: str, retries: int = 4, pause: float = 2.0) -> dict:
    last = None
    for i in range(retries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "inno-medical-epi-watch/0.5"})
            with urllib.request.urlopen(req, timeout=120) as resp:
                return json.loads(resp.read().decode("utf-8"))
        except (urllib.error.URLError, TimeoutError, json.JSONDecodeError) as exc:
            last = exc
            time.sleep(pause * (2 ** i))
    raise RuntimeError(f"Failed to fetch {url}: {last}")


def fetch_fluview(regions: Iterable[str], epiweek_start: int, epiweek_end: int) -> list[dict]:
    regions = list(regions)
    # Delphi accepts comma-separated regions and epiweek ranges.
    qs = urllib.parse.urlencode(
        {
            "regions": ",".join(regions),
            "epiweeks": f"{epiweek_start}-{epiweek_end}",
        }
    )
    payload = _get_json(f"{DELPHI_FLUVIEW}?{qs}")
    if payload.get("result") != 1:
        raise RuntimeError(f"Delphi FluView error: {payload.get('message')} (result={payload.get('result')})")
    rows = payload.get("epidata") or []
    if not rows:
        raise RuntimeError("Delphi FluView returned zero rows")
    return rows


def rows_to_series_table(rows: list[dict]) -> list[dict]:
    """Keep one observation per (region, epiweek): prefer smallest lag / latest issue."""
    best: dict[tuple[str, int], dict] = {}
    for r in rows:
        key = (str(r["region"]), int(r["epiweek"]))
        cand = {
            "region": key[0],
            "epiweek": key[1],
            "num_ili": int(r["num_ili"]) if r.get("num_ili") is not None else None,
            "num_patients": int(r["num_patients"]) if r.get("num_patients") is not None else None,
            "ili_pct": float(r["ili"]) if r.get("ili") is not None else None,
            "wili_pct": float(r["wili"]) if r.get("wili") is not None else None,
            "num_providers": int(r["num_providers"]) if r.get("num_providers") is not None else None,
            "issue": int(r["issue"]) if r.get("issue") is not None else None,
            "lag": int(r["lag"]) if r.get("lag") is not None else None,
        }
        if cand["num_ili"] is None:
            continue
        prev = best.get(key)
        if prev is None:
            best[key] = cand
            continue
        # Prefer smaller lag; tie-break on higher issue.
        prev_lag = prev["lag"] if prev["lag"] is not None else 10**9
        cand_lag = cand["lag"] if cand["lag"] is not None else 10**9
        if cand_lag < prev_lag or (cand_lag == prev_lag and (cand["issue"] or 0) > (prev["issue"] or 0)):
            best[key] = cand
    return [best[k] for k in sorted(best)]


def write_csv(rows: list[dict], path: str) -> None:
    import csv

    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    fields = [
        "region",
        "epiweek",
        "num_ili",
        "num_patients",
        "ili_pct",
        "wili_pct",
        "num_providers",
        "issue",
        "lag",
    ]
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        for r in rows:
            w.writerow({k: r.get(k) for k in fields})


def download_public(
    out_dir: str = "data/public",
    regions: Iterable[str] = DEFAULT_REGIONS,
    epiweek_start: int = DEFAULT_EPIWEEK_START,
    epiweek_end: int = DEFAULT_EPIWEEK_END,
) -> dict:
    os.makedirs(out_dir, exist_ok=True)
    raw_path = os.path.join(out_dir, "fluview_ilinet_raw.json")
    csv_path = os.path.join(out_dir, "fluview_ilinet_weekly.csv")
    manifest_path = os.path.join(out_dir, "DATA_MANIFEST.json")

    rows = fetch_fluview(regions, epiweek_start, epiweek_end)
    with open(raw_path, "w", encoding="utf-8") as f:
        json.dump({"source": SOURCE_URL, "n": len(rows), "epidata": rows}, f)
    table = rows_to_series_table(rows)
    write_csv(table, csv_path)

    downloaded_at = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    manifest = {
        "dataset": SOURCE_NAME,
        "source_url": SOURCE_URL,
        "portal": "https://gis.cdc.gov/grasp/fluview/fluportaldashboard.html",
        "licence": LICENCE,
        "regions": list(regions),
        "epiweek_start": epiweek_start,
        "epiweek_end": epiweek_end,
        "downloaded_at_utc": downloaded_at,
        "n_raw_rows": len(rows),
        "n_deduped_rows": len(table),
        "files": {
            "raw_json": {
                "path": raw_path,
                "sha256": sha256_file(raw_path),
                "bytes": os.path.getsize(raw_path),
            },
            "weekly_csv": {
                "path": csv_path,
                "sha256": sha256_file(csv_path),
                "bytes": os.path.getsize(csv_path),
            },
        },
        "notes": (
            "ILINet outpatient influenza-like illness counts and percentages by HHS region "
            "and national aggregate. Used for software validation of seasonal-baseline alerts; "
            "not clinical decision support and not hospital HAI surveillance."
        ),
    }
    with open(manifest_path, "w", encoding="utf-8") as f:
        json.dump(manifest, f, indent=2)
    return manifest


def load_weekly_csv(path: str = "data/public/fluview_ilinet_weekly.csv") -> list[dict]:
    import csv

    with open(path, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))

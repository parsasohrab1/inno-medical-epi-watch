import json
import os
import tempfile
import unittest

import numpy as np

from inno_medical_epi_watch import evaluate_public, public_data


class TestPublicEval(unittest.TestCase):
    def test_cdc_elevated_requires_run(self):
        ili = np.array([1.0] * 40 + [5.0, 5.2] + [1.0] * 10)
        # fabricate epiweeks spanning prior off-season history
        ews = []
        y, w = 2012, 22
        for _ in range(len(ili)):
            ews.append(y * 100 + w)
            w += 1
            if w > 52:
                w = 1
                y += 1
        ews = np.array(ews)
        # With almost no prior off-season history early on, later elevated pair should fire
        # after enough history: build a longer series.
        ili = np.concatenate([np.full(120, 1.0), np.array([1.0, 1.1, 4.5, 4.8, 1.0])])
        ews = []
        y, w = 2010, 22
        for _ in range(len(ili)):
            ews.append(y * 100 + w)
            w += 1
            if w > 52:
                w = 1
                y += 1
        mask = evaluate_public.cdc_elevated_mask(ili, np.array(ews))
        self.assertTrue(mask.sum() >= 2)

    def test_conformal_threshold_monotonic(self):
        # tiny synthetic map mimicking structure
        rng = np.random.default_rng(0)
        series_map = {}
        for i, region in enumerate(["hhs1", "hhs2"]):
            n = 260
            ews = []
            y, w = 2010, 40
            for _ in range(n):
                ews.append(y * 100 + w)
                w += 1
                if w > 52:
                    w = 1
                    y += 1
            counts = rng.poisson(30, n).astype(float)
            series_map[region] = {"epiweeks": np.array(ews), "counts": counts, "ili_pct": counts / 10.0}
        z = evaluate_public.conformal_threshold(series_map, ["hhs1", "hhs2"], max_season=2014, target_far=0.05)
        self.assertGreaterEqual(z, 2.0)
        self.assertLessEqual(z, 6.0)

    def test_rows_to_series_table_dedup(self):
        rows = [
            {"region": "nat", "epiweek": 201540, "num_ili": 10, "num_patients": 100, "ili": 1.0, "wili": 1.0,
             "num_providers": 1, "issue": 201540, "lag": 5},
            {"region": "nat", "epiweek": 201540, "num_ili": 11, "num_patients": 100, "ili": 1.1, "wili": 1.1,
             "num_providers": 1, "issue": 201541, "lag": 2},
        ]
        table = public_data.rows_to_series_table(rows)
        self.assertEqual(len(table), 1)
        self.assertEqual(table[0]["num_ili"], 11)

    def test_write_csv_roundtrip(self):
        rows = [
            {
                "region": "nat",
                "epiweek": 201540,
                "num_ili": 10,
                "num_patients": 100,
                "ili_pct": 1.0,
                "wili_pct": 1.0,
                "num_providers": 1,
                "issue": 201540,
                "lag": 5,
            }
        ]
        with tempfile.TemporaryDirectory() as d:
            path = os.path.join(d, "t.csv")
            public_data.write_csv(rows, path)
            loaded = public_data.load_weekly_csv(path)
            self.assertEqual(int(loaded[0]["num_ili"]), 10)


if __name__ == "__main__":
    unittest.main()

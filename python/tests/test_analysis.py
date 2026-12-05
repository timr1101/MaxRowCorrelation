"""Regression checks for pooling scalar measurements across simulation trials."""

from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np
import pandas as pd

from python import spin_analysis
from python.j1j2 import j1j2_utils
from python.mrc import mrc_utils


class RunStatisticsTests(unittest.TestCase):
    def test_unequal_trials_and_site_counts(self):
        with TemporaryDirectory() as tmp:
            directory = Path(tmp)
            np.save(directory / "8_1.25_10.npy", np.array([6, 6, np.nan], dtype=np.float32))
            np.save(directory / "8_1.25_2.npy", np.array([0, 2, 1], dtype=np.float32))
            np.save(directory / "16_0_1.npy", np.array([4], dtype=np.float32))
            raw = spin_analysis.load_run(directory)
            trials = spin_analysis.trial_stats(directory)

        self.assertEqual(raw["p"].tolist(), [2, 2, 2, 10, 10, 10, 1])
        self.assertEqual(raw["O"].dtype, np.float64)
        self.assertEqual(trials["count"].tolist(), [3, 2, 1])
        values = np.array([0, 2, 1, 6, 6])
        square = spin_analysis.pooled_stats(trials, dim=2)
        honeycomb = j1j2_utils.pooled_stats(trials)

        np.testing.assert_allclose(square["meanO"], [values.mean(), 4])
        np.testing.assert_allclose(square["dO"], [64 * values.var(), 0])
        np.testing.assert_allclose(honeycomb["dO"], 2 * square["dO"])
        pd.testing.assert_frame_equal(square, mrc_utils.compute_stats(raw, 2))
        pd.testing.assert_frame_equal(honeycomb, j1j2_utils.compute_stats(raw))

    def test_small_fluctuations_around_a_large_mean(self):
        with TemporaryDirectory() as tmp:
            directory = Path(tmp)
            np.save(directory / "4_1_0.npy", [1e8 + 1, 1e8 - 1])
            np.save(directory / "4_1_1.npy", [1e8])
            stats = spin_analysis.pooled_stats(spin_analysis.trial_stats(directory), dim=2)
            raw_stats = spin_analysis.compute_stats(spin_analysis.load_run(directory), dim=2)

        self.assertAlmostEqual(stats.at[0, "dO"], 16 * 2 / 3)
        pd.testing.assert_frame_equal(stats, raw_stats)

    def test_empty_and_missing_trials_contribute_no_samples(self):
        with TemporaryDirectory() as tmp:
            directory = Path(tmp)
            np.save(directory / "4_1_0.npy", [])
            np.save(directory / "4_1_1.npy", [3.0])
            np.save(directory / "4_2_0.npy", [np.nan])
            raw = spin_analysis.load_run(directory)
            stats = spin_analysis.pooled_stats(spin_analysis.trial_stats(directory), dim=2)

        np.testing.assert_allclose(raw["O"], [np.nan, 3.0, np.nan])
        np.testing.assert_allclose(stats["meanO"], [3.0, np.nan])
        np.testing.assert_allclose(stats["dO"], [0.0, np.nan])
        pd.testing.assert_frame_equal(stats, spin_analysis.compute_stats(raw, dim=2))

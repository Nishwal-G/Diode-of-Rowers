"""Replay both port directions with the included full-trajectory simulator."""
import sys
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

ROOT = Path(__file__).resolve().parents[1]


class TestDiodeTrajectory(unittest.TestCase):
    @unittest.skipUnless((ROOT / "src/rowers").exists(), "Use bash start.sh test to build the trajectory engine")
    def test_two_mobilities_both_ends(self):
        sys.path.insert(0, str(ROOT / "analysis"))
        try:
            from simulation import load_configuration, run_simulation
        finally:
            sys.path.pop(0)
        reference = load_configuration(ROOT / "templates/6beads_wall_heterogeneous.input")
        with TemporaryDirectory() as temp:
            for model in ("oseen", "blake"):
                for sender in (0, 5):
                    with self.subTest(model=model, sender=sender):
                        cfg = reference.updated(seed=93, mobility=model, total_time=5.5,
                                                signal_beads=[sender], temperature=0)
                        reader = run_simulation(cfg, ROOT / "src/rowers",
                                                Path(temp) / f"{model}_{sender}")
                        self.assertEqual(reader.num_beads, 6)
                        self.assertGreater(reader.time_series[-1], 5.25)
                        self.assertTrue(np.isfinite(reader.positions).all())

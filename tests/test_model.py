"""Fast regression checks for a fresh checkout, with no simulator or local output."""
import json
import unittest

import numpy as np

from slp_tx.circuit import deck
from slp_tx.model import (
    CFG, CONFIG_DIR, ROOT, carrier, check_config, events, short_pulse, words,
)

REFERENCE = ROOT / "docs" / "reference"
METRICS = json.loads((REFERENCE / "metrics.json").read_text())
NOMINAL = METRICS["settings"]


class ModelTests(unittest.TestCase):
    def test_configs(self):
        check_config(CFG)
        example = json.loads((CONFIG_DIR / "example.json").read_text())
        self.assertLessEqual(example.keys(), CFG.keys())
        check_config({**CFG, **example})
        with self.assertRaises(ValueError):
            check_config({**CFG, "width_ui": 3})

    def test_serialized_frame(self):
        for width, mask in [(2, 0x18), (4, 0x3C), (6, 0x7E), (8, 0xFF)]:
            with self.subTest(width=width):
                a, b = words(NOMINAL, width)
                self.assertEqual((len(a), len(b)), (3968, 3968))
                self.assertFalse(np.any(a & b))
                self.assertEqual(set(np.unique(a)), {0, mask})
                self.assertEqual(set(np.unique(b)), {0, mask})
                pulses = events(a, b)
                self.assertEqual(pulses[0], (388, width, -1))
                self.assertEqual(len(pulses), 512)
                self.assertEqual(sum(p[2] == 1 for p in pulses), 320)

    def test_reference_netlist(self):
        a, b = words(NOMINAL, 4)
        actual = deck(NOMINAL, a, b, kind="ring")
        self.assertEqual(actual, (REFERENCE / "ring_4.cir").read_text())

    def test_analytic_bandwidth(self):
        self.assertEqual(carrier(NOMINAL), 7_987_200_000)
        for case in METRICS["math"]:
            width = case["width_ui"]
            with self.subTest(width=width):
                actual = short_pulse({**NOMINAL, "width_ui": width})[0]
                self.assertAlmostEqual(actual["bw_mhz"], case["bw_mhz"], delta=0.05)
                self.assertAlmostEqual(actual["rho"], case["rho"], delta=0.0001)
                self.assertEqual(actual["mask_ok"], case["mask_ok"])


if __name__ == "__main__":
    unittest.main()

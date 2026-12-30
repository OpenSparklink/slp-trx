"""Independent offline regression tests. Run from a clean checkout with NumPy."""

import tempfile
import unittest
from dataclasses import replace
from pathlib import Path

import numpy as np

from slp_trx import Frame, config, transmit
from slp_trx.analog import loop_deck
from slp_trx.experiment import scan, scenario
from slp_trx.files import load_iq, write_iq
from slp_trx.frame import CODES, SPREADS, C
from slp_trx.measure import (
    array_measurement,
    doppler,
    exchange,
    pair_angle,
    time_of_flight,
)
from slp_trx.radio import propagate
from slp_trx.receiver import receive
from slp_trx.stitch import stitch
from slp_tx.model import CFG, ROOT, words


class WaveformTests(unittest.TestCase):
    def test_codebook(self):
        self.assertEqual(set(CODES), set(map(str, SPREADS)))
        count = 0
        for k, spreads in SPREADS.items():
            seq = CODES[str(k)]
            self.assertEqual(len(seq), 16)
            self.assertEqual(len(set(seq)), 16)
            for i, word in enumerate(seq):
                self.assertEqual(len(word), k)
                self.assertLessEqual(set(word), set("0+-"))
                for spread in spreads:
                    p = Frame(k=k, spread=spread, code=i)
                    self.assertEqual(len(p.symbol()), k * spread * p.sps)
                    count += 1
        self.assertEqual(count, 128)

    def test_legacy_words(self):
        for width in (2, 4, 6, 8):
            np.testing.assert_array_equal(Frame(width=width).lanes(), words(CFG, width))

    def test_segments_and_gaps(self):
        p = Frame(segments=2, shift=3, gap=12)
        a, b = [x.view("u1").reshape(p.ns, -1) for x in p.lanes()]
        self.assertFalse(np.any(a & b))
        self.assertFalse(np.any((a | b)[32:44]))
        self.assertEqual(p.ns, 60)
        np.testing.assert_equal(a[16], np.roll(a[0], 3 * p.spread))
        np.testing.assert_equal(b[44], np.roll(b[0], 3 * p.spread))
        z = transmit(p)[0]
        self.assertFalse(np.any(z[32 * p.m + 20 : 44 * p.m - 20]))

    def test_invalid(self):
        for change in [
            dict(k=32),
            dict(width=7),
            dict(sync=0, segments=0),
            dict(band=1300),
            dict(channel=102),
            dict(code=16),
            dict(gap=-1),
            dict(shift=31),
        ]:
            with self.assertRaises(ValueError):
                Frame(**change)
        with self.assertRaises(ValueError):
            transmit(Frame(k=133, spread=16, segments=32, gap=1000))
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "bad.json"
            path.write_text('{"rx":{"misspelled":5}}')
            with self.assertRaises(ValueError):
                config(path)

    def test_analog_fixture(self):
        ref = ROOT / "docs/reference/trx_2ps.cir"
        self.assertEqual(loop_deck(step_ps=2), ref.read_text())
        full = loop_deck(full=True)
        self.assertIn(".save v(rxi) v(rxq)", full)
        self.assertIn("Bmixq", full)
        self.assertNotIn("wrdata nodes.dat", full)


class ReceiverTests(unittest.TestCase):
    def setUp(self):
        self.c = config()
        self.p = Frame()
        self.tx = transmit(self.p)

    def test_cfo_and_timing(self):
        self.c["channel"].update(guard=15128, sfo_ppm=-27, cfo_hz=-277000)
        _, r, _, ev = scenario(self.p, self.tx, self.c)
        self.assertTrue(r.locked, r.status)
        self.assertLess(abs(ev["error_cm"]), 6)
        self.assertLess(abs(ev["sfo_error_ppm"]), 3)
        self.assertLess(abs(ev["cfo_error_hz"]), 400)
        m = r.metrics
        self.assertEqual((m["pulse_count"], m["sign_errors"]), (512, 0))
        self.assertAlmostEqual(
            m["first_cts_sample"] - m["frame_sample"], self.p.sync * m["symbol_samples"]
        )
        self.assertEqual(r.arrays["tracks"].shape, (32, 5))
        self.assertGreater(len(r.arrays["csi"]), 100)

    def test_first_and_strongest(self):
        self.c["channel"]["echoes"] = [[8, 5, 40]]
        _, r, _, ev = scenario(self.p, self.tx, self.c)
        self.assertTrue(r.locked)
        self.assertAlmostEqual(r.metrics["first_to_peak_ns"], 8, delta=0.15)
        self.assertLess(abs(ev["error_cm"]), 6)

    def test_reject_invalid_frames(self):
        p = self.p
        rx = self.c["rx"]
        self.assertEqual(receive(self.tx[0][: p.n // 2], p, rx).status, "truncated")
        self.assertFalse(receive(np.zeros(p.n, complex), p, rx).locked)
        self.assertFalse(receive(self.tx[0], replace(p, code=1), rx).locked)
        noise, _ = propagate(self.tx[0], p, self.c["channel"], self.c["radio"], noise_only=True)
        self.assertFalse(receive(noise, p, rx).locked)
        missing = self.tx[0].copy()
        missing[p.sync * p.m :] = 0
        self.assertFalse(receive(missing, p, rx).locked)

    def test_sync_or_cts_only(self):
        for p in [Frame(segments=0), Frame(sync=0, shift=4), Frame(channel=125)]:
            r = receive(transmit(p)[0], p, self.c["rx"])
            self.assertTrue(r.locked, r.status)
            self.assertEqual(r.metrics["first_cts_sample"] is None, not p.segments)
            self.assertEqual(r.metrics["sign_errors"], 0)

    def test_wide_and_long_gaps(self):
        w = config(ROOT / "configs/trx-wide.json")
        a = Frame(**w["frame"])
        b = Frame(k=133, spread=16, segments=2, shift=7, gap=125)
        self.c["channel"].update(sfo_ppm=32)
        for p, c in [(a, w), (b, self.c)]:
            _, r, _, ev = scenario(p, transmit(p), c)
            self.assertTrue(r.locked, r.status)
            self.assertLess(abs(ev["error_cm"]), 10)
            self.assertLess(abs(ev["cfo_error_hz"]), 500)
            self.assertEqual(r.metrics["accepted_symbols"], 48)

    def test_adc(self):
        _, stats = propagate(
            self.tx[0], self.p, self.c["channel"], {**self.c["radio"], "vga_db": 108}
        )
        self.assertGreater(stats["clipped_pct"], 0)
        adc, stats = propagate(
            self.tx[0], self.p, {**self.c["channel"], "snr_db": None}, self.c["radio"]
        )
        self.assertTrue(np.isfinite(stats["snr_db"]))
        self.assertLessEqual(np.max(abs(adc.real)), self.c["radio"]["fullscale_v"])

    def test_files_and_multiple_frames(self):
        p = self.p
        v = self.tx[0]
        with tempfile.TemporaryDirectory() as tmp:
            stem = Path(tmp) / "tx"
            for fmt in ["npz", "cf32", "ci16", "sigmf"]:
                write_iq(stem, v, p.fs, p.fc, fmt)
                ext = ".sigmf-meta" if fmt == "sigmf" else "." + fmt
                iq = load_iq(stem.with_suffix(ext), p, p.fs if fmt == "cf32" else None)
                np.testing.assert_allclose(iq, v, atol=1e-6)
                self.assertTrue(receive(iq, p, self.c["rx"]).locked)
            with self.assertRaises(ValueError):
                load_iq(stem.with_suffix(".npz"), replace(p, channel=59))
            with self.assertRaises(ValueError):
                load_iq(stem.with_suffix(".cf32"), p)
            np.save(stem, np.c_[v.real, v.imag])
            np.testing.assert_allclose(load_iq(stem.with_suffix(".npy"), p, p.fs), v)
        capture = np.r_[np.zeros(5411), v, np.zeros(4203), v, np.zeros(94)]
        rows = scan(capture, p, self.c["rx"])
        np.testing.assert_allclose([r["frame_sample"] for r in rows], [5411, 73102], atol=0.05)


class MeasurementTests(unittest.TestCase):
    def test_timestamp_math(self):
        d = 11.75
        t = d / C
        a, b = 240e-6, 180e-6
        stamps = dict(
            a_tx1=1.0,
            b_rx1=4.0 + t,
            b_tx2=4.0 + t + b,
            a_rx2=1.0 + 2 * t + b,
            a_tx3=1.0 + 2 * t + b + a,
            b_rx3=4.0 + 3 * t + b + a,
        )
        res = time_of_flight(stamps)
        for key in ["two_m", "three_m"]:
            self.assertAlmostEqual(res[key], d, delta=0.00001)
        with self.assertRaises(ValueError):
            time_of_flight({**stamps, "a_rx2": 0})

    def test_three_independent_links(self):
        p = Frame()
        r = exchange(p, transmit(p), config())
        self.assertEqual(r["status"], "locked")
        self.assertEqual(len(r["legs"]), 3)
        self.assertGreater(abs(r["two_m"] - 8.4), 0.4)
        self.assertAlmostEqual(r["two_corrected_m"], 8.4, delta=0.03)
        self.assertAlmostEqual(r["three_m"], 8.4, delta=0.03)

    def test_external_pair(self):
        p = Frame()
        x = transmit(p)[0]
        r = receive(x, p, config()["rx"])
        m = pair_angle(p, [x, x * 1j], r, 0.5)
        self.assertAlmostEqual(m["angle_deg"], 60, delta=0.01)
        self.assertEqual(pair_angle(p, [x, x * 0], r, 0.5)["status"], "incoherent")
        with self.assertRaises(ValueError):
            pair_angle(p, [x, x[1:]], r, 0.5)

    def test_sensing(self):
        c = config()
        p = Frame()
        source = transmit(p)
        aoa = array_measurement(p, source, c)
        self.assertAlmostEqual(aoa["angle_deg"], 61, delta=1.0)
        c["sensing"].update(events=8, echo_doppler_hz=-1000)
        info, rd = doppler(p, source, c)
        self.assertEqual(info["doppler_hz"], -1000)
        self.assertAlmostEqual(info["delay_ns"], 6.85, delta=0.3)
        self.assertEqual(rd["slow_iq"].shape[0], 8)

    def test_stitching(self):
        info, d = stitch(Frame(), config())
        self.assertEqual(info["status"], "ok")
        self.assertAlmostEqual(info["span_mhz"], 1623.2)
        for ch in info["channels"]:
            self.assertEqual(len(d[f"ch{ch}_hz"]), len(d[f"ch{ch}_csi"]))
        for dt in (0.0, 6.85, 17.65):
            times = d["delay_ns"]
            keep = abs(times - dt) < 1.0
            self.assertAlmostEqual(times[keep][np.argmax(abs(d["cir"][keep]))], dt, delta=0.14)

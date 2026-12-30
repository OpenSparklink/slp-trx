"""Read-only consistency checks for replayable captures and the offline summary."""

import csv
import json
from pathlib import Path

import numpy as np

from .analog import loop_deck
from .files import load_iq
from .frame import SPREADS, Frame, config
from .measure import time_of_flight
from .receiver import receive


def verify_matrix(folder):
    stats = json.loads((folder / "matrix.json").read_text())
    with (folder / "profiles.csv").open() as f:
        rows = list(csv.DictReader(f))
    expected = {(k, s, i) for k, ls in SPREADS.items() for s in ls for i in range(16)}
    actual = {(int(r["k"]), int(r["spread"]), int(r["code"])) for r in rows}
    if (
        expected != actual
        or len(rows) != len(expected)
        or stats != dict(total=len(rows), passed=len(rows))
        or not all(
            r["passed"] == "True"
            and r["status"] == "locked"
            and int(r["sign_errors"]) == 0
            and abs(float(r["error_cm"])) <= 30
            for r in rows
        )
    ):
        raise ValueError("Profile matrix incomplete or outside acceptance limits")


def verify_rtl(folder, p, info):
    with np.load(folder / "fixed_point.npz", allow_pickle=False) as z:
        i, q, energy = z["i"], z["q"], z["power"]
        a, b = p.lanes()
        if (
            info["mismatches"]
            or info["tx_words"] != len(a)
            or info["rx_lags"] != len(i)
            or not np.array_equal(z["tx_a"], a)
            or not np.array_equal(z["tx_b"], b)
            or not np.array_equal(energy, i * i + q * q)
            or info["peak_lag"] != energy.argmax()
            or info["peak_power"] != energy.max()
        ):
            raise ValueError("RTL data mismatch")
        samples = np.loadtxt(
            folder / "adc.txt", dtype=np.int64, converters={0: lambda v: int(v, 16)}
        )
        code = p.codeword(not p.sync)
        stride = p.spread * p.sps
        for arr, values in [(samples >> 16, i), (samples, q)]:
            data = arr.astype(np.int16).astype(np.int64)
            ref = sum(
                int(sign) * data[j * stride : j * stride + len(i)]
                for j, sign in enumerate(code)
                if sign
            )
            if not np.array_equal(ref, values):
                raise ValueError("RTL stream mismatch")


def verify_analog(folder, a):
    if a != json.loads((folder / "bench.json").read_text()):
        raise ValueError("Analog results inconsistent")
    for step in (1, 2):
        if not a[str(step)]["polarity_ok"] or (
            folder / f"short_{step}ps/trx.cir"
        ).read_text() != loop_deck(step_ps=step):
            raise ValueError("Analog pulse check failed")
    if "frame" in a:
        p = Frame()
        adc = load_iq(folder / "full/adc.npz", p)
        rx = receive(adc, p, config()["rx"])
        ref = a["frame"]
        if (
            not rx.locked
            or ref["status"] != "locked"
            or len(adc) != p.n
            or abs(rx.metrics["cfo_hz"] - ref["cfo_hz"]) > 0.5
            or rx.metrics["sign_errors"] != ref["sign_errors"]
            or (folder / "full/trx.cir").read_text() != loop_deck(True)
        ):
            raise ValueError("Wired analog frame replay mismatch")


def check(folder):
    folder = Path(folder)
    if (folder / "matrix.json").is_file() and not (folder / "summary.json").exists():
        verify_matrix(folder)
        print("PASS", folder)
        return
    d = json.loads((folder / "summary.json").read_text())
    p = Frame(**d["frame"])
    r = d.get("rx")
    if r:
        rec = json.loads((folder / "rx.json").read_text())
        if r != rec or rec["status"] != "locked":
            raise ValueError("Reception not locked or files inconsistent")
        pulses = np.loadtxt(folder / "pulses.csv", delimiter=",", skiprows=1)
        cir = np.loadtxt(folder / "cir.csv", delimiter=",", skiprows=1)
        csi = np.loadtxt(folder / "csi.csv", delimiter=",", skiprows=1)
        tracks = np.loadtxt(folder / "symbols.csv", delimiter=",", skiprows=1)
        if (
            pulses.shape != (r["pulse_count"], 6)
            or int(pulses[:, 5].sum()) != r["sign_errors"]
            or not np.all(np.diff(cir[:, 0]) > 0)
            or not np.all(np.diff(csi[:, 0]) > 0)
            or tracks.shape != (r["active_symbols"], 5)
        ):
            raise ValueError("Inconsistent CIR, CSI, symbols or pulse records")
        if "evaluation" in d:
            adc = load_iq(folder / "adc.npz", p)
            replay = receive(adc, p, d["thresholds"])
            if (
                not replay.locked
                or abs(replay.metrics["frame_sample"] - r["frame_sample"]) > 0.03
                or abs(replay.metrics["cfo_hz"] - r["cfo_hz"]) > 0.5
                or replay.metrics["sign_errors"] != r["sign_errors"]
            ):
                raise ValueError("ADC replay mismatch")
    if "ranging" in d:
        t = d["ranging"]
        if t["status"] != "locked" or t != json.loads((folder / "timestamps.json").read_text()):
            raise ValueError("Ranging failed")
        estimate = time_of_flight(t["timestamps_s"], 1 + t["legs"][1]["cfo_hz"] / p.fc)
        if any(not np.isclose(v, t[k], rtol=1e-9) for k, v in estimate.items()):
            raise ValueError("Time-of-flight mismatch")
    if "stitch" in d:
        if d["stitch"]["status"] != "ok":
            raise ValueError("Stitching failed")
        with np.load(folder / "stitch.npz", allow_pickle=False) as z:
            if sum(z["active"]) != d["stitch"]["occupied_bins"] or any(
                len(z[f"ch{x}_hz"]) != len(z[f"ch{x}_csi"]) for x in d["stitch"]["channels"]
            ):
                raise ValueError("Stitched CSI mismatch")
    if d.get("aoa", {}).get("status", "locked") != "locked":
        raise ValueError("Array capture failed")
    if "doppler" in d and d["doppler"]["status"] != "no_echo":
        if d["doppler"]["status"] != "ok":
            raise ValueError("Doppler measurement failed")
        with np.load(folder / "delay_doppler.npz", allow_pickle=False) as z:
            db = z["db"]
            k, j = np.unravel_index(np.argmax(db), db.shape)
            if (
                z["freq_hz"][k] != d["doppler"]["doppler_hz"]
                or z["delay_ns"][j] != d["doppler"]["delay_ns"]
            ):
                raise ValueError("Doppler peak mismatch")
    if "rtl" in d:
        verify_rtl(folder / "rtl", p, d["rtl"])
    if "analog" in d:
        verify_analog(folder / "analog", d["analog"])
    page = (folder / "index.html").read_text()
    tag = '<script id="data" type="application/json">'
    if (
        tag not in page
        or json.loads(page.split(tag, 1)[1].split("</script>", 1)[0])["summary"] != d
    ):
        raise ValueError("Offline report does not match the current run")
    print("PASS", folder)

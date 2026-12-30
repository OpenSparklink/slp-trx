"""OpenSparkLink SLP TRX lab. Local files only. No radio device is opened."""

import argparse
import json
from pathlib import Path

import numpy as np

from slp_tx.model import ROOT

from .analog import simulate
from .experiment import profile_matrix, scan, scenario, sweep
from .files import csv_rows, load_iq, record_rx, save_json, write_iq
from .frame import Frame, config, transmit
from .measure import array_measurement, doppler, exchange, pair_angle, time_of_flight
from .receiver import receive
from .report import build
from .rtl import check_rtl
from .stitch import stitch
from .verify import check


def arguments():
    ap = argparse.ArgumentParser(prog="./run.sh trx", description=__doc__)
    ap.add_argument(
        "action",
        nargs="?",
        default="demo",
        choices=[
            "demo",
            "all",
            "tx",
            "rx",
            "range",
            "sense",
            "stitch",
            "rtl",
            "analog",
            "sweep",
            "matrix",
            "check",
        ],
    )
    ap.add_argument("--config", type=Path, help="Partial override of configs/trx.json")
    ap.add_argument("--source", choices=["kaiser", "gtx", "ring", "macro"], default="kaiser")
    ap.add_argument(
        "--results", type=Path, help="Reference TX results containing the SPICE IQ files"
    )
    ap.add_argument("--out", type=Path, help="Defaults to runs/<action>")
    ap.add_argument("--input", type=Path, help="RX only: .npz, .npy, .cf32, .ci16 or SigMF")
    ap.add_argument(
        "--second", type=Path, help="RX only: second sample-aligned, calibrated antenna stream"
    )
    ap.add_argument(
        "--timestamps",
        type=Path,
        help="Range only: estimate distance from 4/6 recorded timestamps in seconds",
    )
    ap.add_argument("--rate", type=float, help="Input complex sample rate in Hz")
    ap.add_argument(
        "--format", choices=["npz", "cf32", "ci16", "sigmf"], default="npz", help="Waveform export"
    )
    ap.add_argument("--scan", action="store_true", help="RX only: frames separated by quiet gaps")
    ap.add_argument("--trials", type=int, default=8, help="Independent trials per SNR")
    ap.add_argument(
        "--full", action="store_true", help="Also run the complete ngspice wired frame (analog/all)"
    )
    ap.add_argument(
        "--compare",
        action="store_true",
        help="Compare all four TX sources; requires TX reference IQ",
    )
    args = ap.parse_args()
    if args.second and (args.action != "rx" or args.scan):
        ap.error("--second applies to single-frame RX")
    if args.timestamps and args.action != "range":
        ap.error("--timestamps applies to range")
    if args.action == "rx" and not args.input:
        ap.error("rx requires --input")
    if args.action != "rx" and (args.input or args.scan or args.rate):
        ap.error("--input, --rate and --scan are RX-only options")
    if args.full and args.action not in ("analog", "all"):
        ap.error("--full applies to the analog or all command")
    if args.compare and args.action not in ("demo", "all"):
        ap.error("--compare applies to the demo or all command")
    if args.action == "analog" and (args.config or args.source != "kaiser"):
        ap.error("The analog command uses the fixed nominal 4 UI wired fixture")
    return args


def analog_run(folder, full):
    results = {}
    for step in [2, 1]:
        results[str(step)] = simulate(folder / f"short_{step}ps", False, step)
    if full:
        print("Running full TX + RX ngspice bench, allow several minutes", flush=True)
        results["frame"] = simulate(folder / "full", True)
    save_json(folder / "bench.json", results)
    return results


def run(args):
    action = args.action
    out = (args.out or ROOT / "runs" / ("demo" if action == "check" else action)).resolve()
    if action == "check":
        return check(out)
    c = config(args.config)
    p = Frame(**c["frame"])
    out.mkdir(parents=True, exist_ok=True)
    summary = dict(
        action=action,
        source="external" if action == "rx" else args.source,
        frame=c["frame"],
        fs_hz=p.fs,
        fc_hz=p.fc,
        thresholds=c["rx"],
        duration_us=p.duration * 1e6,
    )
    if args.timestamps:
        t = json.loads(args.timestamps.read_text())
        if not isinstance(t, dict):
            raise ValueError("Expected timestamp object")
        ratio = t.get("b_over_a", 1.0)
        if "legs" in t and len(t["legs"]) >= 2 and "b_over_a" not in t:
            ratio = 1 + t["legs"][1]["cfo_hz"] / p.fc
        sol = time_of_flight(t.get("timestamps_s", t), ratio)
        save_json(out / "distance.json", dict(b_over_a=ratio, **sol))
        print(sol, out / "distance.json")
        return 0
    if action != "rx":
        save_json(out / "settings.json", c)
    plot = {}
    if action == "matrix":
        rows = profile_matrix(c)
        csv_rows(out / "profiles.csv", rows)
        passing = sum(x["passed"] for x in rows)
        save_json(out / "matrix.json", dict(passed=passing, total=len(rows)))
        print(f"{passing} / {len(rows)} profiles passed. {out}/profiles.csv")
        return 0 if passing == len(rows) else 2
    if action == "analog":
        summary["source"] = "wired"
        summary["analog"] = analog_run(out / "analog", args.full)
    elif action == "rx":
        y = load_iq(args.input, p, args.rate)
        if args.scan:
            frames = scan(y, p, c["rx"])
            save_json(out / "frames.json", frames)
            print(f"{len(frames)} frames saved in {out}/frames.json")
            return
        r = receive(y, p, c["rx"])
        record_rx(out, r)
        summary["rx"] = dict(status=r.status, **r.metrics)
        plot.update(signal=y, rx=r)
        if args.second:
            z = load_iq(args.second, p, args.rate)
            summary["aoa"] = pair_angle(p, [y, z], r, c["sensing"]["spacing_wavelength"])
    else:
        tx = transmit(p, args.source, args.results)
        if action in ("tx", "all", "demo"):
            a, b = p.lanes()
            np.savez_compressed(out / "gtx_words.npz", a=a, b=b, bit_rate=3993600000.0)
            write_iq(out / "tx", tx[0], p.fs, p.fc, args.format)
            summary["tx"] = dict(samples=len(tx[0]), words=len(a), tx_delay_ns=tx[2] * 1e9)
        if action == "tx":
            plot["signal"] = tx[0]
        if action in ("all", "demo", "rtl"):
            y, r, radio, ev = scenario(p, tx, c)
            write_iq(out / "adc", y, p.fs, p.fc)
            record_rx(out, r)
            plot.update(signal=y, rx=r)
            summary.update(
                rx=dict(status=r.status, **r.metrics),
                adc=radio,
                evaluation=ev,
                channel=c["channel"],
            )
            print("RX", r.status, "CFO", r.metrics.get("cfo_hz"), "Hz", flush=True)
            if args.compare:
                summary["sources"] = {}
                for name in ("kaiser", "gtx", "ring", "macro"):
                    other = transmit(p, name, args.results)
                    _, z, _, m = scenario(p, other, c)
                    summary["sources"][name] = dict(**m, score=z.metrics.get("score"))
        if action in ("demo", "all", "range"):
            summary["ranging"] = exchange(p, tx, c)
            summary["target_m"] = c["channel"]["range_m"]
            save_json(out / "timestamps.json", summary["ranging"])
        if action in ("demo", "all", "sense"):
            summary["aoa"] = array_measurement(p, tx, c)
            summary["sense_truth"] = c["sensing"]
            info, rd = doppler(p, tx, c)
            summary["doppler"] = info
            if rd:
                np.savez_compressed(out / "delay_doppler.npz", **rd)
                plot["rd"] = rd
        if action in ("stitch", "all"):
            # Fixed-frequency recordings cannot be shifted to simulate RF hopping.
            mode = (
                args.source if action == "stitch" or args.source in ("gtx", "kaiser") else "kaiser"
            )
            summary["stitch"], multi = stitch(p, c, mode)
            if multi:
                np.savez_compressed(out / "stitch.npz", **multi)
                plot["multi"] = multi
        if action in ("all", "sweep"):
            print("Checking noise-only and signal captures across nine SNRs", flush=True)
            rows = sweep(p, tx, c, args.trials)
            summary["sweep"] = rows
            csv_rows(out / "sweep.csv", rows)
        if action in ("all", "rtl"):
            print("Compiling TX and RX with Verilator", flush=True)
            summary["rtl"] = check_rtl(y, p, out / "rtl")
        if action == "all":
            summary["analog"] = analog_run(out / "analog", args.full)
    save_json(out / "summary.json", summary)
    build(out, summary, **plot)
    print("Report:", out / "index.html")
    if "rx" in summary and summary["rx"]["status"] != "locked":
        print("RX:", summary["rx"]["status"])
        return 2
    if any(
        summary[k]["status"] not in ("locked", "ok", "no_echo")
        for k in ("ranging", "aoa", "doppler", "stitch")
        if k in summary
    ):
        return 2
    if "analog" in summary:
        a = summary["analog"]
        if (
            not all(a[s]["polarity_ok"] for s in ("1", "2"))
            or a.get("frame", {}).get("status", "locked") != "locked"
        ):
            return 2
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(run(arguments()))
    except (ValueError, OSError, RuntimeError) as exc:
        raise SystemExit(str(exc))

"""Generate the offline transceiver report from measured data."""

import json
from pathlib import Path

import numpy as np

from .files import serial


def build(out, summary, signal=None, rx=None, rd=None, multi=None):
    data = {"summary": summary}
    if signal is not None:
        # Retain full sample resolution around the first active symbol.
        m = summary["frame"]["k"] * summary["frame"]["spread"] * summary["frame"]["sps"]
        start = max(0, round(rx.metrics["frame_sample"])) if rx and rx.locked else 0
        z = signal[start : start + m]
        data["signal"] = np.stack([z.real, z.imag]).round(7)
    if rx and rx.locked:
        v = rx.arrays
        data["tracks"] = v["tracks"].round(6)
        data["cir"] = np.column_stack([v["lag_ns"], v["cir"].real, v["cir"].imag]).round(8)
        data["pulses"] = v["pulses"][:5000].round(5)
    if rd:
        data["rangeDoppler"] = {k: rd[k].round(4) for k in ("freq_hz", "delay_ns", "db")}
    if multi:
        data["multi"] = np.column_stack(
            [multi["delay_ns"], 20 * np.log10(np.maximum(abs(multi["cir"]), 1e-5))]
        ).round(5)
    if "analog" in summary:
        path = out / "analog/short_1ps/nodes.csv"
        z = np.loadtxt(path, delimiter=",", skiprows=1)
        data["wired"] = z[::8][:, [0, 4, 5]].round(6)
    template = (Path(__file__).parent / "templates/report.html").read_text()
    body = json.dumps(
        data, default=serial, separators=(",", ":"), ensure_ascii=False, allow_nan=False
    ).replace("<", r"\u003c")
    (out / "index.html").write_text(template.replace("@@PAYLOAD@@", body))

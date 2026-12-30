"""Local IQ interchange, receiver evidence and JSON serialization."""

import csv
import json
from pathlib import Path

import numpy as np

from .frame import resample


def serial(x):
    if isinstance(x, np.generic):
        return x.item()
    if isinstance(x, np.ndarray):
        return x.tolist()
    raise TypeError(type(x).__name__)


def save_json(path, d):
    path.write_text(
        json.dumps(d, indent=2, default=serial, ensure_ascii=False, allow_nan=False) + "\n"
    )


def csv_rows(path, rows):
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def write_iq(stem, z, fs, fc, fmt="npz"):
    """Signed integer streams are full-scale normalized. NPZ/cf32 retain volts."""
    path = Path(str(stem) + "." + fmt)
    if fmt == "npz":
        np.savez_compressed(path, iq=z.astype("complex64"), sample_rate_hz=fs, carrier_hz=fc)
    elif fmt == "cf32":
        z.astype("<c8").tofile(path)
    elif fmt == "ci16":
        scale = max(np.max(abs(z.real)), np.max(abs(z.imag)), 1e-18)
        inter = np.column_stack((z.real, z.imag))
        np.rint(inter * 32767 / scale).astype("<i2").tofile(path)
        save_json(
            Path(str(path) + ".json"), dict(full_scale_v=scale, sample_rate_hz=fs, carrier_hz=fc)
        )
    elif fmt == "sigmf":
        z.astype("<c8").tofile(stem.with_suffix(".sigmf-data"))
        save_json(
            stem.with_suffix(".sigmf-meta"),
            {
                "global": {
                    "core:datatype": "cf32_le",
                    "core:sample_rate": fs,
                    "core:version": "1.0.0",
                },
                "captures": [{"core:sample_start": 0, "core:frequency": fc}],
                "annotations": [],
            },
        )
    else:
        raise ValueError("Expected npz, cf32, ci16 or sigmf")


def load_iq(path, p, rate=None):
    path = Path(path)
    kind = path.suffix.lower()
    carrier = None
    if kind == ".npz":
        with np.load(path, allow_pickle=False) as d:
            if "iq" in d:
                z = d["iq"]
            elif "iq_V" in d:
                z = d["iq_V"]
            else:
                raise ValueError("NPZ must contain iq or iq_V")
            for field in ["sample_rate_hz", "sample_rate_Hz"]:
                if not rate and field in d:
                    rate = float(d[field])
            for field in ["carrier_hz", "carrier_Hz"]:
                if field in d:
                    carrier = float(d[field])
    elif kind == ".npy":
        z = np.load(path, allow_pickle=False)
    else:
        scale = 1.0
        if kind in (".sigmf-meta", ".sigmf-data"):
            info = json.loads(path.with_suffix(".sigmf-meta").read_text())
            rate = rate or info["global"]["core:sample_rate"]
            kind = {"cf32_le": ".cf32", "ci16_le": ".ci16"}.get(info["global"]["core:datatype"])
            path = path.with_suffix(".sigmf-data")
            caps = info.get("captures", [])
            if len(caps) > 1:
                raise ValueError("Use a single SigMF capture")
            if caps:
                carrier = caps[0].get("core:frequency")
        elif kind == ".ci16" and Path(str(path) + ".json").exists():
            side = json.loads(Path(str(path) + ".json").read_text())
            rate = rate or side["sample_rate_hz"]
            scale = side["full_scale_v"]
            carrier = side.get("carrier_hz")
        if kind not in (".cf32", ".ci16"):
            raise ValueError("Unsupported IQ data type")
        if path.stat().st_size % (8 if kind == ".cf32" else 4):
            raise ValueError("Partial complex sample")
        if kind == ".cf32":
            z = np.fromfile(path, dtype="<c8")
        else:
            a = np.fromfile(path, dtype="<i2").reshape(-1, 2)
            z = (a[:, 0] + 1j * a[:, 1]) * (scale / 32767)
    if carrier is not None and (not np.isfinite(float(carrier)) or abs(float(carrier) - p.fc) > 1):
        raise ValueError("Carrier metadata does not match the selected frame profile")
    if not np.iscomplexobj(z):
        if z.ndim != 2 or z.shape[1] != 2:
            raise ValueError("Supply complex IQ or real two-column [I,Q] data")
        z = z[:, 0] + 1j * z[:, 1]
    if z.ndim > 1 and z.size != max(z.shape):
        raise ValueError("Supply one complex stream per file")
    if not rate or not np.isfinite(rate) or not p.band * 1e6 <= rate <= 256 * p.fs:
        raise ValueError("Supply an adequate sample rate in Hz with --rate")
    if not z.size or z.size * p.fs / rate > 9_000_000 or not np.all(np.isfinite(z)):
        raise ValueError("Empty, oversized or nonfinite capture")
    return resample(np.asarray(z, dtype=complex).ravel(), rate, p.fs)


def record_rx(folder, r):
    save_json(folder / "rx.json", dict(status=r.status, **r.metrics))
    if not r.locked:
        return
    v = r.arrays
    np.savetxt(
        folder / "cir.csv",
        np.column_stack([v["lag_ns"], v["cir"].real, v["cir"].imag]),
        delimiter=",",
        header="delay_ns,i,q",
        comments="",
        fmt="%.9g",
    )
    np.savetxt(
        folder / "csi.csv",
        np.column_stack([v["offset_hz"], v["csi"].real, v["csi"].imag]),
        delimiter=",",
        header="offset_hz,i_relative_to_first,q_relative_to_first",
        comments="",
        fmt="%.10g",
    )
    np.savetxt(
        folder / "symbols.csv",
        v["tracks"],
        delimiter=",",
        comments="",
        fmt="%.9g",
        header="symbol,correlation_sample,quality,sign_error_ratio,accepted",
    )
    np.savetxt(
        folder / "pulses.csv",
        v["pulses"],
        delimiter=",",
        comments="",
        fmt="%.9g",
        header="symbol,chip,expected,observed_i,observed_q,wrong_sign",
    )

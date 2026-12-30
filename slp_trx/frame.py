"""Ordinary SLP measurement symbols, shaped complex envelope and GTX lane export."""

import json
from dataclasses import dataclass
from functools import cached_property
from pathlib import Path

import numpy as np

from slp_tx.model import CFG, CHIP, ROOT, short_pulse

C = 299792458.0
CODES = json.loads(Path(__file__).with_name("codes.json").read_text())
SPREADS = {31: (16,), 63: (8,), 91: (4, 8), 127: (4,), 133: (4, 8, 16)}
SPECIAL_MHZ = {125: 7542.6, 126: 8041.8, 127: 8541.0}


def config(path=None):
    options = json.loads((ROOT / "configs/trx.json").read_text())
    if path:
        changes = json.loads(Path(path).read_text())
        if not isinstance(changes, dict):
            raise ValueError("Expected a JSON object containing section overrides")
        for section, values in changes.items():
            if section not in options or not isinstance(values, dict):
                raise ValueError(f"Unknown section or invalid object: {section}")
            unknown = values.keys() - options[section].keys()
            if unknown:
                raise ValueError(f"Unknown parameters: {unknown}")
            options[section].update(values)
    Frame(**options["frame"])
    rx = options["rx"]
    if not (
        0 < rx["min_score"] <= 1
        and 0 < rx["min_agreement"] <= 1
        and 0 <= rx["max_sfo_ppm"] <= 2000
        and 0 < rx["max_cfo_hz"] <= 5e6
        and rx["reference"] in ("first", "strongest")
        and -90 <= rx["path_floor_db"] < 0
        and 3 <= rx["search_ns"] <= 500
    ):
        raise ValueError("Invalid RX thresholds, timing window or search limits")
    if type(options["radio"]["bits"]) is not int:
        raise ValueError("ADC bit depth must be an integer")
    paths = options["channel"]["echoes"]
    if not isinstance(paths, list) or any(
        not isinstance(a, list)
        or len(a) != 3
        or not all(isinstance(x, (int, float)) and np.isfinite(x) for x in a)
        for a in paths
    ):
        raise ValueError("Each echo must be [delay_ns, gain_db, phase_deg]")
    return options


@dataclass(frozen=True)
class Frame:
    k: int = 31
    spread: int = 16
    code: int = 0
    shift: int = 0
    sync: int = 16
    segments: int = 1
    cts: int = 16
    gap: int = 0
    channel: int = 60
    band: int = 500
    sps: int = 4
    width: int = 4

    def __post_init__(self):
        if not all(type(x) is int for x in vars(self).values()):
            raise ValueError("Frame fields must be integers")
        if self.spread not in SPREADS.get(self.k, ()) or not 0 <= self.code < 16:
            raise ValueError("Unsupported K, spreading factor or code index")
        if not 0 <= self.shift < self.k or self.width not in (2, 4, 6, 8):
            raise ValueError("Invalid shift or serializer pulse width")
        if self.channel not in range(80) and self.channel not in SPECIAL_MHZ:
            raise ValueError("Reserved channel index")
        if self.sync not in (0, 16, 32, 64, 96, 128, 256) or self.cts not in (16, 32):
            raise ValueError("Unsupported SYNC or CTS length")
        if self.segments not in (0, 1, 2, 4, 8, 16, 32) or self.gap not in range(1001):
            raise ValueError("Invalid CTS segment count or gap")
        if not self.sync and not self.segments:
            raise ValueError("Empty frame")
        if (
            self.band not in (500, 1300)
            or self.sps not in (4, 8, 16)
            or (self.band == 1300 and self.sps < 8)
        ):
            raise ValueError("Use 4/8/16 samples per chip, at least 8 for the wide profile")

    @property
    def fs(self):
        return CHIP * self.sps

    @property
    def fc(self):
        return SPECIAL_MHZ.get(self.channel, 499.2 + 124.8 * self.channel) * 1e6

    @property
    def m(self):
        return self.k * self.spread * self.sps

    @property
    def ns(self):
        return self.sync + self.cts * self.segments + self.gap * max(self.segments - 1, 0)

    @property
    def n(self):
        return self.m * self.ns

    @property
    def duration(self):
        return self.n / self.fs

    @cached_property
    def slots(self):
        """Only active symbols, numbered from the frame origin."""
        return np.r_[
            np.arange(self.sync),
            self.sync
            + np.arange(self.segments * self.cts)
            + np.arange(self.segments * self.cts) // self.cts * self.gap,
        ].astype(int)

    def codeword(self, cts=False):
        seq = CODES[str(self.k)][self.code]
        base = np.array([{"+": 1, "-": -1, "0": 0}[c] for c in seq], dtype=np.int8)
        return np.roll(base, self.shift) if cts else base

    def events(self, cts=False):
        a = self.codeword(cts)
        j = np.flatnonzero(a)
        # The original RTL places each pulse halfway through its chip.
        return j * self.spread * self.sps + self.sps // 2, a[j]

    def carrier_phase(self, centers):
        cycles = (centers - self.sps // 2) * (self.fc / self.fs)
        return np.exp(-2j * np.pi * (cycles % 1.0))

    def symbol(self, cts=False):
        centers, signs = self.events(cts)
        z = np.zeros(self.m, complex)
        z[centers] = signs * self.carrier_phase(centers)
        return np.convolve(z, self.pulse, "same")

    @cached_property
    def pulse(self):
        half = (3 if self.band == 500 else 1.125) * 1e-9
        q = int(np.ceil(half * self.fs))
        x = np.arange(-q, q + 1) / (half * self.fs)
        return np.where(abs(x) <= 1, np.i0(10 * np.sqrt(np.maximum(0, 1 - x * x))) / np.i0(10), 0.0)

    def phase_slot(self, slots):
        return np.exp(-2j * np.pi * ((np.asarray(slots) * self.m * self.fc / self.fs) % 1.0))

    def lanes(self):
        """Little endian 32-bit words, 8 UI per chip, 4 chips per word."""
        chips = np.zeros((self.ns, self.k * self.spread), np.int8)
        chips[: self.sync, :: self.spread] = self.codeword()
        chips[self.slots[self.sync :], :: self.spread] = self.codeword(True)
        mask = ((1 << self.width) - 1) << ((8 - self.width) // 2)
        return tuple(((chips.ravel() == sign).astype("u1") * mask).view("<u4") for sign in (1, -1))


def interpolate(x, at, outside=0.0, taps=12):
    """Windowed-sinc fractional delay. The source is already band limited."""
    y = np.empty(len(at), complex)
    offsets = np.arange(1 - taps, taps + 1)
    pad = np.pad(x, taps + 1, constant_values=outside)
    for j in range(0, len(at), 16384):
        t = at[j : j + 16384]
        i = np.floor(t).astype(int)[:, None] + offsets
        u = t[:, None] - i
        w = np.sinc(u) * np.sinc(u / taps)
        y[j : j + len(t)] = np.sum(pad[(i + taps + 1).clip(0, len(pad) - 1)] * w, axis=1) / w.sum(
            axis=1
        )
    return y


def resample(x, old_fs, fs):
    if abs(old_fs / fs - 1) < 1e-12:
        return x.copy()
    if not 0 < old_fs or not 0 < fs:
        raise ValueError("Invalid IQ sample rate")
    if old_fs > fs:
        h = lowpass(0.45 * fs, old_fs, int(14 * old_fs / fs))
        x = np.convolve(np.pad(x, len(h) // 2, mode="edge"), h, "valid")
    return interpolate(x, np.arange(round(len(x) * fs / old_fs)) * (old_fs / fs))


def lowpass(cutoff, fs, radius):
    t = np.arange(-radius, radius + 1)
    h = np.sinc(2 * cutoff / fs * t) * np.kaiser(len(t), 7)
    return h / h.sum()


def transmit(p, source="kaiser", results=None):
    """Return the physical IQ waveform, quiescent phasor and calibrated TX delay in s."""
    if p.n > 8_000_000:
        raise ValueError("More than 8M samples per capture. Reduce gap, segments or sps.")
    if source in ("ring", "macro"):
        base = Path(results) if results else ROOT / "results"
        key = "frame" if source == "ring" else "frame_macro"
        if not (base / (key + "_iq.npz")).exists():
            raise ValueError("Generate the TX reference first with ./run.sh --cache raw")
        meta = json.loads((base / "metrics.json").read_text())
        c = meta["settings"]
        expected = Frame(
            sync=c["sync_symbols"],
            cts=c["cts_symbols"],
            width=c["width_ui"],
            channel=c["channel"],
            sps=p.sps,
        )
        if p != expected:
            raise ValueError(f"Recorded SPICE IQ requires {expected}")
        with np.load(base / (key + "_iq.npz"), allow_pickle=False) as z:
            iq = resample(z["iq_V"].ravel(), float(z["sample_rate_Hz"]), p.fs)
            if len(iq) != p.n or float(z["carrier_Hz"]) != p.fc:
                raise ValueError("Inconsistent SPICE capture")
            return iq, complex(z["idle_V"]), meta[key]["delay_ns"] * 1e-9
    if source not in ("kaiser", "gtx"):
        raise ValueError("Unknown waveform source")
    # Shape the continuous frame, not each symbol independently at its edges.
    impulses = np.zeros(p.n, dtype=complex)
    for field, active in [(False, p.slots[: p.sync]), (True, p.slots[p.sync :])]:
        pos, signs = p.events(field)
        centers = (active[:, None] * p.m + pos).ravel()
        impulses[centers] = np.tile(signs, len(active)) * p.carrier_phase(centers)
    if source == "kaiser":
        return np.convolve(impulses, p.pulse, "same") * 0.0375, 0j, 0.0
    if p.band != 500 or p.channel not in range(52, 69):
        raise ValueError("The existing GTX circuit model is for the 500 MHz, ~8 GHz bench")
    cc = dict(CFG, width_ui=p.width, channel=p.channel, bpf_center_mhz=p.fc / 1e6)
    meta, t, env, *_ = short_pulse(cc)
    q = int(p.fs * 18e-9)
    g = np.interp(np.arange(-q, q + 1) / p.fs, t, env, left=0.0, right=0.0)
    return np.convolve(impulses, g, "same"), 0j, meta["lag_ns"] * 1e-9

"""Measurement campaigns. Truth is used for evaluation, never by the receiver."""

from collections import Counter

import numpy as np

from .frame import C, Frame, transmit
from .radio import propagate
from .receiver import receive


def evaluate(r, p, ch, delay):
    """One-way range diagnostic requires a shared trigger; TWR does not."""
    if not r.locked:
        return dict(status=r.status)
    m = r.metrics
    offset = (m["frame_sample"] - ch["guard"]) / p.fs
    estimate = (offset / (1 + m["sfo_ppm"] * 1e-6) - delay) * C
    return dict(
        status=r.status,
        cfo_error_hz=m["cfo_hz"] - ch["cfo_hz"],
        sfo_error_ppm=m["sfo_ppm"] - ch["sfo_ppm"],
        range_m=estimate,
        error_cm=100 * (estimate - ch["range_m"]),
        sign_errors=m["sign_errors"],
    )


def scenario(p, tx, c):
    ch = c["channel"]
    z, stats = propagate(tx[0], p, ch, c["radio"], idle=tx[1])
    r = receive(z, p, c["rx"])
    return z, r, stats, evaluate(r, p, ch, tx[2])


def sweep(p, tx, c, trials):
    if not 1 <= trials <= 1000:
        raise ValueError("Trials must be in the range 1..1000")
    rng = np.random.default_rng(c["channel"]["seed"] + 77)
    rows = []
    for snr in (-28, -24, -20, -16, -12, -8, -4, 0, 6):
        errors, cfos = [], []
        reasons = Counter()
        false = 0
        for i in range(trials):
            ch = dict(
                c["channel"],
                snr_db=snr,
                seed=int(rng.integers(1, 2**31)),
                guard=int(rng.integers(530, 6700)),
                cfo_hz=rng.uniform(-280e3, 280e3),
                sfo_ppm=rng.uniform(-32, 32),
                phase_deg=rng.uniform(-180, 180),
            )
            iq, _ = propagate(tx[0], p, ch, c["radio"], idle=tx[1])
            r = receive(iq, p, c["rx"])
            reasons[r.status] += 1
            if r.locked:
                ev = evaluate(r, p, ch, tx[2])
                errors.append(ev["error_cm"])
                cfos.append(ev["cfo_error_hz"])
            noise, _ = propagate(
                tx[0], p, {**ch, "seed": ch["seed"] + 1}, c["radio"], idle=tx[1], noise_only=True
            )
            false += int(receive(noise, p, c["rx"]).locked)
        rows.append(
            dict(
                snr_db=snr,
                trials=trials,
                locked=len(errors),
                false_alarm=false,
                within_30cm=sum(int(abs(x) < 30) for x in errors),
                median_abs_cm=float(np.median(np.abs(errors))) if errors else None,
                p95_abs_cm=float(np.percentile(np.abs(errors), 95)) if errors else None,
                cfo_rms_hz=float(np.sqrt(np.mean(np.square(cfos)))) if cfos else None,
                rejection_reasons=" ".join(f"{k}={v}" for k, v in reasons.items() if k != "locked"),
            )
        )
    return rows


def scan(iq, p, rx):
    """Detect separated non-overlapping frames. x offsets are capture-relative."""
    rows = []
    start = 0
    while len(iq) - start >= p.n * (1 - rx["max_sfo_ppm"] * 1e-6) - 1:
        end = min(len(iq), start + p.n + p.n // 2)
        r = receive(iq[start:end], p, rx)
        if not r.locked:
            start += max(1, p.n // 3)
            continue
        m = r.metrics.copy()
        for k in ["frame_sample", "first_cts_sample", "strongest_sample"]:
            if m[k] is not None:
                m[k] += start
        rows.append(m)
        start = max(start + 1, round(m["frame_sample"] + p.ns * m["symbol_samples"]) - p.m // 8)
    return rows


def profile_matrix(c):
    """All 80 fixed-length codes, including both published K=133 L conventions."""
    from .frame import SPREADS

    rows = []
    for k, spreads in SPREADS.items():
        for spread in spreads:
            for code in range(16):
                frame = Frame(k=k, spread=spread, code=code)
                ch = dict(
                    c["channel"],
                    echoes=[],
                    snr_db=6,
                    cfo_hz=-202200,
                    sfo_ppm=-20,
                    guard=3501 + code * 37,
                )
                _, rx, _, obs = scenario(frame, transmit(frame), {**c, "channel": ch})
                row = dict(
                    k=k,
                    spread=spread,
                    code=code,
                    status=rx.status,
                    range_m=None,
                    error_cm=None,
                    cfo_error_hz=None,
                    sfo_error_ppm=None,
                    sign_errors=None,
                )
                row.update(obs)
                row["passed"] = bool(
                    rx.locked and abs(obs["error_cm"]) <= 30 and obs["sign_errors"] == 0
                )
                rows.append(row)
    return rows

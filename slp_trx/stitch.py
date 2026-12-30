"""Phase-reference each measured band to its first ray, then merge complex CSI."""

from dataclasses import replace

import numpy as np

from .experiment import scenario
from .frame import transmit


def stitch(p, c, source="kaiser"):
    if source not in ("kaiser", "gtx"):
        raise ValueError("Frequency stitching needs per-channel TX waveforms, not fixed SPICE IQ")
    setup = c["stitch"]
    channels = setup["channels"]
    if not 2 <= len(channels) <= 12 or sorted(set(channels)) != channels:
        raise ValueError("Use 2–12 distinct channel indices in increasing order")
    captures = []
    for j, ch in enumerate(channels):
        band = replace(p, channel=ch)
        env = dict(c["channel"])
        # Keep each reflector physically consistent as the carrier hops.
        env.update(
            seed=env["seed"] + 1003 + j,
            echoes=[
                [dt, g, phi - 360 * (band.fc - p.fc) * dt * 1e-9] for dt, g, phi in env["echoes"]
            ],
        )
        _, r, _, _ = scenario(band, transmit(band, source), {**c, "channel": env})
        if not r.locked:
            return dict(status=r.status, failed_channel=ch), {}
        captures.append((band.fc, r.arrays["offset_hz"], r.arrays["csi"]))
    lo, hi = captures[0][0] - p.band * 5e5, captures[-1][0] + p.band * 5e5
    if any(a[0] >= b[0] for a, b in zip(captures, captures[1:])):
        raise ValueError("Channel frequencies must be increasing")
    step = 1e6
    f = np.arange(lo, hi + 1, step)
    w = np.zeros_like(f)
    h = np.zeros(len(f), complex)
    for center, hz, resp in captures:
        u = f - center
        selected = abs(u) <= p.band * 5e5
        # Gaps carry no weight. Overlap is a raised-cosine weighted average.
        weights = 0.15 + 0.85 * np.cos(np.pi * u[selected] / (p.band * 1e6)) ** 2
        h[selected] += weights * np.interp(u[selected], hz, resp)
        w[selected] += weights
    used = w > 0
    h[used] /= w[used]
    n = 1 << int(np.ceil(np.log2(len(h) * 8)))
    cir = np.fft.fftshift(np.fft.ifft(h * np.kaiser(len(h), 5), n))
    dt = (np.arange(n) - n // 2) / (step * n) * 1e9
    keep = abs(dt) <= c["rx"]["search_ns"]
    cir = cir[keep] / np.max(abs(cir))
    count = np.count_nonzero(used)
    # Preserve the measured complex CSI for each individual band as well.
    bands = {}
    for ch, (center, offsets, values) in zip(channels, captures):
        bands[f"ch{ch}_hz"] = center + offsets
        bands[f"ch{ch}_csi"] = values
    return dict(
        status="ok",
        channels=channels,
        span_mhz=(hi - lo) / 1e6,
        occupied_bins=int(count),
        bins=len(h),
        bin_hz=step,
        reference="first",
        source=source,
    ), dict(frequency_hz=f, response=h, active=used, delay_ns=dt[keep], cir=cir, **bands)

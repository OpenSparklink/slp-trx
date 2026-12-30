"""Propagation, independent clocks, analog I/Q impairment, block AGC and ADC."""

import numpy as np

from .frame import C, lowpass


def sample(x, t):
    """Cubic interpolation. The caller supplies guard samples at either end."""
    i = np.floor(t).astype(int)
    d = t - i
    i = i.clip(1, len(x) - 3)
    return (
        x[i] * (1 - d) * (2 - d) * (1 + d) / 2
        + x[i + 1] * d * (1 + d) * (2 - d) / 2
        - x[i - 1] * d * (1 - d) * (2 - d) / 6
        - x[i + 2] * d * (1 - d) * (1 + d) / 6
    )


def propagate(tx, p, ch, radio, *, idle=0j, antenna_phase=0.0, noise_only=False):
    """All truth is confined to this channel. Delays are one-way excess delays."""
    fs = p.fs
    rng = np.random.default_rng(ch["seed"])
    delay = ch["range_m"] / C
    prefix, tail = ch["guard"], ch["tail"]
    drift = 1 + ch["sfo_ppm"] * 1e-6
    if prefix < 0 or tail < 0 or delay < 0 or not 0.998 <= drift <= 1.002:
        raise ValueError("Invalid capture guards, delay or clock error")
    # A positive SFO means there are more receiver samples per TX symbol.
    n = int(np.ceil(prefix + len(tx) * drift + tail))
    if n > 8_500_000:
        raise ValueError("Capture too large")
    t = (np.arange(n) - prefix) / drift
    taps = [(0.0, 0.0, 0.0)] + ch["echoes"]
    if any(dt < 0 for dt, _, _ in taps):
        raise ValueError("Negative excess path delay")
    latest = max(dt for dt, _, _ in taps) * 1e-9
    if (delay + latest) * fs > tail + 2:
        raise ValueError("Increase tail to accommodate the propagation time")
    phase = np.deg2rad(ch["phase_deg"]) - 2 * np.pi * p.fc * delay
    gain = 10 ** (-ch["loss_db"] / 20)
    y = np.zeros(n, complex)
    padded = np.pad(tx, 5, constant_values=idle)
    for j, (ns, db, degrees) in enumerate(taps):
        # Path phases are specified at the RF center including reflection phase.
        a = (
            gain
            * 10 ** (db / 20)
            * np.exp(1j * (phase + np.deg2rad(degrees) + (antenna_phase if not j else 0.0)))
        )
        y += a * sample(padded, t + 5 - (delay + ns * 1e-9) * fs)
    y *= np.exp(2j * np.pi * ch["cfo_hz"] * np.arange(n) / fs)
    direct_power = gain**2 * np.mean(abs(tx - idle) ** 2)
    if ch["snr_db"] is None:
        # Thermal noise at the input, complex peak volts in a 50 ohm system.
        noise_power = 100 * 1.380649e-23 * 290 * fs * 10 ** (radio["noise_figure_db"] / 10)
    else:
        noise_power = direct_power * 10 ** (-ch["snr_db"] / 10)
    if noise_only:
        y.fill(0)
    y += np.sqrt(noise_power / 2) * (rng.standard_normal(n) + 1j * rng.standard_normal(n))
    # Linear phase AA filter. The known pipeline delay is removed before stamping.
    bw = 425e6 if p.band == 500 else 1040e6
    h = lowpass(bw, fs, p.sps * 7)
    z = np.convolve(y, h, "same") * 10 ** ((radio["lna_db"] - radio["mixer_loss_db"]) / 20)
    angle = np.deg2rad(radio["iq_phase_deg"])
    z = z.real + 1j * 10 ** (radio["iq_gain_db"] / 20) * (
        z.imag * np.cos(angle) + z.real * np.sin(angle)
    )
    bits, full = radio["bits"], radio["fullscale_v"]
    if not 2 <= bits <= 16 or full <= 0:
        raise ValueError("Invalid ADC bits or full scale")
    agc = radio["vga_db"]
    if agc is None:
        peak = max(float(np.max(abs(z))), 1e-12)
        agc = float(np.clip(20 * np.log10(0.81 * full / peak), -24, 84))
    z *= 10 ** (agc / 20)
    z += 0.001 * complex(radio["dc_i_mv"], radio["dc_q_mv"])
    levels = (1 << (bits - 1)) - 1
    ii = np.rint(z.real * levels / full)
    qq = np.rint(z.imag * levels / full)
    clipped = np.count_nonzero((abs(ii) > levels) | (abs(qq) > levels))
    adc = (np.clip(ii, -levels, levels) + 1j * np.clip(qq, -levels, levels)) * (full / levels)
    return adc, dict(
        gain_db=agc,
        clipped_pct=100 * clipped / n,
        bits=bits,
        signal_dbm=10 * np.log10(max(1e-30, direct_power) / 0.1),
        snr_db=10 * np.log10(max(1e-30, direct_power) / max(1e-30, noise_power)),
        filter_delay_samples=len(h) // 2,
    )

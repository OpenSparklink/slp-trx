"""Antenna-domain timing, ranging, spatial phase and coherent slow-time sensing."""

import numpy as np

from .frame import C
from .radio import propagate, sample
from .receiver import receive


def time_of_flight(t, b_over_a=1.0):
    """Seconds in each station's own timebase. No geometric or channel inputs."""
    required = {"a_tx1", "b_rx1", "b_tx2", "a_rx2"}
    if not required.issubset(t) or ("a_tx3" in t) != ("b_rx3" in t):
        raise ValueError("Supply four or six complete timestamps in seconds")
    if not np.isfinite(b_over_a) or any(
        not np.isfinite(t[k]) for k in required | ({"b_rx3", "a_tx3"} if "b_rx3" in t else set())
    ):
        raise ValueError("Nonfinite timestamp or clock ratio")
    ra = t["a_rx2"] - t["a_tx1"]
    db = t["b_tx2"] - t["b_rx1"]
    if min(ra, db, b_over_a) <= 0:
        raise ValueError("Out-of-order two-message timestamps")
    out = dict(
        ra_ns=ra * 1e9,
        db_ns=db * 1e9,
        two_m=(ra - db) * C / 2,
        two_corrected_m=(ra - db / b_over_a) * C / 2,
    )
    if "b_rx3" in t and "a_tx3" in t:
        rb = t["b_rx3"] - t["b_tx2"]
        da = t["a_tx3"] - t["a_rx2"]
        if min(rb, da) <= 0:
            raise ValueError("Out-of-order three-message timestamps")
        tof = (ra * rb - da * db) / (ra + rb + da + db)
        out.update(rb_ns=rb * 1e9, da_ns=da * 1e9, three_m=tof * C, three_tof_ns=tof * 1e9)
    return out


def exchange(p, source, c):
    """Three independently sampled links. The simulation scheduler uses the
    true clock rates only to convert local recording epochs into timestamps.
    A/B estimators subsequently see timestamps and measured CFO, nothing else.
    """
    if not p.segments:
        raise ValueError("Ranging needs the first CTS chip")
    a = c["ranging"]
    fa, fb = 1 + a["a_ppm"] * 1e-6, 1 + a["b_ppm"] * 1e-6
    if min(a["reply_b_us"], a["reply_a_us"]) * 1e-6 <= p.duration:
        raise ValueError("Reply time must exceed the full frame duration")
    tx, idle, tx_delay = source
    # Separate, arbitrary clock origins cancel in interval measurements.
    offsets = (0.00346, 0.00957)
    local = {}
    log = []
    send = 0.0
    for k, (src, dst) in enumerate([(0, 1), (1, 0), (0, 1)]):
        f, g = (fa, fb) if not src else (fb, fa)
        ch = dict(c["channel"])
        ch.update(
            cfo_hz=(f / g - 1) * p.fc,
            sfo_ppm=(g / f - 1) * 1e6,
            seed=ch["seed"] + 101 + k,
            guard=ch["guard"] + 311 * k,
            range_m=ch["range_m"] * f,
        )
        # p.fs is nominal. Multiplying by f in the simulation timebase above
        # makes a physical delay d/c occupy exactly (d/c)*g*p.fs samples.
        iq, _ = propagate(tx, p, ch, c["radio"], idle=idle)
        rx = receive(iq, p, c["rx"])
        if not rx.locked:
            return dict(status=rx.status, legs=log, failed_leg=k + 1)
        m = rx.metrics
        adc_epoch = (
            send * g + offsets[dst] - ch["guard"] / p.fs - (p.sync * p.m / p.fs + tx_delay) * g / f
        )
        stamp = adc_epoch + m["first_cts_sample"] / p.fs
        tx_key, rx_key = [("a_tx1", "b_rx1"), ("b_tx2", "a_rx2"), ("a_tx3", "b_rx3")][k]
        local[tx_key] = send * f + offsets[src]
        local[rx_key] = stamp
        log.append(
            dict(
                direction="B → A" if src else "A → B",
                tx_s=local[tx_key],
                rx_s=stamp,
                first_cts_sample=m["first_cts_sample"],
                score=m["score"],
                cfo_hz=m["cfo_hz"],
                sfo_ppm=m["sfo_ppm"],
            )
        )
        if k != 2:
            reply = a["reply_b_us"] if not src else a["reply_a_us"]
            send = (stamp + reply * 1e-6 - offsets[dst]) / g
    return dict(
        status="locked",
        legs=log,
        timestamps_s=local,
        **time_of_flight(local, 1 + log[1]["cfo_hz"] / p.fc),
    )


def phase_angle(phase_rad, spacing):
    if not 0 < spacing <= 0.5:
        raise ValueError("Use 0 < d/lambda <= 0.5 for an unambiguous two-element baseline")
    ratio = phase_rad / (2 * np.pi * spacing)
    if abs(ratio) > 1.03:
        raise ValueError("Inconsistent spatial phase")
    return float(np.rad2deg(np.arccos(np.clip(ratio, -1, 1))))


def array_measurement(p, source, c):
    """Two simultaneous receiver channels, identical oscillators; static array."""
    tx, idle, _ = source
    s = c["sensing"]
    if not 0 <= s["angle_deg"] <= 180:
        raise ValueError("Angle to baseline must be in [0, 180]")
    phi = 2 * np.pi * s["spacing_wavelength"] * np.cos(np.deg2rad(s["angle_deg"]))
    streams = []
    for antenna in range(2):
        ch = dict(c["channel"], seed=c["channel"]["seed"] + 204 + antenna)
        z, _ = propagate(tx, p, ch, c["radio"], idle=idle, antenna_phase=antenna * phi)
        streams.append(z)
    rec = receive(streams[0], p, c["rx"])
    return pair_angle(p, streams, rec, s["spacing_wavelength"])


def pair_angle(p, streams, rec, spacing):
    """Phase on two simultaneous, phase-calibrated and sample-aligned I/Q streams."""
    if len(streams) != 2 or len(streams[0]) != len(streams[1]):
        raise ValueError("Provide two time-aligned captures of equal length")
    if not rec.locked:
        return dict(status=rec.status)
    centers, _ = p.events(bool(p.segments))
    ix = p.slots[p.sync :] if p.segments else p.slots
    a = rec.metrics
    t = a["frame_sample"] + (ix[:, None] * p.m + centers) * a["symbol_samples"] / p.m
    x, y = [sample(v - v.mean(), t) for v in streams]
    cross = np.vdot(x, y)
    coherence = abs(cross) / max(1e-18, np.linalg.norm(x) * np.linalg.norm(y))
    if coherence < 0.50:
        return dict(status="incoherent", coherence=coherence)
    return dict(
        status="locked",
        phase_deg=np.rad2deg(np.angle(cross)),
        coherence=coherence,
        angle_deg=phase_angle(np.angle(cross), spacing),
    )


def doppler(p, source, c):
    """Matched CIR per independent capture; the stationary first path is a phase reference."""
    tx, idle, _ = source
    s = c["sensing"]
    count, period = s["events"], s["period_us"] * 1e-6
    if not 8 <= count <= 256 or period <= p.duration:
        raise ValueError("Use 8..256 sensing events, spaced by more than a frame")
    if not c["channel"]["echoes"]:
        return dict(status="no_echo"), {}
    if abs(s["echo_doppler_hz"]) * period >= 0.5:
        raise ValueError("Echo exceeds slow-time Nyquist frequency")
    axis = np.arange(-3, min(64, c["rx"]["search_ns"] - 4), 0.125)
    if len(axis) < 48:
        raise ValueError("Increase CIR window")
    track = []
    for i in range(count):
        ch = dict(c["channel"])
        echoes = list(ch["echoes"])
        ns, gain, angle = echoes[0]
        echoes[0] = [ns, gain, angle + 360 * i * period * s["echo_doppler_hz"]]
        ch.update(
            echoes=echoes,
            seed=ch["seed"] + 501 + i,
            phase_deg=ch["phase_deg"] + (i * period * ch["cfo_hz"] % 1) * 360,
        )
        y, _ = propagate(tx, p, ch, c["radio"], idle=idle)
        r = receive(y, p, {**c["rx"], "reference": "first"})
        if not r.locked:
            return dict(status=r.status, failed_event=i), {}
        v = np.interp(axis, r.arrays["lag_ns"], r.arrays["cir"])
        ref = v[np.argmin(abs(axis))]
        track.append(v * ref.conjugate() / max(abs(ref) ** 2, 1e-20))
    arr = np.stack(track)
    # Remove static clutter, then Hann-taper and Fourier transform slow time.
    z = (arr - arr.mean(axis=0)) * np.hanning(count)[:, None]
    freq = np.fft.fftshift(np.fft.fftfreq(count, period))
    level = abs(np.fft.fftshift(np.fft.fft(z, axis=0), axes=0))
    level[abs(freq) < 0.1, :] = 0
    k, j = np.unravel_index(np.argmax(level), level.shape)
    db = 20 * np.log10(np.maximum(level / max(level.max(), 1e-20), 1e-6))
    return dict(
        status="ok", delay_ns=axis[j], doppler_hz=freq[k], events=count, bin_hz=1 / (count * period)
    ), dict(freq_hz=freq, delay_ns=axis, db=db, slow_iq=arr)

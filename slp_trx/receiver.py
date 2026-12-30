"""One-frame acquisition. No channel parameters, TX IQ, true offset or delay are inputs."""

from dataclasses import dataclass, field

import numpy as np

from .radio import sample


@dataclass
class Reception:
    status: str
    metrics: dict
    arrays: dict = field(default_factory=dict)

    @property
    def locked(self):
        return self.status == "locked"


def peak_fraction(a, i):
    """Three-point interpolation around a discrete peak."""
    lo, mid, hi = a[i - 1], a[i], a[i + 1]
    den = 2 * (2 * mid - lo - hi)
    return np.clip((hi - lo) / np.maximum(den, 1e-24), -0.5, 0.5)


def correlation(x, ref):
    """Normalized complex correlation at every valid start; remove per-block DC."""
    m = len(ref)
    ref = ref - ref.mean()
    nfft = 1 << (len(x) + m - 2).bit_length()
    dot = np.fft.ifft(np.fft.fft(x, nfft) * np.fft.fft(ref[::-1].conj(), nfft))[m - 1 : len(x)]

    def sliding(v):
        s = np.cumsum(np.r_[0, v])
        return s[m:] - s[:-m]

    energy = (sliding(abs(x) ** 2) - abs(sliding(x)) ** 2 / m).real
    norm = np.sqrt(
        np.maximum(energy, max(1e-25, float(energy.max()) * 0.001)) * np.vdot(ref, ref).real
    )
    return dot / norm


def acquire(x, p, settings):
    """Noncoherent repetition metric; search SFO drift and symbol-rate CFO aliases."""
    m, fs = p.m, p.fs
    cts = not p.sync
    ref = p.symbol(cts)
    count = p.cts if cts else p.sync
    probe = min(count, 16)
    # Limit integration to an acquisition block, not every candidate x every frame.
    remaining = len(x) - p.n + int(np.ceil(p.n * settings["max_sfo_ppm"] * 1e-6)) + 1
    if remaining < 1:
        return None
    best = (-1.0,)
    n_osc = max(0, int(np.floor(settings["max_cfo_hz"] * m / fs + 0.5)))
    n = np.arange(m)
    cut = min(len(x), remaining + probe * m + 64)
    drift = settings["max_sfo_ppm"] * 1e-6 * m
    for alias in np.arange(-n_osc, n_osc + 0.1, 0.5):
        cr = correlation(x[:cut], ref * np.exp(2j * np.pi * alias * n / m))
        y = abs(cr) ** 2
        for change in np.linspace(-drift, drift, 5):
            offsets = np.rint(np.arange(probe) * (m + change)).astype(int)
            size = min(remaining, len(y) - offsets[-1])
            if size < 1:
                continue
            power = np.zeros(size)
            for j in offsets:
                power += y[j : j + size]
            i = np.argmax(power)
            val = float(np.sqrt(power[i] / probe))
            if val > best[0]:
                best = val, i, change, alias, cr
    return best if len(best) > 1 else None


def _estimate(x, p, cfg):
    """Track complex symbol peaks and regress time and phase separately."""
    found = acquire(x, p, cfg)
    if found is None:
        return Reception("truncated", {})
    score, i0, change, alias, _ = found
    if score < cfg["min_score"]:
        return Reception("no_lock", dict(score=score))
    slots, m, fs = p.slots, p.m, p.fs
    t = np.arange(m)
    # Check all whole-symbol ambiguities. An isolated strong block is not a
    # frame boundary. Require support at *both* ends, including the CTS tail.
    cfo = alias * fs / m
    step = float(m + change)
    origin = float(i0)
    allowed = cfg["max_sfo_ppm"] * 1e-6
    radius = int(np.ceil(max(1.1 * p.sps, 3)))
    for iteration in range(2):
        pos = np.zeros(len(slots))
        amp = np.zeros(len(slots), complex)
        sync_corr = (
            correlation(x, p.symbol(False) * np.exp(2j * np.pi * cfo * t / fs)) if p.sync else None
        )
        if not p.segments or (p.sync and p.shift == 0):
            cts_corr = sync_corr
        else:
            cts_corr = correlation(x, p.symbol(True) * np.exp(2j * np.pi * cfo * t / fs))
        if iteration == 0:
            max_start = len(x) - p.n + int(p.n * allowed) + 1
            candidates = (
                i0 + np.arange(-int(np.ceil(i0 / m)), int(np.ceil((max_start - i0) / m)) + 1) * m
            )
            candidates = candidates[(candidates >= 0) & (candidates <= max_start)]
            weights = np.zeros(len(candidates))
            for j in np.unique(np.r_[0:4, len(slots) - 4 : len(slots)]):
                corr = sync_corr if slots[j] < p.sync else cts_corr
                expected = np.rint(candidates + slots[j] * step).astype(int)
                half = min(m // 5, int(3 + slots[j] * m * allowed * 0.6))
                pick = expected[:, None] + np.arange(-half, half + 1)
                strength = np.max(
                    np.where(
                        (pick >= 0) & (pick < len(corr)), abs(corr[pick.clip(0, len(corr) - 1)]), 0
                    ),
                    axis=1,
                )
                weights += strength if j not in (0, len(slots) - 1) else 2 * strength
            if len(candidates):
                origin = float(candidates[np.argmax(weights)])
        for cts, ids in [
            (False, np.flatnonzero(slots < p.sync)),
            (True, np.flatnonzero(slots >= p.sync)),
        ]:
            if not len(ids):
                continue
            cc = cts_corr if cts else sync_corr
            # Sequential clock tracking avoids a fixed symbol sampling phase.
            for j in ids:
                w = radius
                if j and slots[j] - slots[j - 1] > 1:
                    w += int(np.ceil((slots[j] - slots[j - 1]) * m * allowed))
                center = round(origin + slots[j] * step)
                left, right = max(1, center - w), min(len(cc) - 1, center + w + 1)
                if left >= right:
                    return Reception("truncated", dict(score=score))
                k = left + np.argmax(abs(cc[left:right]))
                v = abs(cc[k - 1 : k + 2])
                pos[j] = k + peak_fraction(v, 1)
                amp[j] = cc[k] * np.exp(-2j * np.pi * cfo * k / fs) / p.phase_slot(slots[j])
                if j >= 5 and (j % 8 == 7 or (j + 1 < len(slots) and slots[j + 1] > slots[j] + 1)):
                    slope, bias = np.polyfit(slots[: j + 1], pos[: j + 1], 1)
                    step = np.clip(slope, m * (1 - allowed), m * (1 + allowed))
                    origin = bias
        use = abs(amp) >= max(0.42 * np.median(abs(amp)), cfg["min_score"] * 0.45)
        if use.sum() < max(6, len(slots) * 0.80) or not use[:3].any() or not use[-3:].any():
            return Reception("incomplete", dict(score=score, valid=int(use.sum())))
        if p.segments and np.mean(use[p.sync :]) < 0.75:
            return Reception("cts_missing", dict(score=score))
        step, origin = np.polyfit(slots[use], pos[use], 1)
        if abs(step / m - 1) > allowed + 0.5 / m / max(slots[-1], 1):
            return Reception("clock_out_of_range", dict(score=score))
        pair = (np.diff(slots) == 1) & use[1:] & use[:-1]
        if pair.sum() < 3:
            return Reception("incomplete", dict(score=score))
        pair_product = (amp[1:] * amp[:-1].conj())[pair]
        freq = np.angle(pair_product.sum()) * fs / (2 * np.pi * step)
        # Avoid phase unwrap across the inactive CTS gaps.
        groups = np.cumsum(np.r_[True, np.diff(slots) != 1])
        numer = denom = 0.0
        for g in np.unique(groups):
            take = (groups == g) & use
            times = pos[take] / fs
            if len(times) < 3:
                continue
            phase = np.unwrap(np.angle(amp[take] * np.exp(-2j * np.pi * freq * times)))
            centered = times - times.mean()
            numer += centered @ phase
            denom += centered @ centered
        cfo += freq + numer / (2 * np.pi * denom) if denom else freq
    if abs(cfo) > cfg["max_cfo_hz"]:
        return Reception("cfo_out_of_range", dict(score=score, cfo_hz=cfo))
    return origin, step, cfo, score, pos, abs(amp), use


def _cir(y, ref, p, cfg):
    """Coherent periodic channel sounder and CLEAN subtraction of the pulse autocorrelation."""
    m, fs = p.m, p.fs
    y, ref = y - y.mean(), ref - ref.mean()
    spec = np.fft.fft(ref)
    den = np.vdot(ref, ref).real

    def cc(a):
        return np.fft.ifft(np.fft.fft(a) * spec.conj()) / den

    h, ac = cc(y), cc(ref)
    up = 8
    window = int(min(np.ceil(cfg["search_ns"] * 1e-9 * fs), m // 3))
    if window < 5:
        raise ValueError("CIR window too short")

    def zoom(v):
        # Interpolate a periodic correlation on the finer time grid.
        full = np.zeros(m * up, complex)
        bins = np.fft.fft(v)
        full[: m // 2] = bins[: m // 2]
        full[-m // 2 :] = bins[m // 2 :]
        return np.fft.ifft(full) * up

    lags = np.arange(-window * up, window * up + 1)
    shape = zoom(ac)
    matched = zoom(h)[lags]
    remainder = matched.copy()
    paths = []
    threshold = max(
        np.max(abs(matched)) * 10 ** (cfg["path_floor_db"] / 20), np.median(abs(h)) * 5.0
    )
    for _ in range(12):
        k = np.argmax(abs(remainder))
        if k == 0 or k == len(lags) - 1 or (paths and abs(remainder[k]) < threshold):
            break
        amp = remainder[k]
        lag = lags[k]
        paths.append(((lag + peak_fraction(abs(remainder), k)) / up, amp))
        remainder -= amp * shape[lags - lag]
        remainder[abs(lags - lag) <= p.sps * up * (0.70 if p.band == 500 else 0.30)] = 0
    return lags / up, matched, paths


def receive(iq, p, cfg):
    """Detect a single scheduled frame. cfg has RX thresholds only. No truth input."""
    x = np.asarray(iq, dtype=complex).ravel()
    if not np.all(np.isfinite(x)):
        raise ValueError("Nonfinite ADC samples")
    if len(x) < p.n * (1 - cfg["max_sfo_ppm"] * 1e-6) - 2:
        return Reception("truncated", {})
    if len(x) > 9_000_000:
        raise ValueError("Select a shorter capture")
    if not np.any(x != x[0]):
        return Reception("no_lock", dict(score=0.0))
    # Margin for fractional peak fitting also allows files starting exactly at t=0.
    margin = max(10, p.sps * 5)
    x = np.pad(x - x.mean(), margin)
    detected = _estimate(x, p, cfg)
    if isinstance(detected, Reception):
        return detected
    origin, step, cfo, score, pos, quality, good = detected
    ratio = step / p.m
    s = p.slots
    active = s >= p.sync if p.segments else s < p.sync
    idx = np.flatnonzero(active & good)
    if not len(idx):
        return Reception("incomplete", dict(score=score))

    def extract(js):
        at = origin + (s[js, None] * p.m + np.arange(p.m)) * ratio
        v = sample(x, at) * np.exp(-2j * np.pi * cfo * at / p.fs)
        return v / p.phase_slot(s[js])[:, None]

    refs = p.symbol(bool(p.segments))
    blocks = extract(idx)
    lags, cir, paths = _cir(blocks.mean(axis=0), refs, p, cfg)
    if not paths:
        return Reception("ambiguous", dict(score=score))
    strongest = paths[0][0]
    first = min(d for d, _ in paths)
    begin = origin + first * ratio - margin
    peak = origin + strongest * ratio - margin
    if begin < -p.sps or begin + (p.ns - 0.01) * step > len(iq) + p.sps:
        return Reception("truncated", dict(score=score))
    # Evaluate the observed sign at every active pulse, using one phase from the
    # dominant arrival. No sign-dependent per-pulse fitting or data equalization.
    chips, symbols = [], []
    for cts in (False, True):
        js = np.flatnonzero((s >= p.sync) == cts)
        if not len(js):
            continue
        centers, signs = p.events(cts)
        at = origin + (s[js, None] * p.m + centers + strongest) * ratio
        phase = p.phase_slot(s[js])[:, None] * p.carrier_phase(centers)
        val = sample(x, at) * np.exp(-2j * np.pi * cfo * at / p.fs) / phase
        chips.append((js, centers, signs, val))
        symbols.append((val * signs).mean(axis=1))
    # A wrong ternary code can also give a large periodic correlation.
    # Require the despread complex pulse means to agree across code positions.
    agreement = []
    for _, _, signs, val in chips:
        v = val.mean(axis=0) * signs
        agreement.append(abs(v.mean()) / max(1e-20, np.sqrt(np.mean(abs(v) ** 2))))
    if min(agreement) < cfg.get("min_agreement", 0.77):
        return Reception("code_mismatch", dict(score=score, agreement=min(agreement)))
    g = np.mean(symbols[0])
    table = []
    seq_err = []
    for js, centers, signs, val in chips:
        norm = val / (g if abs(g) > 1e-20 else 1.0)
        truth = np.broadcast_to(signs, norm.shape)
        err = (norm.real > 0) != (truth > 0)
        seq_err.extend(err.mean(axis=1))
        table.append(
            np.column_stack(
                [
                    np.repeat(s[js], len(centers)),
                    np.tile(centers // p.sps, len(js)),
                    truth.ravel(),
                    norm.real.ravel(),
                    norm.imag.ravel(),
                    err.ravel(),
                ]
            )
        )
    pulses = np.vstack(table)
    rel = first if cfg["reference"] == "first" else strongest
    if cfg["reference"] not in ("first", "strongest"):
        raise ValueError("Use first or strongest as CIR reference")
    tracks = np.column_stack([s, pos - margin, quality, np.array(seq_err), good])
    first_cts = begin + p.sync * step if p.segments else None
    path_table = [
        dict(
            delay_ns=(d - first) * 1e9 / p.fs,
            relative_db=20 * np.log10(abs(a / paths[0][1])),
            i=a.real,
            q=a.imag,
        )
        for d, a in sorted(paths, key=lambda v: v[0])
    ]
    metrics = dict(
        score=score,
        agreement=min(agreement),
        cfo_hz=cfo,
        sfo_ppm=(ratio - 1) * 1e6,
        frame_sample=begin,
        strongest_sample=peak,
        first_cts_sample=first_cts,
        symbol_samples=step,
        first_to_peak_ns=(strongest - first) * 1e9 / p.fs,
        paths=path_table,
        sign_errors=int(pulses[:, 5].sum()),
        pulse_count=len(pulses),
        active_symbols=len(s),
        accepted_symbols=int(good.sum()),
        gain=abs(g),
        sync_score=float(np.mean(quality[: p.sync])) if p.sync else None,
        cts_score=float(np.mean(quality[p.sync :])) if p.segments else None,
    )
    # Frequency response relative to the earliest observed arrival, not to
    # the simulated transmitter phase. Reject spectral nulls of the known code.
    freq = np.fft.fftfreq(p.m, 1 / p.fs)
    ref_fft = np.fft.fft(refs)
    data_fft = np.fft.fft(blocks.mean(axis=0))
    usable = (
        (abs(freq) <= p.band * 5e5) & (abs(freq) > 0) & (abs(ref_fft) > 0.04 * max(abs(ref_fft)))
    )
    bins = np.flatnonzero(usable)
    bins = bins[np.argsort(freq[bins])]
    first_amp = min(paths, key=lambda t: t[0])[1]
    response = (
        (data_fft[bins] / ref_fft[bins])
        * np.exp(2j * np.pi * freq[bins] * first / p.fs)
        / first_amp
    )
    return Reception(
        "locked",
        metrics,
        dict(
            offset_hz=freq[bins],
            csi=response,
            lag_ns=(lags - rel) * 1e9 / p.fs,
            cir=cir,
            tracks=tracks,
            pulses=pulses,
            aligned=blocks.mean(axis=0),
        ),
    )

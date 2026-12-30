"""ngspice wired 50-ohm TX → RX loop. No antenna and no external hardware I/O."""

import subprocess
from pathlib import Path

import numpy as np

from slp_tx.circuit import deck
from slp_tx.model import CFG, gain

from .frame import Frame, config
from .receiver import receive


def loop_deck(full=False, step_ps=2.0):
    """Fixed, reproducible bench independent of any channel truth or ADC files."""
    p = Frame()
    tx = deck(CFG, *p.lanes(), kind="ring", full=full)
    tx = tx.split(".save" if full else ".control")[0]
    # Rload is the Tx 50-ohm reference plane. A loss-only two-port is unilateral here.
    w = 2 * np.pi * p.fc
    L = 100 / (2 * np.pi * 2e9)
    C = 1 / (w * w * L)
    cut = 2 * np.pi * 425e6
    lo = p.fc - 120e3
    text = [
        tx,
        f"""* Wired link: 45 dB loss. RX series resonator terminated in 50 ohms.
Epath rxopen 0 rf 0 {2 * gain(-45)}
Rrx rxopen rx1 50
Lrx rx1 rx2 {L}
Crx rx2 ant {C}
Rant ant 0 50
* Soft limiting LNA at +18 dB loaded gain, 0.45 V peak limiting voltage.
Blna lna 0 V=0.45*tanh({gain(18) / 0.45}*v(ant))
* I/Q LO frequency offset +120 kHz as seen in the downconverted tone.
Vrcos rxcos 0 SIN(0 1 {lo} 0 0 90)
Vrnsin rxnsin 0 SIN(0 1 {lo} 0 0 181.7)""",
    ]
    for k, osc, imbalance in [("i", "rxcos", 0), ("q", "rxnsin", -0.25)]:
        text.append(f"""* Matched product mixer, 3rd order Butterworth IF, gain stage and ADC input.
Bmix{k} bb{k} 0 V={4 * gain(-9 + imbalance)}*v(lna)*v({osc})
Rmix{k} bb{k} src{k} 50
Lif1{k} src{k} j{k} {50 / cut}
Cif{k} j{k} 0 {2 / (50 * cut)}
Lif2{k} j{k} if{k} {50 / cut}
Rif{k} if{k} 0 50
Evga{k} drive{k} 0 if{k} 0 {gain(32)}
Radc{k} drive{k} rx{k} 10
Cadc{k} rx{k} 0 2p
Rbias{k} rx{k} 0 10000""")
    if full:
        text.append(f".save v(rxi) v(rxq)\n.tran {step_ps}p {p.duration:.16g} 0 {step_ps}p\n.end")
    else:
        text.append(f""".control
set wr_singlescale
set numdgt=13
tran {step_ps}p 106n 0 {step_ps}p
wrdata nodes.dat v(rf) v(ant) v(lna) v(rxi) v(rxq)
quit
.endc
.end""")
    return "\n".join(text) + "\n"


def simulate(folder, full=False, step_ps=2.0):
    folder = Path(folder).resolve()
    folder.mkdir(exist_ok=True, parents=True)
    path = folder / "trx.cir"
    path.write_text(loop_deck(full, step_ps))
    args = ["ngspice", "-n", "-b", "-o", "solver.log"]
    if full:
        args += ["-r", "trx.raw"]
    r = subprocess.run(args + [path.name], cwd=folder, capture_output=True, timeout=1800)
    log = (folder / "solver.log").read_text()
    if r.returncode or "aborted" in log or "No. of Data Rows" not in log:
        raise RuntimeError(log[-1000:])
    return analyze(folder, full)


def analyze(folder, full):
    p = Frame()
    if full:
        f = folder / "trx.raw"
        with f.open("rb") as fp:
            header = []
            for _ in range(28):
                line = fp.readline().strip()
                if line == b"Binary:":
                    break
                header.append(line)
            start = fp.tell()
        n = int(next(item.split(b":")[1] for item in header if item.startswith(b"No. Points:")))
        if b"v(rxi)" not in header[-2] or b"v(rxq)" not in header[-1]:
            raise ValueError("Unexpected RX channel order")
        z = np.memmap(f, offset=start, dtype="=f8", shape=(n, 3), mode="r")
        if abs(z[-1, 0] - p.duration) > 1e-12:
            raise ValueError("Incomplete transient")
        time = np.arange(p.n) / p.fs
        v = np.interp(time, z[:, 0], z[:, 1]) + 1j * np.interp(time, z[:, 0], z[:, 2])
        code = np.clip(np.rint(np.stack([v.real, v.imag]) * 4094), -2047, 2047).astype(np.int16)
        iq = (code[0] + 1j * code[1]) / 4094
        rx = receive(iq, p, config()["rx"])
        np.savez_compressed(folder / "adc.npz", iq=iq.astype("complex64"), sample_rate_hz=p.fs)
        return dict(
            rows=n, samples=len(time), peak_mv=1000 * max(abs(v)), status=rx.status, **rx.metrics
        )
    tab = np.loadtxt(folder / "nodes.dat")
    if tab[-1, 0] < 105.99e-9:
        raise ValueError("Incomplete transient")
    s = np.arange(106 * 128) / 128
    out = np.column_stack([s] + [1000 * np.interp(s * 1e-9, tab[:, 0], v) for v in tab[:, 1:].T])
    np.savetxt(
        folder / "nodes.csv",
        out,
        delimiter=",",
        header="time_ns,rf_mv,ant_mv,lna_mv,i_mv,q_mv",
        comments="",
        fmt="%.7g",
    )
    y = out[:, 4] + 1j * out[:, 5]
    derot = y * np.exp(-2j * np.pi * 120e3 * s * 1e-9)
    derot -= np.mean(derot[(s > 7) & (s < 12)])
    centers = (8 + np.arange(3) * 16) * 1e9 / 499.2e6
    peaks = []
    for center in centers:
        group = np.where((s > center) & (s < center + 9))[0]
        peaks.append(group[np.argmax(abs(derot[group]))])
    z = derot[peaks]
    opposite = np.real(z / z[0])
    return dict(
        rows=len(tab),
        peak_mv=abs(z).tolist(),
        delay_ns=(s[peaks] - centers).tolist(),
        projected=opposite.tolist(),
        polarity_ok=bool(opposite[1] < -0.85 and opposite[2] > 0.85),
    )

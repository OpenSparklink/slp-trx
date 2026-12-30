"""Verilator loop through the programmable dual-lane source and complex correlator."""

import re
import shutil
import subprocess
import tempfile
from pathlib import Path

import numpy as np

from slp_tx.model import ROOT


def vector(a):
    return str(len(a)) + "'b" + "".join(str(int(v)) for v in a[::-1])


def check_rtl(iq, p, out):
    out = Path(out)
    out.mkdir(exist_ok=True, parents=True)
    tx = p.codeword()
    rx = p.codeword(not p.sync)
    a, b = p.lanes()
    stride = p.spread * p.sps
    # One full capture is quantized once for both implementations.
    scaled = (iq - iq.mean()) * 30000 / max(np.max(abs(iq - iq.mean())), 1e-20)
    i, q = [np.rint(x).astype(np.int64) for x in (scaled.real, scaled.imag)]
    params = f"""localparam int K={p.k},L={p.spread},SHIFT={p.shift},NS={p.sync},SEG={p.segments};
localparam int NC={p.cts},GAP={p.gap},SPS={p.sps},SAMPLES={len(i)},WORDS={len(a)};
localparam logic [3:0] PW=4'd{p.width};
localparam logic [K-1:0] POS={vector(tx == 1)}, NEG={vector(tx == -1)};
localparam logic [K-1:0] RPOS={vector(rx == 1)}, RNEG={vector(rx == -1)};
"""
    (out / "trx_params.svh").write_text(params)
    np.savetxt(out / "adc.txt", ((i & 65535) << 16) | (q & 65535), fmt="%08x")
    with tempfile.TemporaryDirectory() as d:
        d = Path(d)
        for f in ["slp_rx.sv", "slp_tx_frame.sv", "tb_trx.sv"]:
            shutil.copy2(ROOT / "rtl" / f, d / f)
        for f in ["adc.txt", "trx_params.svh"]:
            shutil.copy2(out / f, d / f)

        def run(cmd):
            pr = subprocess.run(
                cmd, cwd=d, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, timeout=240
            )
            if pr.returncode:
                raise RuntimeError(pr.stdout[:3000] + pr.stdout[-800:])
            return pr.stdout

        run(
            [
                "verilator",
                "--binary",
                "--timing",
                "-j",
                "4",
                "--top-module",
                "tb_trx",
                "slp_rx.sv",
                "slp_tx_frame.sv",
                "tb_trx.sv",
            ]
        )
        sim = run(["./obj_dir/Vtb_trx"])
        words = np.loadtxt(
            d / "words.txt",
            dtype=np.int64,
            converters={0: lambda x: int(x, 16), 1: lambda x: int(x, 16)},
        )
        n = np.arange(len(a))
        slot = n // (p.k * p.spread // 4)
        cts = (slot >= p.sync) & np.isin(slot, p.slots)
        expected = np.column_stack(
            [a, b, cts, (slot >= p.sync) & ~cts, n == p.sync * p.k * p.spread // 4, n == len(a) - 1]
        )
        np.testing.assert_array_equal(words, expected)
        hw = np.loadtxt(d / "corr.txt", dtype=np.int64)
        size = len(i) - (p.k - 1) * stride

        def ref(z):
            return sum(int(s) * z[t * stride : t * stride + size] for t, s in enumerate(rx) if s)

        ri, rq = ref(i), ref(q)
        e = ri * ri + rq * rq
        np.testing.assert_array_equal(hw, np.column_stack([np.arange(size), ri, rq, e]))
        peak, power = map(int, re.search(r"PEAK\s+(\d+)\s+(\d+)", sim).groups())
        np.testing.assert_array_equal([peak, power], [int(np.argmax(e)), int(np.max(e))])
        np.savez_compressed(out / "fixed_point.npz", i=ri, q=rq, power=e, tx_a=a, tx_b=b)
    return dict(
        tx_words=len(a),
        rx_lags=size,
        peak_lag=peak,
        peak_power=power,
        mismatches=0,
        version=run_version(),
    )


def run_version():
    return " ".join(subprocess.check_output(["verilator", "--version"], text=True).split()[:2])

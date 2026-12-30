"""Build the offline distribution from source and verified full-frame results."""

import argparse
import tempfile
import zipfile
from pathlib import Path

from slp_tx.model import ROOT
from slp_tx.verify import check


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--trx",
        action="store_true",
        help="Include verified TX/RX simulations and recorded ADC data",
    )
    args = parser.parse_args()
    if not (ROOT / "results" / "frame_macro_iq.npz").is_file():
        parser.error("Run ./run.sh first to generate both complete frames.")
    check(ROOT)

    # Limit packaging to the project files. Never sweep raw/, dist/ or .git/.
    patterns = (
        "README.md",
        "requirements.txt",
        "run.sh",
        ".gitignore",
        ".gitattributes",
        "configs/*.json",
        "docs/*.md",
        "docs/reference/*.svg",
        "docs/reference/*.json",
        "docs/reference/*.cir",
        "rtl/*.sv",
        "slp_tx/*.py",
        "slp_tx/templates/*.html",
        "docs/reference/*.csv",
        "docs/reference/*.svh",
        "slp_trx/*.py",
        "slp_trx/codes.json",
        "slp_trx/templates/*.html",
        "tests/test_*.py",
        "tools/package.py",
        "tools/check_codes.py",
        "spice/*.cir",
        "results/*.csv",
        "results/*.json",
        "results/*.npz",
        "results/circuit.svg",
        "results/index.html",
    )
    if args.trx:
        from slp_trx.verify import check as check_rx

        reference = ROOT / "runs" / "reference"
        if not (reference / "analog" / "full" / "adc.npz").exists():
            parser.error("See README.md for the full reference run, including --full.")
        for run in ("reference", "wide", "wired", "matrix", "rtl-wide"):
            check_rx(ROOT / "runs" / run)
        outputs = (
            "summary.json",
            "settings.json",
            "rx.json",
            "timestamps.json",
            "index.html",
            "cir.csv",
            "csi.csv",
            "adc.npz",
            "tx.npz",
            "delay_doppler.npz",
            "gtx_words.npz",
            "pulses.csv",
            "stitch.npz",
            "sweep.csv",
            "symbols.csv",
            "rtl/trx_params.svh",
            "rtl/adc.txt",
            "rtl/fixed_point.npz",
        )
        patterns += tuple(
            f"runs/{name}/{file}"
            for name in ("reference", "wide", "wired", "rtl-wide")
            for file in outputs
        )
        patterns += (
            "runs/reference/analog/bench.json",
            "runs/reference/analog/short_?ps/nodes.csv",
            "runs/reference/analog/short_?ps/trx.cir",
            "runs/reference/analog/full/adc.npz",
            "runs/reference/analog/full/trx.cir",
            "runs/matrix/profiles.csv",
            "runs/matrix/settings.json",
            "runs/matrix/matrix.json",
        )
    files = sorted({p for pat in patterns for p in ROOT.glob(pat) if p.is_file()})
    out = ROOT / "dist" / ("SLP_TRX_simulation.zip" if args.trx else "SLP_GTX_TX_simulation.zip")
    out.parent.mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory(dir=out.parent) as tmp:
        temp = Path(tmp) / out.name
        with zipfile.ZipFile(temp, "w", zipfile.ZIP_DEFLATED, compresslevel=8) as archive:
            for path in files:
                if path.resolve() != path:
                    raise ValueError(f"Unexpected symlink in distribution: {path}")
                archive.write(path, "slp-gtx-tx/" + path.relative_to(ROOT).as_posix())
        with zipfile.ZipFile(temp) as archive:
            if archive.testzip() is not None:
                raise ValueError("Archive checksum failed")
        temp.replace(out)
    print(f"Packed {len(files)} files into {out}")


if __name__ == "__main__":
    main()

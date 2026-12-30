"""Build the offline distribution from source and verified full-frame results."""
import argparse
from pathlib import Path
import tempfile
import zipfile

from slp_tx.model import ROOT
from slp_tx.verify import check


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.parse_args()
    if not (ROOT / "results" / "frame_macro_iq.npz").is_file():
        parser.error("Run ./run.sh first to generate both complete frames.")
    check(ROOT)

    # Limit packaging to the project files. Never sweep raw/, dist/ or .git/.
    patterns = (
        "README.md", "requirements.txt", "run.sh", ".gitignore", ".gitattributes",
        "configs/*.json", "docs/*.md", "docs/reference/*.svg", "docs/reference/*.json",
        "docs/reference/*.cir", "rtl/*.sv", "slp_tx/*.py", "slp_tx/templates/*.html",
        "tests/test_*.py", "tools/package.py", "spice/*.cir", "results/*.csv",
        "results/*.json", "results/*.npz", "results/circuit.svg", "results/index.html",
    )
    files = sorted({p for pat in patterns for p in ROOT.glob(pat) if p.is_file()})
    out = ROOT / "dist" / "SLP_GTX_TX_simulation.zip"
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

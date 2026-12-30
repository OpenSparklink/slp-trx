"""Compare the local codebook to the equal-length tables in both user-supplied standards."""

import argparse
import json
import re
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
TABLES = ["T-XS-10001-2025_V2.0.0_*.pdf", "T-XS-10002-2025_V2.2.0_*.pdf"]


def read_table(path):
    output = subprocess.check_output(["pdftotext", "-layout", str(path), "-"], encoding="utf-8")
    start = output.index("长度为31的码字序列以及")
    section = output[start : output.index("不等长码字序列", start)]
    seq = {}
    for line in section.splitlines():
        match = re.search(r"长度为(\d+)的码字序列以及", line)
        if match:
            k = match[1]
            seq[k] = []
            continue
        match = re.fullmatch(r"\s*(?:(\d+)\s+)?([+0-]+)\s*", line)
        if not match:
            continue
        if match[1] is not None:
            if int(match[1]) != len(seq[k]):
                raise ValueError(f"Unrecognized row {line!r} in {path}")
            seq[k].append(match[2])
        elif seq[k] and len(seq[k][-1]) < int(k):
            seq[k][-1] += match[2]
    return seq


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "folder", nargs="?", type=Path, default=ROOT.parent / "sparklink-standards" / "10_接入层"
    )
    args = parser.parse_args()
    codes = json.loads((ROOT / "slp_trx/codes.json").read_text())
    for name in TABLES:
        paths = list(args.folder.glob(name))
        if len(paths) != 1:
            parser.error(
                f"Expected one {name} in {args.folder}. Supply the folder with the two PDFs."
            )
        rows = read_table(paths[0])
        if rows != codes:
            raise SystemExit(f"Codebook mismatch in {paths[0]}")
        print(f"{sum(map(len, rows.values()))} codes matched {paths[0].name}")

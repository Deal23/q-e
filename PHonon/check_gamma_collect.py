#!/usr/bin/env python3
"""Compare a collected text .dyn file with stock PH recovery of the same XML."""

import argparse
import math
import re
from pathlib import Path


def read_gamma(path):
    text = path.read_text()
    nat = int(text.splitlines()[2].split()[1])
    header, modes = text.split("Diagonalizing the dynamical matrix")
    q, block = header.split("Dynamical  Matrix in cartesian axes")[1].strip().split("\n", 1)
    if nat < 1 or not re.fullmatch(r"q\s*=\s*\(\s*(?:[-+]?0\.0+\s*){3}\)", q.strip()):
        raise ValueError(f"{path}: expected one Gamma point")
    rows = [line.split() for line in block.splitlines() if line.strip()]
    if len(rows) != 4 * nat**2:
        raise ValueError(f"{path}: incomplete matrix")
    matrix = []
    for i in range(nat**2):
        a, b = divmod(i, nat)
        if rows[4*i] != [str(a+1), str(b+1)]:
            raise ValueError(f"{path}: wrong atom pair at block {i}")
        for row in rows[4*i+1:4*i+4]:
            if len(row) != 6:
                raise ValueError(f"{path}: expected three complex values")
            matrix.extend(map(float, row))
    lines = re.findall(r"freq\s*\(\s*(\d+)\s*\).*?\[THz\]\s*=\s*(\S+)\s*\[cm-1\]", modes)
    if [int(index) for index, _ in lines] != list(range(1, 3*nat+1)):
        raise ValueError(f"{path}: incomplete or unordered frequency list")
    frequencies = [float(value) for _, value in lines]
    if not all(map(math.isfinite, matrix + frequencies)):
        raise ValueError(f"{path}: nonfinite data")
    return matrix, frequencies


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("collected", type=Path)
    parser.add_argument("recovered", type=Path)
    args = parser.parse_args()
    measured, reference = map(read_gamma, (args.collected, args.recovered))
    for label, values, expected, tolerance in zip(
        ("matrix components", "signed frequencies (cm^-1)"),
        measured, reference, (1.01e-8, 1.01e-6)
    ):
        if len(values) != len(expected):
            raise SystemExit(f"{label}: different sizes")
        delta = max(abs(x-y) for x, y in zip(values, expected))
        print(f"{label}: count={len(values)}, max absolute difference={delta:.9g}")
        if delta > tolerance:
            raise SystemExit(f"{label}: exceeds one printed unit")


if __name__ == "__main__":
    main()

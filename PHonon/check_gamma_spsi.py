#!/usr/bin/env python3
"""Run a one-rank CPU Gamma regression for the optional S|psi> workspace."""

import argparse
import math
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess


# Displace one atom to exercise both single- and multiple-mode irreps.
SCF = """&control
 calculation='scf', prefix='si', outdir='./', pseudo_dir='./',
/
&system
 ibrav=2, celldm(1)=10.2, nat=2, ntyp=1, ecutwfc=24, ecutrho=256, nbnd=8,
 occupations='smearing', smearing='gaussian', degauss=0.06,
/
&electrons
 conv_thr=1.0d-10,
/
ATOMIC_SPECIES
Si 28.0855 Si.UPF
ATOMIC_POSITIONS alat
Si 0.00 0.00 0.00
Si 0.235 0.235 0.235
K_POINTS automatic
2 2 2 1 1 1
"""
PH = """Silicon: static response with smearing
&inputph
 prefix='si', outdir='./', fildyn='si.dyn', trans=.true., epsil=.false.,
 tr2_ph=1.0d-12, niter_ph=100, recover=.false.,
/
0.0 0.0 0.0
"""


def response(folder, log, enabled):
    nk = int(re.search(r"number of k points=\s*(\d+)", log).group(1))
    sections = re.split(r"Representation #\s*", log)[1:]
    widths, steps, counts = [], [], []
    for i, section in enumerate(sections, 1):
        header = re.fullmatch(r"(\d+)\s+modes? #\s+([\d ]+)", section.splitlines()[0])
        if not header or int(header.group(1)) != i or section.count("Convergence has been achieved") != 1:
            raise RuntimeError(f"missing or unconverged irrep {i} in {folder}")
        width = len(header.group(2).split())
        widths.append(width)
        it = [int(v) for v in re.findall(r"iter #\s*(\d+)", section)]
        if not it or it != list(range(1, len(it) + 1)):
            raise RuntimeError(f"incomplete iterations for irrep {i} in {folder}")
        steps.append(len(it))
        if enabled:
            counts.append((nk, nk * (width - 1)))
            counts.extend([(0, nk * width)] * (len(it) - 1))
    if nk < 2 or 1 not in widths or sum(widths) != 6 or max(widths) == 1:
        raise RuntimeError(f"unexpected k points or mode groups in {folder}")
    marker = r"QE_PH_REUSE_SPSI builds/reuses:\s+(\d+)\s+(\d+)"
    actual = [(int(a), int(b)) for a, b in re.findall(marker, log)]
    if actual != counts or log.count("QE_PH_REUSE_SPSI") != len(counts):
        raise RuntimeError(f"unexpected overlap counts in {folder}: {actual}")
    shifts = re.findall(r"Fermi energy shift \(Ry\) =\s*(\S+)\s+(\S+)", log)
    if len(shifts) != sum(n * w for n, w in zip(steps, widths)) or not all(
            math.isfinite(float(x)) for pair in shifts for x in pair):
        raise RuntimeError(f"missing or invalid Fermi energy shifts in {folder}")
    files = [folder / "si.dyn"] + [
        folder / f"_ph0/si.phsave/dynmat.1.{i}.xml" for i in range(len(sections) + 1)
    ]
    contents = [f.read_bytes() for f in files]
    if not all(contents):
        raise RuntimeError(f"empty output in {folder}")
    print(folder, "iterations:", steps, "reported builds/reuses:", sum(a for a, b in actual),
          sum(b for a, b in actual))
    return nk, widths, steps, shifts, contents


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("bin", type=Path, help="directory containing CPU pw.x and ph.x")
    parser.add_argument("--launcher", default="", help="e.g. 'srun -n1 -c1'")
    args = parser.parse_args()
    binary = args.bin.resolve()

    def run(folder, name, text, enabled=False):
        env = os.environ.copy()
        env.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", QE_FFTW_ESTIMATE="1")
        env.pop("QE_PH_REUSE_SPSI", None)
        if enabled:
            env["QE_PH_REUSE_SPSI"] = "1"
        (folder / (name + ".in")).write_text(text)
        cmd = shlex.split(args.launcher) + [str(binary / (name + ".x")), "-in", name + ".in"]
        log = folder / (name + ".out")
        with log.open("xb") as output:
            subprocess.run(cmd, cwd=folder, env=env, stdout=output, stderr=subprocess.STDOUT, check=True)
        result = log.read_text()
        if "JOB DONE." not in result:
            raise RuntimeError(f"unfinished calculation: {log}")
        return result

    scf = Path("scf")
    scf.mkdir()
    root = Path(__file__).resolve().parents[1]
    shutil.copyfile(root / "XSpectra/examples/pseudo/Si_PBE_USPP.UPF", scf / "Si.UPF")
    if "convergence has been achieved" not in run(scf, "pw", SCF):
        raise RuntimeError("SCF did not converge")
    results = []
    for folder in (Path("off"), Path("on")):
        shutil.copytree(scf, folder)
        enabled = folder.name == "on"
        results.append(response(folder, run(folder, "ph", PH, enabled), enabled))
    if results[0] != results[1]:
        raise RuntimeError("iterations, shifts, partial XML or final matrix changed")
    print("Overlap reuse verified; partial XML and final matrix match byte for byte.")


if __name__ == "__main__":
    main()

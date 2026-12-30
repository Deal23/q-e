#!/usr/bin/env python3
"""Compare host projector reuse modes using the bundled silicon USPP."""

import argparse
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess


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


def response(folder, log):
    counts = re.findall(r"^\s*init_us_2\s*:[^\n]+WALL\s*\(\s*(\d+) calls\)", log, re.M)
    if len(counts) != 1:
        raise RuntimeError(f"missing or ambiguous init_us_2 count in {folder}")
    steps = [int(x) for x in re.findall(r"iter #\s*(\d+)", log)]
    if steps.count(1) != 4 or log.count("Convergence has been achieved") != 4:
        raise RuntimeError(f"incomplete response in {folder}")
    files = [folder / "si.dyn"] + [
        folder / f"_ph0/si.phsave/dynmat.1.{i}.xml" for i in range(5)
    ]
    data = [f.read_bytes() for f in files]
    if not all(data):
        raise RuntimeError(f"empty output in {folder}")
    return int(counts[0]), (steps, data)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("bin", type=Path, help="directory containing CPU pw.x and ph.x")
    parser.add_argument("--launcher", default="", help="one rank, e.g. 'srun -n1 -c1'")
    args = parser.parse_args()
    binary = args.bin.resolve()

    def run(folder, name, text, mode=None):
        env = os.environ.copy()
        env.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", QE_FFTW_ESTIMATE="1")
        env.pop("QE_DCU_FIXED_PROJECTORS", None)
        if mode is not None:
            env["QE_DCU_FIXED_PROJECTORS"] = mode
        (folder / (name + ".in")).write_text(text)
        cmd = shlex.split(args.launcher) + [str(binary / (name + ".x")), "-in", name + ".in"]
        output = folder / (name + ".out")
        with output.open("xb") as log:
            subprocess.run(cmd, cwd=folder, env=env, stdout=log, stderr=subprocess.STDOUT, check=True)
        data = output.read_text()
        if "JOB DONE." not in data:
            raise RuntimeError(f"unfinished calculation: {output}")
        return data

    root = Path(__file__).resolve().parents[1]
    scf = Path("scf")
    scf.mkdir()
    shutil.copyfile(root / "XSpectra/examples/pseudo/Si_PBE_USPP.UPF", scf / "Si.UPF")
    if "convergence has been achieved" not in run(scf, "pw", SCF):
        raise RuntimeError("SCF did not converge")

    results, builds = [], []
    for mode in (None, "1", "2"):
        folder = Path(mode or "off")
        shutil.copytree(scf, folder)
        count, result = response(folder, run(folder, "ph", PH, mode))
        print(folder, "init_us_2 builds:", count)
        builds.append(count)
        results.append(result)
    if not builds[0] > builds[1] > builds[2] > 0:
        raise RuntimeError(f"unexpected projector counts: {builds}")
    if not results[0] == results[1] == results[2]:
        raise RuntimeError("response iterations, partial XML or final matrix changed")
    print("Projector reuse verified; partial XML and final matrix match byte for byte.")


if __name__ == "__main__":
    main()

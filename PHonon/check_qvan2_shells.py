#!/usr/bin/env python3
"""Compare two CPU Gamma phonon runs using the bundled silicon USPP.

From a fresh working directory:
  python3 /path/to/q-e/PHonon/check_qvan2_shells.py /path/to/build-cpu/bin
For Slurm append e.g. --launcher 'srun --nodes=1 --ntasks=1 -c1'.
"""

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
 ibrav=2, celldm(1)=10.2, nat=2, ntyp=1, ecutwfc=24, ecutrho=256, nbnd=6,
/
&electrons
 conv_thr=1.0d-10,
/
ATOMIC_SPECIES
Si 28.0855 Si.UPF
ATOMIC_POSITIONS alat
Si 0.00 0.00 0.00
Si 0.25 0.25 0.25
K_POINTS automatic
2 2 2 1 1 1
"""
PH = """Silicon Gamma phonons
&inputph
 prefix='si', outdir='./', fildyn='si.dyn', trans=.true., epsil=.false.,
 tr2_ph=1.0d-12, niter_ph=100, recover=.false.,
/
0.0 0.0 0.0
"""


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("bin", type=Path)
    parser.add_argument("--launcher", default="")
    args = parser.parse_args()
    binary = args.bin.resolve()
    root = Path(__file__).resolve().parents[1]
    pseudo = root / "XSpectra/examples/pseudo/Si_PBE_USPP.UPF"
    env = os.environ.copy()
    env.pop("QE_QVAN2_SHELLS", None)
    env.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", QE_FFTW_ESTIMATE="1")

    def run(folder, name, text, settings):
        (folder / (name + ".in")).write_text(text)
        cmd = shlex.split(args.launcher) + [str(binary / (name + ".x")), "-in", name + ".in"]
        log = folder / (name + ".out")
        with log.open("xb") as output:
            subprocess.run(cmd, cwd=folder, env=settings, stdout=output,
                           stderr=subprocess.STDOUT, check=True)
        data = log.read_text()
        if "JOB DONE." not in data:
            raise RuntimeError(f"unfinished calculation: {log}")
        return data

    scf = Path("scf")
    scf.mkdir()
    shutil.copyfile(pseudo, scf / "Si.UPF")
    if "convergence has been achieved" not in run(scf, "pw", SCF, env):
        raise RuntimeError("SCF did not converge")

    reference = None
    for mode in ("off", "on"):
        path = Path(mode)
        path.mkdir()
        shutil.copytree(scf / "si.save", path / "si.save")
        shutil.copyfile(pseudo, path / "Si.UPF")
        settings = env.copy()
        if mode == "on":
            settings["QE_QVAN2_SHELLS"] = "1"
        log = run(path, "ph", PH, settings)
        for site in ("newq", "lr"):
            hits = re.findall(rf"QE_QVAN2_SHELLS {site} species/G/radii:\s+1\s+(\d+)\s+(\d+)", log)
            if bool(hits) != (mode == "on") or any(not 0 < int(nr) < int(ng) for ng, nr in hits):
                raise RuntimeError(f"unexpected {site} path in {mode}: {hits}")
        steps = [int(i) for i in re.findall(r"iter #\s*(\d+)", log)]
        if log.count("Convergence has been achieved") != 2 or steps.count(1) != 2:
            raise RuntimeError(f"incomplete response in {mode}")
        files = [path / "si.dyn"] + [
            path / f"_ph0/si.phsave/dynmat.1.{j}.xml" for j in range(3)
        ]
        contents = [file.read_bytes() for file in files]
        if not all(contents) or (reference is not None and (steps, contents) != reference):
            raise RuntimeError("different iteration sequence, partial XML or final matrix")
        reference = (steps, contents)
        print(mode, "iterations:", steps)
    print("Q table paths verified; all partial XML and the final matrix match byte for byte.")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Check a 32-plane diamond PH calculation with three MPI ranks and recovery.

Run test-suite/ph_ahc_diam/diam.scf.in with nr1=nr2=nr3=32 and an
absolute pseudo_dir first. Supply that diam.save, a reference ph.x and
the ph.x under test. Run in an empty directory with one thread per rank.
"""
import argparse
import math
from pathlib import Path
import re
import shlex
import shutil
import subprocess

from check_gamma_collect import read_gamma


def calculate(args, name, binary, ranks, restart=False):
    folder = Path(name)
    folder.mkdir()
    shutil.copytree(args.save, folder / "diam.save")
    launch = [s.replace("{ranks}", str(ranks)) for s in shlex.split(args.launcher)]

    def run(tag, limit, recover):
        deck = f"""Diamond Gamma regression
&inputph
 prefix='diam', outdir='./', fildyn='diamond.dyn', trans=.true., epsil=.false.,
 tr2_ph=1.0d-14, niter_ph={limit}, recover={recover},
/
0.0 0.0 0.0
"""
        (folder / f"{tag}.in").write_text(deck)
        cmd = launch + [str(binary), "-nk", "1", "-ntg", "1", "-ndiag", "1", "-in", f"{tag}.in"]
        log = folder / f"{tag}.out"
        with log.open("xb") as out:
            rc = subprocess.run(cmd, cwd=folder, stdout=out, stderr=subprocess.STDOUT).returncode
        text = log.read_text(errors="replace")
        if ("JOB DONE." not in text or not re.search(rf"Number of MPI processes:\s*{ranks}\b", text)
                or "Using Slab Decomposition" not in text
                or not re.search(r"FFT grid:\s*\(\s*32,\s*32,\s*32\s*\)", text)
                or re.search(r"Error in routine|NaN|Infinity|root not converged", text, re.I)):
            raise ValueError(f"unexpected PH configuration or failure: {log}")
        stopped = "No convergence has been achieved" in text
        if stopped != (limit == 2) or (not stopped and rc != 0):
            raise ValueError(f"unexpected convergence or exit status {rc}: {log}")
        return text

    first = run("limited", 2, ".false.") if restart else ""
    last = run("ph", 100, ".true." if restart else ".false.")
    if restart and (re.findall(r"iter #\s*(\d+)", first) != ["1", "2"]
                    or "Restart in Phonon calculation" not in last
                    or re.findall(r"iter #\s*(\d+)", last)[:1] != ["3"]):
        raise ValueError(f"{name}: did not resume at iteration three")
    text = first + "\n" + last
    history = {1: [], 2: []}
    for number, body in re.findall(r"Representation #\s*(\d+)(.*?)(?=Representation #|\Z)", text, re.S):
        values = history[int(number)]
        for i, residual in re.findall(r"iter #\s*(\d+).*?\|ddv_scf\|\^2\s*=\s*(\S+)", body, re.S):
            if int(i) != len(values) + 1 or not math.isfinite(float(residual)):
                raise ValueError(f"{name}: invalid iteration history")
            values.append(float(residual))
    if (text.count("Convergence has been achieved") != 2
            or any(not v or v[0] <= 0 or not 0 <= v[-1] <= 1e-14 for v in history.values())):
        raise ValueError(f"{name}: incomplete calculation")
    data = read_gamma(folder / "diamond.dyn")
    if list(map(len, data)) != [72, 6]:
        raise ValueError(f"{name}: expected a two-atom Gamma calculation")
    return history, data


def compare(name, actual, expected):
    h, data = actual
    ref, baseline = expected
    counts = [len(h[i]) for i in ref]
    rel = max(abs(h[i][0] / ref[i][0] - 1) for i in ref)
    dm, df = [max(abs(a-b) for a, b in zip(x, y)) for x, y in zip(data, baseline)]
    print(f"{name}: iterations={counts} first_rel={rel:.6g} matrix={dm:.6g} cm^-1={df:.6g}")
    if counts != [len(ref[i]) for i in ref] or rel > 1e-3 or dm > 1.01e-8 or df > 1e-3:
        raise SystemExit(f"{name}: regression")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("save", type=Path)
    parser.add_argument("reference", type=Path)
    parser.add_argument("candidate", type=Path)
    parser.add_argument("--launcher", default="mpirun -np {ranks}")
    args = parser.parse_args()
    one = calculate(args, "one", args.reference.resolve(), 1)
    three = calculate(args, "three", args.candidate.resolve(), 3)
    resumed = calculate(args, "resumed", args.candidate.resolve(), 3, restart=True)
    compare("three vs one", three, one)
    compare("resumed vs three", resumed, three)
    compare("resumed vs one", resumed, one)


if __name__ == "__main__":
    main()

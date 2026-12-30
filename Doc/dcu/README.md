# Developing the CPU and HIP Gamma phonon paths

Start with the [stage handoff](handoff-2026-12-30.md) for the tested
revisions and open questions. Use the [run guide](../../PHonon/DCU_GAMMA.md)
for a full PW + PH calculation. This page describes how to test a change
on the `dcu` branch of this fork.

## Start from a known revision

```bash
git clone --branch dcu https://github.com/Deal23/q-e.git
cd q-e
git switch -c my-phonon-change
git submodule update --init -- external/devxlib external/mbd external/wannier90
git rev-parse HEAD
git submodule status external/devxlib external/mbd external/wannier90
```

The merged branch includes the changes from PRs #1–#11. Skip the patch
assembly instructions in historical PRs. When following the
[build commands](../../PHonon/DCU_GAMMA.md#source-checkpoints-and-build),
stay on your topic branch and start at the first `cmake` command. Use
separate, clean CPU and HIP build directories. Record the compiler, MPI,
FFTW, BLAS, HIP and runtime library versions alongside the source revision.

## Run the CPU checks

The [Linux workflow](../../.github/workflows/qe-cpu.yml) builds `pw.x` and
`ph.x` on pull requests targeting `dcu` and on pushes to `dcu`. To run
the same checks from the repository root after building `build-cpu`:

```bash
set -euo pipefail
src=$PWD
python3 -B PHonon/check_pulay_map.py
work=$(mktemp -d)
echo "Silicon test outputs: $work"
for test in qvan2_shells gamma_spsi fixed_projectors; do
  mkdir "$work/$test"
  (
    cd "$work/$test"
    python3 -B "$src/PHonon/check_$test.py" "$src/build-cpu/bin" \
      --launcher 'mpirun -np 1'
  )
done
```

The shared-density test uses Linux shared memory and synthetic data.
The three silicon tests use the bundled pseudopotential. Each compares
iteration sequences, partial XML and the final matrix across settings
of one optimization. Inspect the outputs in `work` if a test fails.

## Check the device path separately

Add `-DQE_ENABLE_TEST=ON` to the HIP configuration in the run guide.
Build both checks, then run them with one allocated BW1000 visible:

```bash
cmake --build build-dcu --target qe_dcu_column_check qe_dcu_cg_check
export ROCBLAS_DEFAULT_ATOMICS_MODE=0
QE_DCU_RESPONSE_TRACE=1 build-dcu/bin/qe_dcu_column_check
QE_PH_COLUMN_FFT=1 build-dcu/bin/qe_dcu_cg_check
```

The six column checks should report modes `1 1 0 0 0 1`, including
fallbacks. The CG check covers small noncubic grids. Repeat both checks
after changing the compiler, device or FFT library. GitHub's CPU job
does not exercise HIP.

## Compare the two FFT paths

For the fixed-geometry, scalar ultrasoft case in the
[Slurm example](../../PHonon/DCU_GAMMA.md#launch-under-slurm), set these
Bash variables before running the example:

```bash
mode=dcu
ph_io=.true.
share_pulay=1
ph_one_queue=1
```

Keep the example's other settings. Inside the **DCU PH worker subshell**,
immediately before [launching the workers](../../PHonon/DCU_GAMMA.md#cpu-groups-or-dcu-workers),
add:

```bash
export QE_QVAN2_SHELLS=1 QE_PH_REUSE_SPSI=1 QE_DCU_FIXED_PROJECTORS=2
export QE_PH_COLUMN_FFT=1  # use 0 for the 3-D control
```

Keep these exports local to PH. Use a fresh shared-density directory for
each trial. Reduced I/O prevents restarting an interrupted iteration.
The [column path](../../PHonon/DCU_GAMMA.md#optional-sparse-fft-for-the-response-operator)
requires a nonempty occupied subspace, a 72³ grid and at most 36 occupied
input planes along the third axis. Check the trace in each worker. Keep
the physical grid and cutoffs unchanged even when the operator falls back.

For a performance PR, report the individual cold starts, order of each
pair, CPU and device resources, memory use, work counts and numerical
differences. Include failed trials and explain exclusions. Compare
[independent assembly and CPU results](../../PHonon/DCU_GAMMA.md#assemble-and-compare)
before drawing conclusions about speed.

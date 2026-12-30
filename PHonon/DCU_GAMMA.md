# Running a Gamma phonon calculation on 64 CPU cores or one BW1000

This example covers a fresh FP64 SCF, all irreducible representations
(irreps) of **one** Gamma phonon and assembly of its dynamical matrix.
It uses fixed ions, scalar PBE, ultrasoft pseudopotentials and multiple
electronic k points. It does not establish phonon stability across the
Brillouin zone or give an electron-phonon spectrum.

| Stage | CPU only | One DCU, up to eight physical host cores |
|---|---|---|
| `pw.x` | 64 MPI ranks, four k-point pools | One rank, four OpenMP threads |
| `ph.x` | 16 concurrent groups of four MPI ranks | Eight independent one-rank jobs sharing one device |
| Assembly | CPU recovery, 16 ranks | Worker zero collects XML; verify by separate CPU recovery |

## Why split the work twice?

Each PH group initializes its own response data and then processes its
assigned irreps. More groups increase the amount of repeated initialization.
MPI also distributes work within a group. The last group to finish determines
the elapsed time. In this example, both 64-core layouts used the same CPU
executables and took the same 247 response iterations:

| PH groups × ranks × threads | Median group `phq_init` | Entire PH step | SCF through assembly |
|---|---:|---:|---:|
| 32 × 1 × 2 | 111.2 s | 428.3 s | 466.4 s |
| 16 × 4 × 1 | 40.1 s | 222.3 s | 254.2 s |

These are individual screening runs. Group timers overlap. Both group count
and parallelization changed; the table cannot isolate the benefit of MPI.
Check the FFT layout too. For the 100- and 72-plane grids here, four ranks
per pool divide both plane counts. An older 64-rank slab run normalized a
residual using storage for 128 planes instead of 100. Its squared residual
was scaled by approximately `(100/128)^2`, ending 12 irreps one step early.
Compare first residuals and iteration counts with a one-rank-per-group
control. Discard the timing if the calculation changes.

## Source checkpoints and build

Use the fork's `dcu` branch for both executables. It includes the HIP
kernels, the PH collector and the [FFTW3 planning option](../FFTXlib/README.md#fftw3-planning).
Build CPU and HIP binaries in separate directories. The example uses GNU
11.4, CMake 3.31, Open MPI 4.1, FFTW 3.3.11, OpenBLAS 0.3.33, DTK 26.04
and gfx936. Configure the MPI, FFTW, BLAS and HIP paths for your installation.

```sh
git switch dcu
git submodule update --init --recursive
cmake -S . -B build-cpu -DCMAKE_BUILD_TYPE=Release -DQE_CLOCK_SECONDS=ON \
  -DQE_ENABLE_MPI=ON -DQE_ENABLE_OPENMP=ON -DQE_FFTW_INTERNAL=OFF \
  -DBLA_VENDOR=OpenBLAS
cmake --build build-cpu --target qe_pw_exe qe_phonon_ph_exe

cmake -S . -B build-dcu -DCMAKE_BUILD_TYPE=Release -DQE_CLOCK_SECONDS=ON \
  -DQE_ENABLE_MPI=ON -DQE_ENABLE_OPENMP=ON -DQE_FFTW_INTERNAL=OFF \
  -DBLA_VENDOR=OpenBLAS -DCMAKE_HIP_ARCHITECTURES=gfx936 \
  -DQE_DCU_VLOC=ON -DQE_DCU_CG=ON -DQE_DCU_LR_GRID=ON \
  -DQE_DCU_AUG=ON -DQE_DCU_BAND_RHO=ON -DQE_DCU_VXC=ON \
  -DQE_DCU_DAVIDSON=ON -DQE_DCU_AUG_STREAM=OFF -DQE_DCU_FFT_STICKS=OFF
cmake --build build-dcu --target qe_pw_exe qe_phonon_ph_exe
export QE_SRC="$PWD" CPU_BIN="$PWD/build-cpu/bin" DCU_BIN="$PWD/build-dcu/bin"
```

Check `ldd` on both executables. The example compiles the optional HIP
Davidson solver and leaves it disabled at runtime.
Record the rocBLAS/Tensile library selection: the measurements used a
site-specific `ROCBLAS_TENSILE_LIBPATH`. Verify your installed libraries
on the allocated device before timing. Do not copy another site's mask or
force a physical device index.

### Optional host interpolation for ultrasoft projectors

For an initial CPU check, run
`python3 "$QE_SRC/PHonon/check_qvan2_shells.py" "$CPU_BIN"` in an empty
directory. The test uses the bundled silicon ultrasoft pseudopotential
and two copies of one SCF result. It checks that both host paths ran and
compares the response iterations, partial XML files and final matrix.
Use `--launcher` for sites that require a single-rank MPI launcher.

To try the option with eight workers sharing a DCU, start with
`QE_QVAN2_SHELLS` unset. Add `export QE_QVAN2_SHELLS=1` **inside the PH
worker subshell**, just before its `srun` command. Leave PW and recovery
unchanged. Look for `QE_QVAN2_SHELLS newq` and `QE_QVAN2_SHELLS lr` in
the PH logs. The counts are local to the reporting rank. A successful
DCU `newq` call takes precedence and skips the host path. OpenACC and
CUDA builds keep the original interpolation.

The host code reuses a radial interpolation only for identical FP64
moduli within the current species and call. It checks four recent
entries, so a radius can occur in the table more than once. The benefit
depends on the order of G vectors and the number of repeated radii.
Compare full cold runs with the option unset and set, using the same
binary and thread counts. Verify the work and outputs before timing a
larger series.

## Launch under Slurm

Run CPU and DCU trials in separate allocations. Request one node,
`--ntasks=1 --hint=nomultithread` and one of:

* CPU: `--cpus-per-task=64 --mem=160G`
* DCU: `--cpus-per-task=8 --mem=64G --gres=dcu:bw1000:1`

The following Bash snippets run in order in the allocation. Start in a
fresh private directory containing your `pw.in`, with `prefix='sample'`,
`outdir='./tmp/'`, accessible pseudopotentials and saved wavefunctions.
Start with a clean environment, set `mode=cpu` or `mode=dcu`, and set
`CPU_BIN` and (for DCU) `DCU_BIN` to absolute executable directories.
Adapt the GRES name, MPI plugin and memory sizes to your site.

```bash
set -euo pipefail
umask 077
: "${CPU_BIN:?Set CPU_BIN to the CPU executable directory}"
export OMP_PLACES=cores OMP_PROC_BIND=close OMP_DYNAMIC=FALSE
export OMP_MAX_ACTIVE_LEVELS=1 OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 GOTO_NUM_THREADS=1
step=(srun --exact --exclusive --nodes=1 --cpu-bind=cores --distribution=block:block
      --mpi=pmix_v4 --kill-on-bad-exit=1)
one=(-nk 1 -ntg 1 -ndiag 1)
mkdir tmp
case "$mode" in
  cpu)
    bounds=(1 4 7 10 13 15 18 21 25 28 31 34 36 38 41 43 45)
    "${step[@]}" -n64 -c1 "$CPU_BIN/pw.x" -nk 4 -ntg 1 -ndiag 1 -in pw.in >pw.out 2>&1
    ;;
  dcu)
    : "${DCU_BIN:?Set DCU_BIN to the HIP executable directory}"
    if [[ -n ${GPU_MAX_HW_QUEUES+x} ]]; then
      echo "Unset GPU_MAX_HW_QUEUES before starting the DCU comparison" >&2
      exit 2
    fi
    bounds=(1 7 14 19 26 32 37 41 45)
    card=(--gres=dcu:bw1000:1)
    export QE_FFTW_ESTIMATE=1 ROCBLAS_DEFAULT_ATOMICS_MODE=0
    export QE_DCU_FIXED_PROJECTORS=1 QE_DCU_VLOC=1 QE_DCU_VLOC_TRACE=1
    export QE_DCU_LR_GRID=1 QE_DCU_LR_GRID_TRACE=1 QE_DCU_RESPONSE_TRACE=1
    export QE_DCU_CG=1 QE_DCU_CG_TRACE=1
    (
      export OMP_NUM_THREADS=4 OMP_THREAD_LIMIT=4 QE_DCU_CG_STATS=1
      export QE_DCU_AUG=1 QE_DCU_AUG_TRACE=1 QE_DCU_AUG_STREAM=0
      export QE_DCU_AUG_STRESS_DY_DEVICE=1 QE_DCU_AUG_STRESS_HOSTDY=0
      export QE_DCU_BAND_RHO=1 QE_DCU_BAND_ALL=1 QE_DCU_BAND_RHO_TRACE=1
      export QE_DCU_VXC=1 QE_DCU_VXC_TRACE=1 QE_DCU_GRID_TRACE=1
      export QE_DCU_DAV=0 QE_DCU_DAV_DEVICE_DIAG=0 QE_DCU_DAV_TRACE=0
      "${step[@]}" "${card[@]}" -n1 -c4 "$DCU_BIN/pw.x" "${one[@]}" -in pw.in >pw.out 2>&1
    )
    ;;
  *) exit 2 ;;
esac
grep -q 'JOB DONE.' pw.out
test -s tmp/sample.save/data-file-schema.xml
```

Use `QE_DCU_FIXED_PROJECTORS` **only** with fixed atoms, cell, G vectors
and pseudopotentials in fresh processes. Never enable it for moving ions
or variable cells. Check SCF convergence, total energy, forces and stress
before proceeding.

### Optional host projector reuse

Unset `QE_DCU_FIXED_PROJECTORS` to disable the cache. The example uses `1`:
ordinary host calls to `init_us_2` can populate and read up to 64 entries.
For a single-threaded PH worker compiled without OpenACC or CUDA, try
`QE_DCU_FIXED_PROJECTORS=2` in the environment of **ph.x only**. This
also lets calls with `run_on_gpu_=.true.` read those entries, since the
projectors are computed on the host in this build. A miss on such a call
recomputes the projectors without storing or evicting any entry. This
applies to the host routine even when other operations use HIP.

Both modes check the plane-wave count, projector count, exact k-vector
bits and ordered G indices. The cache does not check for a change of
geometry, basis or pseudopotentials. Keep each process on one system and
avoid concurrent calls. Each populated slot holds `npw * nkb` complex
values and `npw` indices. Hits restore the zero padding through `npwx`.

From a fresh directory, run `python3 "$QE_SRC/PHonon/check_fixed_projectors.py" "$CPU_BIN"`
with a CPU build. The test compares the unset, `1` and `2` settings on
silicon. The `init_us_2` clock counts builds and excludes hits. Check
the response iterations and output files as well as the full wall time.

### Partition the irreps

The example has 44 irreps and 66 modes. Find the actual irrep count in
your own PH output. Profile their costs, then balance contiguous groups
by elapsed time or iteration cost. The last boundary must be `nirr+1`.
QE uses **inclusive** `last_irr`. Use a private SCF copy and output name
per group, and the same working directory for all eight collector workers.

For a short run that can start over, set `ph_io=.true.` before this
block to enable QE's `reduce_io` in the fresh PH solves. This keeps
intermediate data and mixing history in memory and avoids writing
iteration restart data. **An interrupted run cannot be resumed with
this setting.** Leave `ph_io` unset if restart is needed. This switch
does not change the separate assembly from completed XML below.

For a fresh, scalar USPP calculation on one Linux node, the DCU workers
can also [share the static Pulay density](#sharing-the-static-pulay-density).
Set both `ph_io=.true.` and `share_pulay=1` **before** preparing the
worker inputs. Sharing is off by default.

```bash
ph_io=${ph_io:-.false.}
[[ $ph_io == .true. || $ph_io == .false. ]]
groups=$((${#bounds[@]} - 1))
nirr=$((bounds[groups] - 1))
ph_input() {
  cat <<EOF
Gamma phonon
&inputph
 prefix='sample', outdir='./$1/', fildyn='$2',
 trans=.true., recover=$3, reduce_io=${6:-.false.}, ldisp=.false., epsil=.false.,
 zeu=.false., zue=.false., ldiag=.false., asr=.false.,
 start_irr=$4, last_irr=$5, tr2_ph=1.0d-13,
/
0.0 0.0 0.0
EOF
}
for ((i=0; i<groups; i++)); do
  mkdir "work$i"
  cp -R tmp/sample.save "work$i/"
  ph_input "work$i" "part$i.dyn" .false. "${bounds[i]}" "$((bounds[i+1]-1))" "$ph_io" >"ph$i.in"
done
```

### CPU groups or DCU workers

The CPU steps need **explicit per-step memory**. If the first step
reserves the entire allocation the others may queue. Check actual step
overlap and disjoint CPU affinities. Each DCU task must see the same
single card and start a separate MPI world of size one. The wrapper here
is for Open MPI 4 with Slurm; check your site's launcher policy.

When several PH processes share one card, try `ph_one_queue=1` before
this block. This requests a limit of one HIP hardware queue **per PH
process** on runtimes that support `GPU_MAX_HW_QUEUES`. Leave
`ph_one_queue` unset for the control. The export stays inside the DCU
worker subshell so PW and the separate recovery step keep their original
environment.

Check the variable inside each MPI child before `ph.x` starts. Use a
runtime trace if you need the actual queue count. Alternate the two
settings in fresh runs on the same device with
fixed CPU affinities, group boundaries, binaries and I/O settings. Compare
the full elapsed time and verify the iteration counts and output files.
The effect can depend on the runtime and the number of workers.

```bash
if [[ $mode == cpu ]]; then
  pids=()
  for ((i=0; i<groups; i++)); do
    "${step[@]}" --mem=8G -n4 -c1 "$CPU_BIN/ph.x" "${one[@]}" \
      -in "ph$i.in" >"ph$i.out" 2>&1 &
    pids+=("$!")
  done
  failed=0
  for pid in "${pids[@]}"; do wait "$pid" || failed=1; done
  ((failed == 0))
else
  (
    case ${ph_one_queue:-0} in
      0) ;;
      1) export GPU_MAX_HW_QUEUES=1 ;;
      *) echo "ph_one_queue must be 0 or 1" >&2; exit 2 ;;
    esac
    for key in CG DGRAD DVQPSI D2ION SYM PULAY DVANQQ NEWDQ LR_AUG DVLOCALL; do
      export "QE_DCU_$key=1" "QE_DCU_${key}_STRICT=1"
      if [[ $key != DVQPSI ]]; then export "QE_DCU_${key}_TRACE=1"; fi
    done
    export QE_DCU_DRHO_STRICT=1 QE_DCU_DRHO_RESIDENT=1 QE_DCU_DRHO_DEFER_END=1
    export QE_PH_CORE_GPU_DOT=1 QE_PH_LDOS_QGM_CACHE=1 QE_PH_QGM_LAZY=1
    export QE_PH_DVLOC_CACHE=1 QE_PH_LDOS_DCU=1 QE_PH_COLLECT_SIZE="$groups"
    unset QE_PH_SHARE_PRD QE_PRD_PRIVATE_DIR
    if [[ ${share_pulay:-0} == 1 ]]; then
      [[ $ph_io == .true. ]] || exit 2
      QE_PRD_PRIVATE_DIR=$(mktemp -d /dev/shm/qe-pulay.XXXXXXXX)
      export QE_PRD_PRIVATE_DIR QE_PH_SHARE_PRD=1
      trap 'rm -f -- "$QE_PRD_PRIVATE_DIR/pulay.building" "$QE_PRD_PRIVATE_DIR/pulay.ready"
            rmdir -- "$QE_PRD_PRIVATE_DIR"' EXIT
    fi
    "${step[@]}" "${card[@]}" -n"$groups" -c1 bash -eu -c '
      i=${SLURM_PROCID:?}
      export QE_PH_COLLECT_RANK=$i
      QE_PH_PRD_DIR=$(mktemp -d /dev/shm/qe-prd.XXXXXXXX)
      export QE_PH_PRD_DIR
      unset PMI_RANK PMI_SIZE PMIX_RANK PMIX_SIZE PMIX_NAMESPACE PMIX_JOB_SIZE PMIX_JOB_RANK
      unset OMPI_COMM_WORLD_RANK OMPI_COMM_WORLD_SIZE OMPI_COMM_WORLD_NODE_RANK OMPI_COMM_WORLD_LOCAL_RANK
      mpirun -np 1 --bind-to none --mca pml ob1 --mca btl self,vader,tcp \
        "$1" -nk 1 -ntg 1 -ndiag 1 -in "ph$i.in" >"ph$i.out" 2>&1
      rmdir "$QE_PH_PRD_DIR" || echo "Inspect scratch: $QE_PH_PRD_DIR" >&2
    ' worker "$DCU_BIN/ph.x"
  )
fi
```

Check node-local scratch capacity first. Retain any nonempty scratch
directory for diagnosis. Reject missing irreps, any unconverged response
and silent device fallback. Look for `QE_DCU_VLOC executed=`
in PW, `QE_DCU_CG resident=PASS` and `QE_DCU_GRID executed=drho` in each
PH log, and one `QE_PH_COLLECT assembled irreps=44` in `ph0.out`.
Check every reported device and rank count.

### Sharing the static Pulay density

Worker zero computes the static response for **all** displacement modes.
The other workers can solve their first Sternheimer system independently.
They need the static density at the first density postprocessing step.
After publication all workers use the read-only mapping, including the
cross terms in `drhodvus`. Every worker still computes its local projector
sums. To disable sharing, leave `share_pulay` unset in the example.

Use a clean CMake build with `QE_DCU_LR_GRID=ON`. Rebuild all callers of
`dfpt_kernel` after the interface change. The example requires one MPI rank
per worker, `reduce_io=.true.`, the Gamma collector below, and scalar
ultrasoft response. Exclude PAW, magnetism, Hubbard corrections, constrained
DFPT, two chemical potentials and partial-atom calculations.

All workers must have copies of the **same** SCF save directory and the
same physical input. The mapping checks grid dimensions and displacement
patterns; it cannot verify the electronic state. Create one fresh, private
`QE_PRD_PRIVATE_DIR` per launch, visible to all workers on that node.
Keep this separate from the per-worker `QE_PH_PRD_DIR`. Never reuse it
across calculations. The example cleans up both possible mapping files
when the Slurm step exits.

Budget `16 * (nnr + 3*nat) * (3*nat) + 64` bytes of additional shared
scratch, including the pattern matrix and header. For one million local
grid points and 66 modes this is about 0.984 GiB. Check `/dev/shm` and
the allocation's memory limit before launching. Readers wait up to
about two minutes for the producer. Look for one `PRD committed` in
`ph0.out` and one `PRD reader rows/columns` in each other worker log.
Verify the matrix against a separate run without sharing. To test the
mapping alone on Linux, run `python3 "$QE_SRC/PHonon/check_pulay_map.py"`
with a C11 compiler on `PATH`.

### Optional in-process assembly

The HIP example enables collection with `QE_PH_COLLECT_SIZE` and a
zero-based `QE_PH_COLLECT_RANK`. The default (size unset or `0`) leaves
the normal PH path unchanged. This feature requires `QE_DCU_LR_GRID`,
one MPI rank per worker and one fresh Gamma calculation. Exclude the
Gamma-only electronic shortcut, electric-field, multipole and
electron-phonon calculations. Use identical SCF inputs and keep every
worker directory until all workers exit successfully.

Worker zero reads its own irrep zero, checks the patterns and gathers
the contiguous ranges in order. The nominal wait limit is 120 seconds
per peer. Never reuse the `.ph-collect-*` files from a previous run.

### Optional reuse of the ground-state overlap

For a one-rank PH worker, set `export QE_PH_REUSE_SPSI=1` inside the PH
subshell before `srun`. Leave it unset for the control. Rebuild the
linear-response modules and their callers together. The four-rank CPU
groups above keep the original path.

At fixed Gamma, the overlap operator `S` and the ground-state orbitals
are unchanged during a static response solve. The first perturbation
builds `S|psi>` once per electronic k point. Later perturbations and
iterations reuse it. Each right-hand side is still projected separately.
The workspace is released after the irrep. Each worker needs
`16 * npwx * nbnd * nksq` bytes; above 256 MiB the original path is used.

Use this option for fresh scalar USPP calculations with smearing and
multiple electronic k points. It excludes PAW, real-space projectors,
magnetism, hybrid exchange, Hubbard corrections, two chemical potentials,
constrained DFPT, finite frequencies and resumed iterations. OpenACC
and CUDA builds keep the original path. Look for
`QE_PH_REUSE_SPSI builds/reuses:` in the PH log. The first iteration should
report one build per k point; subsequent iterations should report zero.

For a CPU check in a fresh directory, run
`python3 "$QE_SRC/PHonon/check_gamma_spsi.py" "$CPU_BIN"` with the
bundled silicon USPP available in the source tree. Add
`--launcher 'srun -n1 -c1'` if needed. Compare full cold runs separately
before choosing this option for a workload.

### Assemble and compare

For the CPU result, recover the combined XML once. For the DCU result,
worker zero already wrote `part0.dyn`; use the same procedure below as an
independent validation outside the DCU timer. Preserve irrep zero from
worker zero. Confirm recovery reads existing results without new solves.

```bash
mkdir recovery
cp -R tmp/sample.save work0/_ph0 recovery/
dest=recovery/_ph0/sample.phsave
test -s "$dest/dynmat.1.0.xml"
for ((i=0; i<groups; i++)); do
  grep -q 'JOB DONE.' "ph$i.out"
  test "$(grep -c 'Convergence has been achieved' "ph$i.out")" -eq "$((bounds[i+1]-bounds[i]))"
  src="work$i/_ph0/sample.phsave"
  cmp "$src/patterns.1.xml" "$dest/patterns.1.xml"
  for ((j=bounds[i]; j<bounds[i+1]; j++)); do
    test -s "$src/dynmat.1.$j.xml"
    cp "$src/dynmat.1.$j.xml" "$dest/"
  done
done
ph_input recovery recovered.dyn .true. 1 "$nirr" >recover.in
(
  unset "${!QE_DCU_@}" QE_FFTW_ESTIMATE ROCBLAS_DEFAULT_ATOMICS_MODE
  "${step[@]}" -n"$groups" -c1 "$CPU_BIN/ph.x" "${one[@]}" -in recover.in >recover.out 2>&1
)
grep -q 'JOB DONE.' recover.out
test -s recovered.dyn
```

On the DCU path, use [the checker](check_gamma_collect.py) from the
source tree. From the run directory:

```sh
python3 "$QE_SRC/PHonon/check_gamma_collect.py" part0.dyn recovered.dyn
```

This compares real and imaginary components and signed frequencies to
one printed unit (eight and six decimal places). It checks assembly only.
Independently compare CPU and DCU SCF observables,
all partial components, stopping residuals, iteration counts, the final
Cartesian matrix and signed frequencies from the `.dyn` files.

## What the measurements support

Time from PW launch through assembly, including staging, launches and
partial checks. Use new directories, unchanged input and pseudopotentials,
the same precision and thresholds, and disclose failed runs. The measured
integration included an additional disabled projector experiment.

| Independent cold starts | Time (s) | Mean (s) |
|---|---|---:|
| 16 groups × 4 MPI ranks | 254.201, 252.842, 254.203 | 253.749 |
| One BW1000 | 136.811, 134.521, 138.320 | 136.551 |

The ratio of means was **1.858×** for this case. The nine comparisons
from three runs per side passed the per-irrep limits (maximum absolute
error `1e-5`, RMS `1e-7`) with identical iteration counts and frequency
signs. The largest frequency difference was 0.010532 cm⁻¹ (limit 1 cm⁻¹).
Only **3/9** met the additional `1e-6` Cartesian component limit. The
maximum was `2.38e-6` across devices and `1.67e-6` between CPU runs.
If that tighter limit is required, this configuration has not passed.
The three DCU runs produced byte-identical charge densities, wavefunctions,
partial XML and final matrices. Recheck on each new case and software stack.

### Optional I/O setting

In a separate single-DCU comparison, the only change was `reduce_io`
in the PH workers. We alternated the order (on/off, off/on, on/off).

| `reduce_io` | Full cold starts (s) | Mean (s) | Mean PH (s) | Highest worker RSS |
|---|---|---:|---:|---:|
| Default | 135.226, 135.806, 137.343 | 136.125 | 117.421 | 4.70 GiB |
| `.true.` | 130.498, 132.312, 132.050 | 131.620 | 112.829 | 5.77 GiB |

All three pairs improved, reducing mean elapsed time by **3.31%**.
PH host CPU time fell from 522 to 479 core-seconds per run. RSS is the
largest per-process value reported by GNU `time`; size the allocation
for all workers and scratch space. All six runs reproduced the original
device charge density, wavefunctions, 45 XML partials and final matrix
byte for byte. The tighter Cartesian check against the original three
CPU runs still passed only 3/9 comparisons with `reduce_io` enabled.
Two further CPU trials using reduced I/O shared their node with other
workloads and were excluded from timing. The 3.31% improvement compares
the two DCU configurations; a matched reduced-I/O CPU ratio is unavailable.

### Optional sparse FFT for the response operator

For a single-rank PH worker, set `QE_PH_COLUMN_FFT=1` in its environment
to try a sparse local-potential transform. Leave it unset for the reference.
Only the literal `1` enables it. The test configuration uses FP64,
`QE_DCU_CG=1`, gfx936 and DTK 26.04. The path requires a 72 × 72 × 72
response grid, a nonempty occupied subspace and at most 36 occupied
input planes along the third axis. Other cases use the ordinary 3-D plan.
Keep the physical grid and cutoffs fixed when comparing runs.

The inverse transform packs the occupied planes before the in-plane FFT.
The last pass multiplies by the potential on the full grid. The forward
transform computes its final dimension only along columns used in the
output. Each worker checks the rounding of both transforms on synthetic
input at first use. A failed check aborts the operator; disable the option
and start a fresh process. Results may depend on the FFT library and
compiler. Check all response outputs and work counts against the reference.

With `QE_ENABLE_TEST=ON` and `QE_DCU_CG=ON`, build `qe_dcu_column_check`
and run it on one visible device with `QE_DCU_RESPONSE_TRACE=1`.
It compares six pairs of synthetic solves with a known Fourier potential.
The six `QE_PH_COLUMN_FFT mode=` lines should report `1 1 0 0 0 1` in
order, including the 37-plane fallback and invalid setting. The ordinary
CG regression `qe_dcu_cg_check` covers small noncubic grids separately.

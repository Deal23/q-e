# Experimental scalar Gamma response on HIP

This is a development record for a single fixed-ion, scalar PBE ultrasoft
case. It covers one SCF, all 44 irreducible representations at Gamma and
assembly of 66 signed modes. It does not measure a dispersion grid, EPC,
relaxation or molecular dynamics. Use an independent CPU reference for each
new input. No material input files, pseudopotentials or scheduler logs are
distributed here.

## Source checkpoints and build

The timing used **two builds**: `e69fc8c4` for PW and `e6d35ecf` for PH.
Use separate trees and library search paths; do not mix their HIP libraries.
Those historical revisions cache projectors unconditionally. Use them only
in fresh processes with fixed atoms, cell, G vectors and pseudopotentials.
The following safety change makes this cache opt-in via
`QE_DCU_FIXED_PROJECTORS=1`. Never set it for moving ions or variable cells.

Test environment: GNU 11.4, CMake 3.31, Open MPI 4.1, FFTW 3.3.11,
OpenBLAS 0.3.33, DTK 26.04, one gfx936 device. Configure the local HIP
compiler, ROCm root, FFTW and BLAS paths before using these options:

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DQE_CLOCK_SECONDS=ON \
  -DQE_ENABLE_MPI=ON -DQE_ENABLE_OPENMP=ON -DQE_FFTW_INTERNAL=OFF \
  -DBLA_VENDOR=OpenBLAS -DCMAKE_HIP_ARCHITECTURES=gfx936 \
  -DQE_DCU_VLOC=ON -DQE_DCU_CG=ON -DQE_DCU_LR_GRID=ON \
  -DQE_DCU_AUG=ON -DQE_DCU_BAND_RHO=ON -DQE_DCU_VXC=ON \
  -DQE_DCU_DAVIDSON=ON -DQE_DCU_AUG_STREAM=OFF -DQE_DCU_FFT_STICKS=OFF
cmake --build build --target qe_pw_exe qe_phonon_ph_exe
```

The Davidson code is compiled but disabled at runtime. The stream checker
is a build artifact only for this configuration. Keep the workstation's
rocBLAS library selection consistent across runs. Check the actual device
and execution markers; a build alone does not establish device execution.

* PW: one process, four threads. Enable `QE_DCU_VLOC`, `QE_DCU_AUG`,
  `QE_DCU_BAND_RHO`, `QE_DCU_BAND_ALL`, `QE_DCU_AUG_STRESS_DY_DEVICE` and
  `QE_DCU_VXC` with value `1`. Disable `QE_DCU_DAV`, `QE_DCU_AUG_STREAM`
  and `QE_DCU_AUG_STRESS_HOSTDY`. Save the final XML, forces and stress.
* PH: clear PW-specific switches. Use eight independent singleton processes,
  each bound to one physical core, with one thread and a private copy of the
  same fresh SCF save directory. Each sees the same one device. Use `-nk 1
  -ntg 1 -ndiag 1`, `tr2_ph=1d-13`, no recovery, no ASR, no electric field,
  and one Gamma q point. Split irreps at `[1,7,14,19,26,32,37,41,45]`
  (right endpoint excluded). Keep all partial XML files.
* Enable `QE_DCU_VLOC`, `QE_DCU_LR_GRID`, `QE_DCU_DRHO_RESIDENT` and
  `QE_DCU_DRHO_DEFER_END`. Enable `QE_DCU_` switches for `CG`, `DGRAD`,
  `DVQPSI`, `D2ION`, `SYM`, `PULAY`, `DVANQQ`, `NEWDQ`, `LR_AUG` and
  `DVLOCALL`, including their `_STRICT` switches and supported `_TRACE`
  diagnostics. Set `QE_DCU_DRHO_STRICT=1`. Enable `QE_PH_CORE_GPU_DOT`,
  `QE_PH_LDOS_QGM_CACHE`, `QE_PH_QGM_LAZY`, `QE_PH_DVLOC_CACHE` and
  `QE_PH_LDOS_DCU`; use per-worker local scratch for `QE_PH_PRD_DIR`.
* Verify identical patterns and unique complete coverage. Collect irrep zero
  from worker zero and all 44 partials in order. Run CPU `ph.x` with eight
  ranks and `recover=.true.` for assembly. Include startup, copies, checks
  and assembly in the cold timer. Never score a partial screen or fallback.

## Measurement limits

Three valid complete runs took 137.1564, 141.1221 and 137.9029 s (mean
138.7271 s). The fixed 64-core timing was 607.8400 s. The best timing ratio
was **4.432**. All partials passed the independent CPU eight-singleton
reference (maximum absolute error <= 1e-5 and maximum RMS <= 1e-7).
The reported signed frequencies agreed at the printed summary precision.

**Open numerical discrepancy:** the 64-core parallel reference differs from
the singleton layout by up to 0.18085 in partial 33 and 211.2 cm^-1 in the
signed frequency summary (mode 13). The CPU64 time is a timing baseline
only. Numerical equivalence to that layout is unresolved. Recheck this
before using the results for physical conclusions.

## Optional in-process assembly

With `QE_DCU_LR_GRID` compiled, the first PH worker can collect the other
workers' XML partials before the usual `dynmatrix_new` call. This avoids a
second initialization of PH. The default path is unchanged when
`QE_PH_COLLECT_SIZE` is unset or `0`.

1. Create a fresh, private working directory shared by all workers. Use the
   same prefix, SCF data and physical input in each worker. Assign distinct
   `outdir` and `fildyn` paths. Keep those directories until all workers exit.
2. Run one MPI process per worker. Set `QE_PH_COLLECT_SIZE` to the worker
   count and `QE_PH_COLLECT_RANK` to the zero-based worker index. Set
   `start_irr` and `last_irr` explicitly in each input. In worker order the
   ranges must cover `1..nirr` once, without gaps. Use only the single-Gamma
   configuration described above; exclude Gamma-only electronic shortcuts.
3. Require every worker to exit successfully. Worker zero uses its own
   irrep-zero contribution, then reads the remaining partials in increasing
   order. It checks the displacement patterns and writes the complete
   matrix to its own `fildyn`. Each peer has a nominal 120 s wait limit.
   Never reuse the directory: `.ph-collect-*` records are single-use.
4. For validation, independently run stock CPU recovery using the same XML
   as described above. Compare the two text `.dyn` outputs:

   ```sh
   python3 PHonon/check_gamma_collect.py worker0.dyn recovered.dyn
   ```

   This checks real and imaginary matrix components and signed frequencies
   to one printed unit (eight and six decimal places, respectively). It
   does not compare eigenvectors or verify the original SCF. A separate
   CPU reference remains necessary to check the response calculation.

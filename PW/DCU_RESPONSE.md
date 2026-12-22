# Experimental single-device scalar static response

This port is opt-in. It does **not** change the meaning of QE's general GPU flags or accelerate every calculation. It builds on [the whole-grid local-potential backend](DCU_VLOC.md). Configure a host Fortran/MPI/OpenMP build with `QE_GPU` empty and the following CMake switches, in addition to the HIP architecture and toolchain for the device:

```
-DQE_DCU_VLOC=ON -DQE_DCU_CG=ON -DQE_DCU_LR_GRID=ON -DQE_ENABLE_TEST=ON
```

HIP, hipFFT, rocFFT and rocBLAS development packages are required for this combination. All three runtime switches are independent and default to disabled. Build the two frontends and standalone checks, then **inside a bound allocation with exactly one visible device** run:

```sh
cmake --build BUILD --target qe_pw_exe qe_phonon_ph_exe qe_dcu_vloc_check qe_dcu_cg_check qe_dcu_grid_check
BUILD/bin/qe_dcu_vloc_check && BUILD/bin/qe_dcu_cg_check && BUILD/bin/qe_dcu_grid_check
export QE_DCU_VLOC=1 QE_DCU_CG=1 QE_DCU_LR_GRID=1
export QE_DCU_VLOC_TRACE=1 QE_DCU_CG_TRACE=1 QE_DCU_CG_STATS=1
BUILD/bin/pw.x -in scf.in
BUILD/bin/ph.x -in ph.in
```

`scf.in` and `ph.in` must use matching scratch/prefix settings. A Γ **perturbation** can act on ordinary complex electronic k points; do not use a Γ-only packed electronic layout. The static CG path is limited to ordinary nonmagnetic scalar NC/USPP local or semilocal DFT with the supported functional, an entire unpadded smooth FFT box on one rank, and one band group. Unsupported physics/layouts follow the stock code. An error after committing to the HIP solver is fatal, not a request to redo a partially written calculation on the CPU. CPU-only builds do not need these libraries.

* `QE_DCU_CG=1` runs an entire preconditioned Sternheimer solve. It uses QE's prepared k+G order, potential, kinetic energy, per-atom beta/D/Q blocks, source eigenvalues, occupied target orbitals and preconditioner. `S=I+BQB†`, `U=S Eocc`; the operator includes both `B(D−εQ)B†` and `α U U†`. NC has zero Q, not zero D. Complex wavefunctions, residuals, directions, FFT grids and projector intermediate results stay on the device between iterations. The host controls convergence with small per-band records, including the changing set of active bands. Physics inputs are refreshed on solve boundaries; pointer identity is not a cache key for numerical values.
* `QE_DCU_LR_GRID=1` handles the complex perturbing potential and smooth response-density FFT products on eligible Γ-phonon calls. It does not replace augmentation-density code. A `QE_DCU_GRID executed=dpot` or `executed=drho` line is emitted only after a nonempty download. The perturbing potential can be complex; density products keep the reference conjugation and band order.
* `QE_DCU_CG_TRACE=1` reports a nontrivial converged solve after the solution download and operator cleanup. `QE_DCU_CG_STATS=1` reports solve/operator counts, in-loop scalar/control bytes (not total process transfers), host duration including GPU work, elapsed norm-return waits, and process user CPU time during solver intervals. These are not GPU-idle counters. `QE_DCU_RESPONSE_TRACE=1` adds operator diagnostics. PW and PH are **separate processes**: no device cache spans the scratch-file handoff.

For science and timings, run a fresh CPU reference with identical inputs/UPFs, cutoffs, electronic mesh, precision and convergence. Check convergence, energy/forces/stress, the unmodified dynamical matrix and signed frequencies. Compare complete host wall times (including startup, data movement, I/O and synchronization); record actual host affinity and user+system CPU seconds. Synthetic or isolated kernel rates are not a guarantee of end-to-end speedup.

**Validation status (experimental).** On a single `gfx936` device the independent dense-CG and direct-DFT grid checks passed (12 and 13 cases); the original 9-case local-potential check also passed. In the two-atom scalar Si regression, all 240 timed static solves in each of the one- and four-host-core trials completed on the device, along with both grid operations. All six signed frequencies were computed. A strict `1e-6 Ry/bohr²` raw force-constant component gate was **not** met across all comparisons, including between CPU reference trials; do not treat this as production DFPT qualification. Neither a tenfold end-to-end speedup over a 64-core CPU nor the absence of a host bottleneck is established.

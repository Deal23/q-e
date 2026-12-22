# Experimental whole-grid HIP local-potential operator

This opt-in CMake backend accelerates the scalar, complex-k `vloc_psi_k_acc` shared by PW and linear response. It is not the general QE GPU implementation. Build with `-DQE_DCU_VLOC=ON -DCMAKE_HIP_ARCHITECTURES=<device>` and HIP, rocFFT and hipFFT CMake packages. Use a host Fortran/MPI toolchain, leave `QE_GPU` empty and disable `QE_DCU_FFT_STICKS` and GPU-aware MPI. CMake needs a HIP-capable clang for `CMAKE_HIP_COMPILER` (not a GFortran replacement). The ordinary CPU build and makefiles do not need HIP. E.g.:

```
cmake --build BUILD --target qe_pw_exe qe_phonon_ph_exe qe_dcu_vloc_check
# Run only inside a correctly bound allocation with one visible device per rank:
BUILD/bin/qe_dcu_vloc_check
QE_DCU_VLOC=1 QE_DCU_VLOC_TRACE=1 BUILD/bin/pw.x -in scf.in
QE_DCU_VLOC=1 QE_DCU_VLOC_TRACE=1 BUILD/bin/ph.x -in ph.in
```

The check target requires `QE_ENABLE_TEST=ON`. Even in a HIP-capable build the runtime default is **off**. `QE_DCU_VLOC=0` selects the unmodified host reference on the same executable. For the HIP path, allocate a whole, unpadded FFT mesh per FFT group (one rank per group; independent k pools can each own a mesh). Gamma-only electronic packing, noncollinear spinors, task groups and distributed FFT descriptors use the original path. A Gamma *phonon* can use complex electronic k points and hit the accelerator. A global `GPU acceleration` message is not an execution test.

A band tile uses one buffer for scatter/zeros → inverse 3D complex FFT → multiplication by the real local potential → forward FFT → normalized gather/add. The intermediate dense wave grid stays on device; the map, potential and compact input/output coefficients still cross the host boundary. For each grid, at most eight band-tile plans reuse a single stream and a shared FFT work area so contraction of the active Krylov band set does not force replanning on every change. Trace mode also reports each `plan_created` event (not an execution marker). Fresh map/potential values are uploaded on every call even when host addresses match. `hpsi` is accumulated, and its padding is not overwritten. Backend errors stop the calculation; replay on the CPU after a partial accumulation would give a wrong result. `QE_DCU_VLOC_TRACE=1` reports a completed download and the actual device arch. The additional `response=ch_psi_all completed` marker identifies a successful application *inside* linear response, not just a preparatory SCF. Compare complete, fresh PW and PH runs: signed modes, dynamical matrices and wall time including transfers and all CPU work.

Other terms of H/S, the CG iteration and reductions, MPI, I/O, and spectral postprocessing are **not** ported by this switch. A kernel benchmark alone cannot establish a whole-workflow speedup. Separate opt-ins for [device-resident static response and perturbation/density FFTs](DCU_RESPONSE.md) extend this path.

# FFTXlib

Implements real space grid parallelization of FFT and task groups. 

## FFTW3 planning

The scalar FFTW3 backend uses `FFTW_MEASURE` by default. For repeatability
checks, set `QE_FFTW_ESTIMATE=1` on every rank before starting the program.
This requests `FFTW_ESTIMATE` for new plans and avoids choosing algorithms
by timing them at startup. Cached plans keep their original settings.
Other values use the default.

This setting applies to the external FFTW3 backend only. FFT performance
can change, and other libraries or parallel reductions can still introduce
run-to-run differences. Compare independent runs with the same input,
thread count, rank layout and library versions.

## Testing and Benchmarking

This library also provides a testing and timing code to asses the performance of your FFT, estimate the
scalability and the optimal parameters for your simulation.

To compile the test program, once you have properly configure QE within a parallel environment,
go inside the directory FFTXlib and type:

    make TEST

Then you can run your FFT tests using command like:

    mpirun -np 4 ./fft_test.x -ecutwfc 80 -alat 20  -nbnd 128 -ntg 4

Command line arguments:

    -ecutwfc  Plane wave energy cut off
    -alat     Lattice parameter (for hard coded lattice structure)
    -nbnd     Number of bands (fft cycles)
    -ntg      Number of task groups
    -av1  x y z    First lattice vector, in atomic units. N.B.: when using -av1, -alat is ignored!
    -av2  x y z    Second lattice vector, in atomic units. N.B.: when using -av2, -alat is ignored!
    -av3  x y z    Third lattice vector, in atomic units. N.B.: when using -av3, -alat is ignored!
    -kmax kx ky kz    Reciprocal lattice vector inside the BZ with maximum norm. Used to calculate max(|G+K|). (2pi/a)^2 units.

A python script to extract the parameters from an output file of pw.x is also available. Example usage:

    $ python gen_test_params.py a_pw_output
    To analize performances run with:
    mpirun -np X ./fft_test.x -ntg Y -ecutwfc 36.7500 -ecutrho 147.0000 -av1 36.6048 0.0 0.0 -av2 -18.3024 31.70067192 0.0 -av3 0.0 0.0 18.3024 -nbnd 400 -gamma .true.

Replace `X` and `Y` with appropriate values for your simualtion.
    
## Experimental host-staged hipFFT sticks (CMake, opt-in)

`-DQE_DCU_FFT_STICKS=ON -DQE_FFTW_INTERNAL=ON` replaces only host `cft_1z` with batched double-complex hipFFT via the HIP host runtime. Keep `QE_GPU` and `QE_GPU_ARCHS` empty; this is **not** a switch for device-resident PW/PH, HIP-aware MPI, the full 3-D or 2-D FFT, or non-FFT linear algebra. A host C++ compiler and the HIP and hipFFT CMake packages are required only when enabled. Untouched internal FFTW is the matching CPU reference (`-DQE_DCU_FFT_STICKS=OFF`). The Makefile build is unchanged. Use separate source-compatible build directories, never an in-use restart tree.

* The backend stages host buffers on each call. The active stick length, batch count and padded leading dimension key one bounded plan and buffer per process. Forward scaling and padded outputs follow the internal FFTW implementation. MPI transposes remain on the host. Several different grid sizes may repeatedly displace this first-stage cache; performance is an empirical question.
* Every accelerator rank must see exactly one device; when testing multiple ranks the scheduler must bind each to a distinct physical device. No implicit selection by global rank, no silent CPU fallback. Setting `QE_DCU_FFT_TRACE=1` prints the first successfully executed, synchronized and copied-back transform including the device architecture. A linked library alone is not evidence of offload.
* In each test-enabled build run `cmake --build BUILD --target qe_fft_sticks_check qe_fft_sticks_bench`. `ctest --test-dir CPU_BUILD -R '^fft_sticks_cpu$'` needs no device. Run `ctest --test-dir HIP_BUILD -R '^fft_sticks_hip$'` only with an allocated device. Both compare to an independent direct DFT, check the working array, signed normalization, guards/padding, plan changes and a zero-size batch. On the **same allocated node**, run both versions of `bin/qe_fft_sticks_bench`; times are host wall times per forward/backward pair including copies, reporting the first pair separately from the median of seven warm batches. This is not an end-to-end QE benchmark.
* Serial/non-distributed transforms may call `cfft3d/cfft3ds` without entering the new code. Demand an execution trace and equivalent energies/forces and Γ dynamical matrices in genuinely distributed PW/PH before drawing a speedup or accuracy conclusion. Test a fixed geometry and signed optical frequencies, not an interrupted checkpoint made by another binary.

A separate [whole-grid HIP local-potential path](../PW/DCU_VLOC.md) batches the inverse FFT, real-space potential and forward FFT on-device. It is an alternative to the staged sticks above, not a flag for all of PW/PH.

## Files
Compile time parameters:

    fft_param.f90

Descriptor types:

    stick_base.f90
    fft_types.f90
    fft_smallbox_type.f90

Parallel execution routines:

    fft_interfaces.f90 fft_fwinv.f90
      fft_parallel.f90
        scatter_mod.f90
          tg_gather.f90
      fft_interpolate.f90
      fft_smallbox.f90

Low level library wrappers:

    fft_scalar.f90
    fft_scalar.DFTI.f90
    fft_scalar.ESSL.f90
    fft_scalar.FFTW.f90 fftw_interfaces.f90
      fft_stick.c fftw.c fftw_dp.c fftw_sp.c fftw_dp.h fftw.h fftw_sp.h konst.h
    fft_scalar.FFTW3.f90
    fft_scalar.SX6.f90

Misc. helper routines:

    fft_ggen.f90
    fft_error.f90
    fft_helper_subroutines.f90
    fft_support.f90

Tests:

    test.f90


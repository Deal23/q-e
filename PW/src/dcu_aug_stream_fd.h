/* SPDX-License-Identifier: GPL-2.0-only */
#ifndef QE_DCU_AUG_STREAM_FD_LAUNCH_H
#define QE_DCU_AUG_STREAM_FD_LAUNCH_H
#include <hip/hip_runtime.h>
// All arrays are on the one context's device. No copies, allocation or fence.
extern "C" hipError_t qe_aug_stream_fd_launch(hipStream_t stream, int first, int live,
        int pitch, int lmax, int ny, const double *g, const double *gg, double *dy, unsigned *fault);
#endif

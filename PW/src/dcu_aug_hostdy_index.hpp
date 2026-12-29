/* SPDX-License-Identifier: GPL-2.0-only
 * Shared index mapping for the host-dY finite preflight and its host-only
 * exhaustive coverage test. This header contains no arithmetic contraction.
 */
#ifndef QE_DCU_AUG_HOSTDY_INDEX_HPP
#define QE_DCU_AUG_HOSTDY_INDEX_HPP

#if defined(__HIPCC__) || defined(__HIP__)
#define QE_HOSTDY_INDEX_FUNC __host__ __device__ __forceinline__
#else
#define QE_HOSTDY_INDEX_FUNC inline
#endif

namespace qe_aug_hostdy {
QE_HOSTDY_INDEX_FUNC int live_index(int direction, int harmonic, int local, int ny, int pitch) noexcept
{
    // Device tile layout: direction plane, then harmonic row, then local G.
    return (direction*ny+harmonic)*pitch+local;
}
} // namespace qe_aug_hostdy
#undef QE_HOSTDY_INDEX_FUNC
#endif

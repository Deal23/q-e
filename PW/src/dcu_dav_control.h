/* SPDX-License-Identifier: GPL-2.0-only */
#ifndef QE_DAV_CONTROL_H
#define QE_DAV_CONTROL_H
#include <algorithm>
#include <cmath>

// Exact R4 active-root rule, shared by the device path and the host policy test.
// Every root is retested, including previously converged roots. The comparison
// is intentionally strict: delta == tolerance means still active.
inline int qe_dav_update_active(int roots, const double *e, const double *previous,
                                const int *btype, double ethr, double *next, int *active)
{
    int count = 0;
    for (int i = 0; i < roots; ++i) {
        const double tol = btype[i] == 1 ? ethr : std::max(ethr * 5.0, 1.0e-5);
        if (!(std::abs(e[i] - previous[i]) < tol)) active[count++] = i;
        next[i] = e[i];
    }
    return count;
}
#endif

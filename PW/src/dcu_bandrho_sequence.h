// SPDX-License-Identifier: GPL-2.0-only
// Ordered, host-testable policy for the resident smooth-charge sequence.
// This header performs no HIP calls and makes no numerical claims.
#ifndef QE_DCU_BANDRHO_SEQUENCE_H
#define QE_DCU_BANDRHO_SEQUENCE_H

#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
#include <type_traits>
#include <vector>

namespace qe_dcu_bandrho {

struct Shape {
    int nx = 0, ny = 0, nz = 0, n = 0;
    friend bool operator==(const Shape &a, const Shape &b) {
        return a.nx == b.nx && a.ny == b.ny && a.nz == b.nz && a.n == b.n;
    }
};

inline bool valid_shape(int nx, int ny, int nz, Shape &s) {
    if (nx <= 0 || ny <= 0 || nz <= 0) return false;
    if (nx > std::numeric_limits<int>::max() / ny) return false;
    const int xy = nx * ny;
    if (xy > std::numeric_limits<int>::max() / nz) return false;
    s = {nx, ny, nz, xy * nz};
    return true;
}

// Extent validation shared by the real backend and the host fake. The active
// PW rows are [0,npw); lda may be larger and all pitch padding must remain
// untouched. band_bytes is the exact readable extent, not bands*pitch.
inline bool step_extent(int lda, int npw, int bands, std::size_t &pitch,
                        std::size_t &pw_bytes, std::size_t &weight_bytes,
                        std::size_t &band_bytes) {
    if (lda < npw || npw < 0 || bands <= 0) return false;
    pitch = std::size_t(lda) * 2 * sizeof(double);
    pw_bytes = std::size_t(npw) * 2 * sizeof(double);
    weight_bytes = std::size_t(bands) * sizeof(double);
    const std::size_t max = std::size_t(std::numeric_limits<std::ptrdiff_t>::max());
    if (pitch && std::size_t(bands - 1) > (max - pw_bytes) / pitch) return false;
    band_bytes = std::size_t(bands - 1) * pitch + pw_bytes;
    return true;
}

inline bool overlaps(const void *a, std::size_t na, const void *b, std::size_t nb) {
    const auto x = reinterpret_cast<std::uintptr_t>(a), y = reinterpret_cast<std::uintptr_t>(b);
    return x <= y ? y - x < na : x - y < nb;
}

// Stable host ownership for one accepted k. The caller may overwrite evc/map/
// weights immediately after step returns: asynchronous H2D reads these copies,
// which remain alive until the sequence end/decline fence. PW is packed, so
// pitch padding is neither copied nor retained.
template<class Complex>
struct HostStage {
    std::vector<int> map;
    std::vector<double> weights;
    std::vector<Complex> pw;
    std::size_t h2h_bytes = 0;

    template<class PwComplex>
    void capture(int lda, int npw, int bands, const int *map1,
                 const PwComplex *psi, const double *weights_in) {
        static_assert(sizeof(Complex) == 2*sizeof(double), "expected complex(DP) layout");
        static_assert(std::is_trivially_copyable<Complex>::value, "host staging requires trivial complex copy");
        const std::size_t pitch = std::size_t(lda)*sizeof(Complex);
        const std::size_t width = std::size_t(npw)*sizeof(Complex);
        map.assign(map1, map1 + npw);
        weights.assign(weights_in, weights_in + bands);
        pw.resize(std::size_t(npw)*std::size_t(bands));
        const char *src = reinterpret_cast<const char *>(psi);
        for (int b = 0; b < bands; ++b)
            std::memcpy(reinterpret_cast<char *>(pw.data()) + std::size_t(b)*width,
                        src + std::size_t(b)*pitch, width);
        h2h_bytes = map.size()*sizeof(int) + weights.size()*sizeof(double) + pw.size()*sizeof(Complex);
    }

    bool same(const HostStage &other) const {
        return map == other.map && weights == other.weights && pw.size() == other.pw.size() &&
               (pw.empty() || std::memcmp(pw.data(), other.pw.data(), pw.size()*sizeof(Complex)) == 0);
    }
};

struct SequenceState {
    enum class Closed { never, complete, declined, incomplete, fatal };
    bool active = false;
    bool poisoned = false;
    std::uint64_t token = 0;
    std::uint64_t next_ik = 1;
    std::uint64_t completed = 0;
    std::uint64_t nks = 0;
    Shape shape{};
    int spin = 0;
    const double *host_rho = nullptr;
    std::size_t rho_bytes = 0;
    Closed closed = Closed::never;

    const char *closed_name() const {
        switch (closed) {
            case Closed::never: return "never";
            case Closed::complete: return "complete";
            case Closed::declined: return "declined";
            case Closed::incomplete: return "incomplete";
            case Closed::fatal: return "fatal";
        }
        return "unknown";
    }

    void poison() {
        poisoned = true;
        active = false;
        closed = Closed::fatal;
    }

    bool begin(int nx, int ny, int nz, std::uint64_t count, int spin_in,
               const double *rho, std::uint64_t &token_out) {
        Shape proposed{};
        if (poisoned || active || !token_out_ok(token_out) || count == 0 ||
            count > std::uint64_t(std::numeric_limits<int>::max()) ||
            spin_in < 1 || spin_in > 2 || !rho || !valid_shape(nx, ny, nz, proposed))
            return false;
        // One process-wide cache is serialized by its mutex. Token zero is
        // reserved for Fortran's "no sequence" value.
        static std::uint64_t serial = 0;
        token = ++serial;
        if (!token) token = ++serial;
        token_out = token;
        next_ik = 1;
        completed = 0;
        nks = count;
        shape = proposed;
        spin = spin_in;
        host_rho = rho;
        rho_bytes = std::size_t(shape.n) * sizeof(double);
        closed = Closed::never;
        active = true;
        return true;
    }

    // Preflight only: a successful return does not advance the sequence.
    bool step_matches(std::uint64_t candidate, std::uint64_t ik, int nx, int ny,
                      int nz, int spin_in) const {
        Shape proposed{};
        return active && !poisoned && candidate == token && ik == next_ik &&
               ik <= nks && spin_in == spin && valid_shape(nx, ny, nz, proposed) &&
               proposed == shape;
    }

    void step_queued() {
        ++completed;
        ++next_ik;
    }

    // A declined step closes the sequence. The backend must publish the
    // completed prefix before returning to stock QE; no completed k is replayed.
    bool decline_active() {
        if (!active) return false;
        active = false;
        closed = Closed::declined;
        return true;
    }

    // End always closes a matching active sequence, even when incomplete, so
    // the caller can publish the prefix and continue with stock QE. A bad token
    // closes nothing and is rejected by the backend without a transfer.
    bool end(std::uint64_t candidate, bool &incomplete) {
        if (!active || poisoned || candidate != token) return false;
        incomplete = completed != nks;
        active = false;
        closed = incomplete ? Closed::incomplete : Closed::complete;
        return true;
    }

private:
    // The output token is intent(out) at the C ABI. Nonzero input is rejected
    // by the C wrapper; this helper keeps the policy header independent of API
    // argument declarations while documenting that rule.
    static bool token_out_ok(std::uint64_t &out) {
        if (out != 0) return false;
        return true;
    }
};

} // namespace qe_dcu_bandrho
#endif

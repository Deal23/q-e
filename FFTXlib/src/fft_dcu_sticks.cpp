/* SPDX-License-Identifier: GPL-2.0-only
 * This file is distributed under the terms of the GNU General Public License.
 * See the file `License' in the root directory of Quantum ESPRESSO.
 */

#if !defined(__HIP_PLATFORM_AMD__)
#error "Build the DCU FFT backend with the DTK HIP host headers for __HIP_PLATFORM_AMD__."
#endif
#include <hip/hip_runtime_api.h>
#include <hipfft/hipfft.h>

#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <limits>
#include <mutex>

namespace {

// QE complex(DP) is passed by address as interleaved real/imaginary doubles.
// Never dereference host storage as a (potentially over-aligned) HIP type.
static_assert(sizeof(double) == 8 && sizeof(hipfftDoubleComplex) == 2 * sizeof(double),
              "DCU Z2Z requires interleaved complex binary64 storage");

int error(const char *message)
{
    std::fprintf(stderr, "qe_dcu_fft_z: %s\n", message);
    return 1;
}

bool hip_ok(hipError_t status, const char *operation)
{
    if (status == hipSuccess) return true;
    const char *why = hipGetErrorString(status);
    std::fprintf(stderr, "qe_dcu_fft_z: %s: HIP status %d (%s)\n",
                 operation, static_cast<int>(status), why ? why : "unknown");
    return false;
}

bool fft_ok(hipfftResult status, const char *operation)
{
    if (status == HIPFFT_SUCCESS) return true;
    std::fprintf(stderr, "qe_dcu_fft_z: %s: hipFFT status %d\n",
                 operation, static_cast<int>(status));
    return false;
}

bool select_device()
{
    int count = 0;
    if (!hip_ok(hipGetDeviceCount(&count), "hipGetDeviceCount")) return false;
    if (count != 1) {
        std::fprintf(stderr, "qe_dcu_fft_z: expected exactly one visible DCU per rank; got %d. "
                     "The launcher must bind a distinct DCU to each accelerator rank.\n", count);
        return false;
    }
    // A process-local ordinal after binding, NOT a rank-to-device policy.
    // HIP's current device is thread-local, even though the cache is shared.
    return hip_ok(hipSetDevice(0), "hipSetDevice");
}

struct Cache {
    std::mutex mutex;
    hipfftHandle plan = nullptr;
    void *data = nullptr;
    int nsl = 0, nz = 0, ldz = 0;
    bool disabled = false;
    bool registered = false;
    bool first_call_reported = false;

    // Called under the mutex, on the selected device. Also used after partial
    // planning or execution failures: never destroy work that may be in flight.
    bool clear()
    {
        nsl = nz = ldz = 0;
        if (!plan && !data) return true;
        if (!hip_ok(hipDeviceSynchronize(), "hipDeviceSynchronize during cache cleanup")) {
            disabled = true; // Quarantine this one entry; do not reuse or grow it.
            return false;
        }
        bool ok = true;
        if (plan) {
            const hipfftHandle old = plan;
            plan = nullptr; // A failed destroy need not leave a valid handle.
            ok = fft_ok(hipfftDestroy(old), "hipfftDestroy");
        }
        if (data) {
            void *old = data;
            data = nullptr;
            if (!hip_ok(hipFree(old), "hipFree")) ok = false;
        }
        if (!ok) disabled = true;
        return ok;
    }

    int discard_after_error()
    {
        clear(); // Cleanup diagnostics do not mask the original failure.
        return 1;
    }

    // The caller clears the old entry before allocating the new one. Use the
    // two-step form of hipfftPlanMany so the handle is owned even if planning
    // fails. The plan owns its automatically allocated work area in both signs.
    bool build(int sticks, int length, int leading, std::size_t bytes)
    {
        hipfftHandle new_plan = nullptr;
        if (!fft_ok(hipfftCreate(&new_plan), "hipfftCreate")) return false;
        plan = new_plan;
        int n[] = {length}, inembed[] = {leading}, onembed[] = {leading};
        std::size_t work_bytes = 0;
        // Offset in complex elements: stick * leading + z, 0 <= z < length.
        if (!fft_ok(hipfftMakePlanMany(plan, 1, n, inembed, 1, leading,
                                       onembed, 1, leading, HIPFFT_Z2Z, sticks, &work_bytes),
                    "hipfftMakePlanMany")) return false;
        void *buffer = nullptr;
        if (!hip_ok(hipMalloc(&buffer, bytes), "hipMalloc")) return false;
        data = buffer;
        nsl = sticks;
        nz = length;
        ldz = leading;
        return true;
    }
};

Cache &cache()
{
    static Cache entry;
    return entry;
}

void release_cache() noexcept
{
    try {
        Cache &c = cache();
        std::lock_guard<std::mutex> lock(c.mutex);
        if ((c.plan || c.data) && select_device()) c.clear();
    } catch (...) {
        error("exception during cache cleanup at exit");
    }
}

int transform(void *host, int nsl, int nz, int ldz, int isign)
{
    if (nsl < 0 || nz <= 0 || ldz < nz) {
        std::fprintf(stderr, "qe_dcu_fft_z: need nsl >= 0 and ldz >= nz > 0; "
                     "got nsl=%d nz=%d ldz=%d\n", nsl, nz, ldz);
        return 1;
    }
    // Keep ldz*nsl representable for QE's integer slice bounds and check
    // the separate byte extent before any allocation, pitch or copy product.
    if (nsl > std::numeric_limits<int>::max() / ldz)
        return error("ldz*nsl exceeds the QE integer extent");
    const std::size_t elements = static_cast<std::size_t>(ldz) * nsl;
    const std::size_t elem_bytes = sizeof(hipfftDoubleComplex);
    if (elements > std::numeric_limits<std::size_t>::max() / elem_bytes)
        return error("stick buffer byte size overflows size_t");
    if (nsl == 0 || isign == 0) return 0; // No host pointer or HIP runtime needed.
    if (!host) return error("null host array for a nonempty transform");

    Cache &c = cache();
    std::lock_guard<std::mutex> lock(c.mutex);
    if (c.disabled) return error("cache disabled after a previous backend/cleanup failure");
    if (!select_device()) return 1;
    const std::size_t bytes = elements * elem_bytes;
    try {
        if (c.nsl != nsl || c.nz != nz || c.ldz != ldz) {
            if (!c.clear()) return 1;
            if (!c.build(nsl, nz, ldz, bytes)) return c.discard_after_error();
        }

        // Both directions copy only the live part of each stick. In particular,
        // even an FFT which uses device padding as scratch cannot overwrite a
        // byte of host padding. Use synchronous copies for pageable QE memory.
        const std::size_t width = static_cast<std::size_t>(nz) * elem_bytes;
        const std::size_t pitch = static_cast<std::size_t>(ldz) * elem_bytes;
        const auto copy = [&](void *dst, const void *src, hipMemcpyKind kind) {
            return width == pitch ? hipMemcpy(dst, src, bytes, kind)
                                  : hipMemcpy2D(dst, pitch, src, pitch, width, nsl, kind);
        };
        if (!hip_ok(copy(c.data, host, hipMemcpyHostToDevice), "host-to-device stick copy"))
            return c.discard_after_error();
        auto *z = static_cast<hipfftDoubleComplex *>(c.data);
        const int direction = isign < 0 ? HIPFFT_FORWARD : HIPFFT_BACKWARD;
        if (!fft_ok(hipfftExecZ2Z(c.plan, z, z, direction), "hipfftExecZ2Z") ||
            !hip_ok(hipDeviceSynchronize(), "hipDeviceSynchronize after FFT"))
            return c.discard_after_error();

        // Register once, *after* first HIP/hipFFT initialization and execution,
        // so normal exit releases the cache before their first-use finalizers.
        if (!c.registered) {
            if (std::atexit(release_cache) != 0) {
                error("could not register HIP cache cleanup");
                return c.discard_after_error();
            }
            c.registered = true;
        }
        if (!hip_ok(copy(host, c.data, hipMemcpyDeviceToHost), "device-to-host stick copy"))
            return c.discard_after_error();
        if (!c.first_call_reported) {
            // An argv label, LD_LIBRARY_PATH or device count alone is not evidence
            // of execution. Emit only AFTER a synchronized transform and download.
            c.first_call_reported = true;
            const char *trace = std::getenv("QE_DCU_FFT_TRACE");
            if (trace && trace[0] == '1' && trace[1] == '\0') {
                hipDeviceProp_t prop{};
                if (!hip_ok(hipGetDeviceProperties(&prop, 0), "hipGetDeviceProperties"))
                    return c.discard_after_error();
                std::fprintf(stderr, "QE_DCU_FFT executed=hipfftExecZ2Z device=%s arch=%s "
                                     "batch=%d nz=%d ldz=%d\n", prop.name, prop.gcnArchName, nsl, nz, ldz);
            }
        }
        return 0; // The Fortran caller copies/scales c into cout, including tails.
    } catch (...) {
        // A foreign exception leaves the state of an in-progress API call
        // unknown; do not reuse its handles on another invocation.
        c.disabled = true;
        throw;
    }
}

} // namespace

extern "C" int qe_dcu_fft_z(void *host, int nsl, int nz, int ldz, int isign) noexcept
{
    try {
        return transform(host, nsl, nz, ldz, isign);
    } catch (const std::exception &e) {
        return error(e.what());
    } catch (...) {
        return error("unexpected C++ exception");
    }
}

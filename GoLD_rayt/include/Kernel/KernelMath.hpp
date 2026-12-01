#pragma once
/**
 * @file Kernel/KernelMath.hpp
 * @brief Scalar math and vector types for kernel code (CPU and GPU).
 *
 * Float: every operation gives the same bits on the CPU and on the GPU. +, -, *, /, sqrtf and fmaf are correctly rounded
 * on both (the GPU module is built with IEEE division and square root and without implicit fused multiply-adds, as
 * Dr.Jit emits them: an FMA only where kernel code writes kfma). sin and cos are our own float polynomials (ksincos), not
 * the C library's or CUDA's sinf / cosf, which differ in the last bits and, in CUDA, fall back to double for huge angles.
 *
 * Double (CPU only, Kernel/HostDevice.hpp): the C library's functions, so kernel code that mirrors an engine function
 * gives the engine's bits. min / max keep the argument order of std::min / std::max for the same reason.
 */

#include <math.h>
#include <stdint.h>
#include <string.h>
#include <glm/glm.hpp>

#include "Core/RenderMode.hpp"
#include "Kernel/HostDevice.hpp"

namespace rayt::kernel {

    template <class T> using Vec2 = glm::vec<2, T, glm::defaultp>;
    template <class T> using Vec3 = glm::vec<3, T, glm::defaultp>;

    /// What a path carries: R, G, B in the RGB build, the radiance at its four wavelengths in the spectral build (Core/RenderMode.hpp;
    /// the engine's Spectrum). Spec<T> is a path's light, throughput or a material's value in those channels; Vec3 stays for geometry
    /// and for colors that are RGB in both builds (texels, the film).
#if defined(RAYT_SPECTRAL_MODE)
    constexpr int kChannels = 4;
#else
    constexpr int kChannels = 3;
#endif
    template <class T> using Spec = glm::vec<kChannels, T, glm::defaultp>;

    template <class T> RAYT_HD_INLINE constexpr T kPi() { return T(3.14159265358979323846); }
    template <class T> RAYT_HD_INLINE constexpr T kTwoPi() { return T(2) * kPi<T>(); }

    RAYT_HD_INLINE float ksqrt(float x) { return sqrtf(x); }
    RAYT_HD_INLINE float kfma(float a, float b, float c) { return fmaf(a, b, c); }
    RAYT_HD_INLINE float kcopysign(float x, float s) { return copysignf(x, s); }
    RAYT_HD_INLINE float kabs(float x) { return fabsf(x); }
    RAYT_HD_INLINE float kfloor(float x) { return floorf(x); }
    /// sqrt(x^2 + y^2) (the arguments of the lens are far from overflow)
    RAYT_HD_INLINE float khypot(float x, float y) { return sqrtf(x * x + y * y); }

    RAYT_HD_INLINE int32_t kFloatAsInt(float f) {
#if defined(RAYT_GPU_CODE)
        return __float_as_int(f);
#else
        int32_t i;
        memcpy(&i, &f, sizeof(i));
        return i;
#endif
    }
    RAYT_HD_INLINE float kIntAsFloat(int32_t i) {
#if defined(RAYT_GPU_CODE)
        return __int_as_float(i);
#else
        float f;
        memcpy(&f, &i, sizeof(f));
        return f;
#endif
    }

    /**
     * @brief Sine and cosine in float, the same bits on every device.
     *
     * The CEPHES single-precision algorithm (S. L. Moshier), as Dr.Jit implements it for all of Mitsuba's backends
     * (references/src/drjit/include/drjit/math.h): x is reduced by multiples of pi/4 with pi/4 split into three floats
     * (Cody-Waite), then degree-7 / degree-8 polynomials on [-pi/4, pi/4]. Every step is a correctly rounded float
     * operation or an explicit FMA, so the CPU and the GPU agree bit for bit. Error about 1 ulp for |x| < 8192 (Dr.Jit
     * measures at most 6e-8 absolute there); beyond that x is first reduced by 2 pi in float, which loses accuracy but stays
     * finite. NaN and infinity give NaN.
     */
    RAYT_HD_INLINE void ksincos(float x, float& sinOut, float& cosOut) {
        float xa = fabsf(x);
        if (!(xa < 8192.0f)) {
            if (!(xa <= 3.402823466e38f)) { sinOut = cosOut = x - x; return; }   // NaN, +-infinity
            xa = kfma(-6.28318548f, floorf(xa * 0.159154943f), xa);
        }
        // j = nearest even multiple of pi/4 at or below 4|x| / pi rounded up to even: the octant pair of x.
        int32_t j = int32_t(xa * 1.27323954473516269f);
        j = (j + 1) & ~1;
        const float y0 = float(j);
        float y = kfma(-y0, 0.78515625f, xa);
        y = kfma(-y0, 2.4187564849853515625e-4f, y);
        y = kfma(-y0, 3.77489497744594108e-8f, y);
        const float z = y * y;
        float ps = kfma(kfma(-1.9515295891e-4f, z, 8.3321608736e-3f), z, -1.6666654611e-1f) * z;
        float pc = kfma(kfma(2.443315711809948e-5f, z, -1.388731625493765e-3f), z, 4.166664568298827e-2f) * z;
        ps = kfma(ps, y, y);                                  // sin y
        pc = kfma(pc, z, kfma(z, -0.5f, 1.0f));               // cos y
        const bool swap = (j & 2) != 0;                       // odd quadrant: sin and cos trade places
        const float s = swap ? pc : ps, c = swap ? ps : pc;
        const bool negSin = ((j & 4) != 0) != (x < 0.0f);     // sin is odd: the sign of x and the half turn
        const bool negCos = ((j + 2) & 4) != 0;
        sinOut = negSin ? -s : s;
        cosOut = negCos ? -c : c;
    }
    RAYT_HD_INLINE float ksin(float x) { float s, c; ksincos(x, s, c); return s; }
    RAYT_HD_INLINE float kcos(float x) { float s, c; ksincos(x, s, c); return c; }

    /**
     * @brief atan2(y, x) in float, the same bits on every device: Dr.Jit's minimax fit of atan(sqrt(z)) / sqrt(z) on [0, 1]
     *        (references/src/drjit/include/drjit/math.h; about 6e-7 absolute at most), evaluated with explicit FMAs. 0 when x = y = 0.
     */
    RAYT_HD_INLINE float katan2(float y, float x) {
        const float ax = fabsf(x), ay = fabsf(y);
        const float mn = ay < ax ? ay : ax, mx = ax < ay ? ay : ax;
        if (!(mx > 0.0f)) return 0.0f;
        const float s = mn / mx, z = s * s;
        float t = 0.0078613793713198150252f;
        t = kfma(t, z, -0.037006525670417265220f);
        t = kfma(t, z, 0.083863120428809689910f);
        t = kfma(t, z, -0.13486708938456973185f);
        t = kfma(t, z, 0.19881342388439013552f);
        t = kfma(t, z, -0.33326497518773606976f);
        t = kfma(t, z, 0.99999934166683966009f);
        t = t * s;
        if (ay > ax) t = 1.57079632679489661923f - t;
        if (x < 0.0f) t = 3.14159265358979323846f - t;
        return y < 0.0f ? -t : t;
    }

    /// acos(x) in float, the same bits on every device: the CEPHES single-precision algorithm as Dr.Jit implements it (about 1 ulp).
    RAYT_HD_INLINE float kacos(float x) {
        const float xa = fabsf(x);
        const bool big = xa > 0.5f;
        const float x1 = 0.5f * (1.0f - xa);
        const float x3 = big ? x1 : x * x;
        const float x4 = big ? sqrtf(x1) : xa;
        float z = 4.2163199048e-2f;
        z = kfma(z, x3, 2.4181311049e-2f);
        z = kfma(z, x3, 4.5470025998e-2f);
        z = kfma(z, x3, 7.4953002686e-2f);
        z = kfma(z, x3, 1.666675242e-1f);
        z = kfma(z, x3 * x4, x4);
        if (big) {
            const float z2 = z + z;
            return x < 0.0f ? 3.14159265358979323846f - z2 : z2;
        }
        return 1.57079632679489661923f - copysignf(z, x);
    }

    /**
     * @brief exp(x) in float, the same bits on every device: the CEPHES single-precision algorithm as Dr.Jit implements it
     *        (references/src/drjit/include/drjit/math.h): x = g + n log 2 with log 2 split into two floats, a degree-5 polynomial
     *        for e^g on [-log(2)/2, log(2)/2], and 2^n put into the exponent bits. About 1 ulp; 0 below -87.3 (where the result
     *        would leave the normal floats), infinity above 88.7, NaN for NaN.
     */
    RAYT_HD_INLINE float kexp(float x) {
        if (x != x) return x;
        if (x > 88.7228391f) return INFINITY;
        if (x < -87.3365447f) return 0.0f;
        const float n = floorf(kfma(1.44269504088896341f, x, 0.5f));
        float y = kfma(n, -0.693359375f, x);
        y = kfma(n, 2.12194440e-4f, y);
        float p = 1.9875691500e-4f;
        p = kfma(p, y, 1.3981999507e-3f);
        p = kfma(p, y, 8.3334519073e-3f);
        p = kfma(p, y, 4.1665795894e-2f);
        p = kfma(p, y, 1.6666665459e-1f);
        p = kfma(p, y, 5.0000001201e-1f);
        float r = kfma(p, y * y, y + 1.0f);
        int32_t k = int32_t(n);
        if (k > 127) { r = r * 2.0f; k -= 1; }   // 2^128 is not a float: 2 x 2^127
        if (k < -126) return 0.0f;
        return r * kIntAsFloat((k + 127) << 23);
    }

    /**
     * @brief The natural logarithm in float, the same bits on every device: the CEPHES single-precision algorithm as Dr.Jit implements it
     *        (references/src/drjit/include/drjit/math.h): x = m 2^e with m in [1/sqrt(2), sqrt(2)), log(m) = y - y^2 / 2 + y^3 P(y) for
     *        y = m - 1, and e log 2 with log 2 split into two floats. About 1 ulp. -infinity at 0, NaN below 0 and for NaN; subnormal
     *        arguments are scaled into the normal range first.
     */
    RAYT_HD_INLINE float klog(float x) {
        if (!(x > 0.0f)) return x == 0.0f ? -INFINITY : (x - x) / (x - x);   // 0: -infinity; negative or NaN: NaN
        if (x > 3.402823466e38f) return x;                                   // +infinity
        float scaleE = 0.0f;
        if (x < 1.17549435e-38f) { x *= 8388608.0f; scaleE = -23.0f; }       // subnormal: times 2^23
        const int32_t xi = kFloatAsInt(x);
        float e = float(((xi >> 23) & 0xff) - 127) + scaleE;
        float m = kIntAsFloat((xi & 0x007fffff) | 0x3f000000);              // the mantissa in [0.5, 1)
        if (m >= 0.707106781186547524f) { e += 1.0f; m = m - 1.0f; }
        else m = m + m - 1.0f;
        float y = 7.0376836292e-2f;
        y = kfma(y, m, -1.1514610310e-1f);
        y = kfma(y, m, 1.1676998740e-1f);
        y = kfma(y, m, -1.2420140846e-1f);
        y = kfma(y, m, 1.4249322787e-1f);
        y = kfma(y, m, -1.6668057665e-1f);
        y = kfma(y, m, 2.0000714765e-1f);
        y = kfma(y, m, -2.4999993993e-1f);
        y = kfma(y, m, 3.3333331174e-1f);
        const float z = m * m;
        y = y * (m * z);
        y = kfma(e, -2.121944400546905827679e-4f, y);
        float r = m + kfma(-0.5f, z, y);
        return kfma(e, 0.693359375f, r);
    }

    /// cosh and atanh in float from kexp and klog (the spectral build's wavelength sampling), the same bits on every device.
    RAYT_HD_INLINE float kcosh(float x) { return 0.5f * (kexp(x) + kexp(-x)); }
    RAYT_HD_INLINE float katanh(float x) { return 0.5f * klog((1.0f + x) / (1.0f - x)); }

#if !defined(RAYT_GPU_CODE)
    // CPU only: device code that calls one of these does not compile.
    inline double ksqrt(double x) { return sqrt(x); }
    inline double kfma(double a, double b, double c) { return fma(a, b, c); }
    inline double kcos(double x) { return cos(x); }
    inline double ksin(double x) { return sin(x); }
    inline double kcopysign(double x, double s) { return copysign(x, s); }
    inline double kabs(double x) { return fabs(x); }
    inline double kfloor(double x) { return floor(x); }
    inline double katan2(double y, double x) { return atan2(y, x); }
    inline double kacos(double x) { return acos(x); }
    inline double kexp(double x) { return exp(x); }
    inline double klog(double x) { return log(x); }
    inline double khypot(double x, double y) { return hypot(x, y); }
    inline double kcosh(double x) { return cosh(x); }
    inline double katanh(double x) { return atanh(x); }
#else
    // Device code: a double argument picks these deleted overloads (instead of converting to float) and fails to compile.
    RAYT_HD double ksqrt(double) = delete;
    RAYT_HD double kfma(double, double, double) = delete;
    RAYT_HD double kcos(double) = delete;
    RAYT_HD double ksin(double) = delete;
    RAYT_HD double kcopysign(double, double) = delete;
    RAYT_HD double kabs(double) = delete;
    RAYT_HD double kfloor(double) = delete;
    RAYT_HD double katan2(double, double) = delete;
    RAYT_HD double kacos(double) = delete;
    RAYT_HD double kexp(double) = delete;
    RAYT_HD double klog(double) = delete;
    RAYT_HD double khypot(double, double) = delete;
    RAYT_HD double kcosh(double) = delete;
    RAYT_HD double katanh(double) = delete;
#endif

    /// std::max(a, b): b if a < b, else a.
    template <class T> RAYT_HD_INLINE T kmax(T a, T b) { return (a < b) ? b : a; }
    /// std::min(a, b): b if b < a, else a.
    template <class T> RAYT_HD_INLINE T kmin(T a, T b) { return (b < a) ? b : a; }
    /// glm::clamp(x, 0, 1) = min(max(x, 0), 1).
    template <class T> RAYT_HD_INLINE T ksaturate(T x) { return kmin(kmax(x, T(0)), T(1)); }
    /// sqrt(max(x, 0)), as math::safe_sqrt.
    template <class T> RAYT_HD_INLINE T ksafeSqrt(T x) { return ksqrt(kmax(x, T(0))); }
    template <class T> RAYT_HD_INLINE T ksqr(T x) { return x * x; }
    template <class T> RAYT_HD_INLINE T kinfinity() { return T(INFINITY); }
    /// False for NaN and +-infinity (x - x is 0 only for finite x; IEEE arithmetic, no fast math, keeps it).
    template <class T> RAYT_HD_INLINE bool kisFinite(T x) { return x - x == T(0); }
    /// std::isinf.
    template <class T> RAYT_HD_INLINE bool kisInf(T x) { return kabs(x) == kinfinity<T>(); }
    /// 1 / x, with |x| raised to at least 1e-6 (sign kept), as math::safe_recip.
    template <class T> RAYT_HD_INLINE T ksafeRecip(T x) {
        const T eps = T(1e-6);
        if (kabs(x) < eps) return T(1) / (x >= T(0) ? eps : -eps);
        return T(1) / x;
    }

    // ---- vectors (glm's arithmetic operators are plain IEEE operations on both devices; these spell out the rest) ----

    /// (a.x b.x + a.y b.y) + a.z b.z, the order of glm::dot.
    template <class T> RAYT_HD_INLINE T kdot(const Vec3<T>& a, const Vec3<T>& b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
    /// glm::cross.
    template <class T> RAYT_HD_INLINE Vec3<T> kcross(const Vec3<T>& a, const Vec3<T>& b) {
        return Vec3<T>(a.y * b.z - b.y * a.z, a.z * b.x - b.z * a.x, a.x * b.y - b.x * a.y);
    }
    template <class T> RAYT_HD_INLINE T klength(const Vec3<T>& a) { return ksqrt(kdot(a, a)); }
    /// a / |a|.
    template <class T> RAYT_HD_INLINE Vec3<T> knormalize(const Vec3<T>& a) { return a / klength(a); }
    /// glm::normalize: a times 1 / |a| (one rounding more than knormalize; kernel code that mirrors engine code uses this one).
    template <class T> RAYT_HD_INLINE Vec3<T> knormalizeGlm(const Vec3<T>& a) { return a * (T(1) / ksqrt(kdot(a, a))); }
    template <class T> RAYT_HD_INLINE T kmaxComponent(const Vec3<T>& a) { return kmax(a.x, kmax(a.y, a.z)); }
    template <class T> RAYT_HD_INLINE T kmaxComponent(const glm::vec<4, T, glm::defaultp>& a) { return kmax(kmax(a.x, a.y), kmax(a.z, a.w)); }

    /// The channels of an array of kChannels values.
    template <class T> RAYT_HD_INLINE Spec<T> kspec(const T* a) {
        Spec<T> s(T(0));
        for (int i = 0; i < kChannels; ++i) s[i] = a[i];
        return s;
    }
    /// Every channel is finite.
    template <class T> RAYT_HD_INLINE bool kisFiniteSpec(const Spec<T>& a) {
        for (int i = 0; i < kChannels; ++i) if (!kisFinite(a[i])) return false;
        return true;
    }

} // namespace rayt::kernel

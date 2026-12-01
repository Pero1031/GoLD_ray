#pragma once
/**
 * @file Kernel/Spectrum.hpp
 * @brief The spectral build of the kernel renderer: a path's wavelengths, colors as spectra, and the film's RGB (docs/GPU.md).
 *
 * The engine's functions step by step (Core/SampledWavelengths.hpp, Color/SpectralConversion.hpp, Color/Illuminants.hpp,
 * Color/EmissionSpectrum.hpp), as templates on the scalar type: with T = double the values are the engine's bits, with T = float
 * what the GPU computes. A path carries kChannels wavelengths drawn with a density that follows the eye's sensitivity
 * (SampledWavelengths::sampleVisible); an RGB reflectance becomes a smooth spectrum through three basis curves
 * (color::rgbToReflectance), an RGB light that spectrum times D65 (RgbColor::illuminant), a measured light a 1 nm table
 * (EmissionSpectrum); the film weighs each wavelength's radiance by the sensor's RGB response over the wavelength's density
 * (SpectrumToRGB). In the RGB build these functions pass the RGB values through, so the path tracer is one source for both.
 */

#include "Kernel/KernelMath.hpp"
#include "Kernel/KernelScene.hpp"
#include "Kernel/Rng.hpp"

namespace rayt::kernel {

    /// The wavelengths of a path (nm) and the density each was drawn with (SampledWavelengths). The RGB build does not read them.
    template <class T> struct WavelengthsT {
        T lambda[kChannels];
        T pdf[kChannels];
    };
    using Wavelengths = WavelengthsT<float>;

    // The tables' layouts (the engine's): the RGB basis has kBasisNodes nodes from 380 nm every 5 nm per channel; D65 the same
    // nodes; the sensor's RGB weights one node per nm from 360 to 830; a light's table one node per nm from 300 to 830.
    constexpr int kBasisNodes = 81;
    constexpr int kSensorNodes = 471;
    constexpr int kLutNodes = 531;

    /// The spectral tables in the precision of the evaluation (KScene::specBasis, specD65, specSensor, specLuts).
    template <class T> struct SpectralTables {
        const T* basis;    ///< 3 x kBasisNodes: the basis curve of R, of G, of B
        const T* d65;      ///< kBasisNodes
        const T* sensor;   ///< kSensorNodes x 3: R, G, B per node
        const T* luts;     ///< the lights' tables, kLutNodes each
    };

    /// std::clamp(x, lo, hi).
    template <class T> RAYT_HD_INLINE T kclampStd(T x, T lo, T hi) { return (x < lo) ? lo : (hi < x) ? hi : x; }

    /// visibleWavelengthPdf: the density of sampleVisibleWavelength on [360, 830] nm.
    template <class T> RAYT_HD_INLINE T visibleWavelengthPdf(T lambda) {
        if (lambda < T(360) || lambda > T(830)) return T(0);
        const T c = kcosh(T(0.0072) * (lambda - T(538)));
        return T(0.0039398042) / (c * c);
    }

    /// sampleVisibleWavelength: u in [0, 1] to a wavelength.
    template <class T> RAYT_HD_INLINE T sampleVisibleWavelength(T u) {
        return T(538) - T(138.888889) * katanh(T(0.85691062) - T(1.82750197) * u);
    }

    /// SampledWavelengths::sampleVisible: kChannels wavelengths stratified over u, u + 1 / N, ... (wrapped).
    template <class T> RAYT_HD_INLINE void sampleVisibleWavelengths(T u, WavelengthsT<T>& wl) {
        for (int i = 0; i < kChannels; ++i) {
            T up = u + T(i) / T(kChannels);
            if (up >= T(1)) up -= T(1);
            wl.lambda[i] = sampleVisibleWavelength(up);
            wl.pdf[i] = visibleWavelengthPdf(wl.lambda[i]);
        }
    }

    /// color::rgbToReflectance: the smooth reflectance spectrum of an RGB color at a wavelength.
    template <class T> RAYT_HD_INLINE T rgbToReflectance(const T* basis, const Vec3<T>& rgb, T lambda) {
        const T x = (kclampStd(lambda, T(380), T(780)) - T(380)) / T(5);
        const int i = kmin(int(x), kBasisNodes - 2);
        const T f = x - T(i);
        T s = T(0);
        for (int c = 0; c < 3; ++c) s += rgb[c] * (basis[c * kBasisNodes + i] * (T(1) - f) + basis[c * kBasisNodes + i + 1] * f);
        return kmax(s, T(0));
    }

    /// color::evaluateD65.
    template <class T> RAYT_HD_INLINE T evaluateD65(const T* d65, T lambda) {
        if (lambda < T(380) || lambda > T(780)) return T(0);
        const T f = (lambda - T(380)) / T(5);
        const int i = kmin(int(f), kBasisNodes - 2);
        const T t = f - T(i);
        return d65[i] + t * (d65[i + 1] - d65[i]);
    }

    /// EmissionSpectrum::lutAt: a light's 1 nm table.
    template <class T> RAYT_HD_INLINE T emissionLutAt(const T* lut, T lambda) {
        const T x = kclampStd(lambda, T(300), T(830)) - T(300);
        const int i = kmin(int(x), kLutNodes - 2);
        const T f = x - T(i);
        return lut[i] * (T(1) - f) + lut[i + 1] * f;
    }

    /// color::rgbSensorWeights: the film's RGB response at a wavelength.
    template <class T> RAYT_HD_INLINE Vec3<T> rgbSensorWeights(const T* sensor, T lambda) {
        const T x = kclampStd(lambda, T(360), T(830)) - T(360);
        const int i = kmin(int(x), kSensorNodes - 2);
        const T f = x - T(i);
        const T* a = sensor + 3 * i;
        return Vec3<T>(a[0], a[1], a[2]) * (T(1) - f) + Vec3<T>(a[3], a[4], a[5]) * f;
    }

#if defined(RAYT_SPECTRAL_MODE)

    /// RgbColor::reflectance at the path's wavelengths.
    template <class T> RAYT_HD_INLINE Spec<T> rgbReflectanceSpec(const SpectralTables<T>& t, const Vec3<T>& rgb, const WavelengthsT<T>& wl) {
        Spec<T> s(T(0));
        for (int i = 0; i < kChannels; ++i) s[i] = rgbToReflectance(t.basis, rgb, wl.lambda[i]);
        return s;
    }

    /// RgbColor::illuminant at the path's wavelengths: the reflectance spectrum times D65.
    template <class T> RAYT_HD_INLINE Spec<T> rgbIlluminantSpec(const SpectralTables<T>& t, const Vec3<T>& rgb, const WavelengthsT<T>& wl) {
        Spec<T> s(T(0));
        for (int i = 0; i < kChannels; ++i) s[i] = rgbToReflectance(t.basis, rgb, wl.lambda[i]) * evaluateD65(t.d65, wl.lambda[i]);
        return s;
    }

    /// EmissionSpectrum::operator() times the light's scale: its table if it has one (lut: the table's index), else its RGB as an illuminant.
    template <class T> RAYT_HD_INLINE Spec<T> emissionSpectrum(const SpectralTables<T>& t, const Vec3<T>& rgb, int lut, T scale, const WavelengthsT<T>& wl) {
        if (lut < 0) return rgbIlluminantSpec(t, rgb, wl) * scale;
        Spec<T> s(T(0));
        for (int i = 0; i < kChannels; ++i) s[i] = emissionLutAt(t.luts + size_t(lut) * size_t(kLutNodes), wl.lambda[i]);
        return s * scale;
    }

    /// SpectrumToRGB: the film's linear RGB of a path's radiance, (1 / N) sum sensor(lambda_i) L_i / pdf_i (a wavelength with density 0
    /// was dropped by the path).
    template <class T> RAYT_HD_INLINE Vec3<T> spectrumToRgb(const SpectralTables<T>& t, const Spec<T>& L, const WavelengthsT<T>& wl) {
        Vec3<T> rgb(T(0));
        for (int i = 0; i < kChannels; ++i) {
            const T pdf = wl.pdf[i];
            if (pdf <= T(0)) continue;
            rgb += rgbSensorWeights(t.sensor, wl.lambda[i]) * (L[i] / pdf);
        }
        return rgb / T(kChannels);
    }

    RAYT_HD_INLINE SpectralTables<float> spectralTables(const KScene& s) { return SpectralTables<float>{ s.specBasis, s.specD65, s.specSensor, s.specLuts }; }

    RAYT_HD_INLINE void samplePathWavelengths(Pcg32& rng, Wavelengths& wl) { sampleVisibleWavelengths(rng.nextFloat(), wl); }
    RAYT_HD_INLINE Spec<float> reflectanceSpec(const KScene& s, const Vec3<float>& rgb, const Wavelengths& wl) { return rgbReflectanceSpec(spectralTables(s), rgb, wl); }
    RAYT_HD_INLINE Spec<float> illuminantSpec(const KScene& s, const Vec3<float>& rgb, const Wavelengths& wl) { return rgbIlluminantSpec(spectralTables(s), rgb, wl); }
    RAYT_HD_INLINE Spec<float> emissionSpec(const KScene& s, const KEmission& e, const Wavelengths& wl) {
        return emissionSpectrum(spectralTables(s), Vec3<float>(e.rgb[0], e.rgb[1], e.rgb[2]), e.lut, e.scale, wl);
    }
    RAYT_HD_INLINE Vec3<float> spectrumToRgb(const KScene& s, const Spec<float>& L, const Wavelengths& wl) { return spectrumToRgb(spectralTables(s), L, wl); }

#else

    // The RGB build: the channels are R, G, B (a light's RGB already holds its scale).
    RAYT_HD_INLINE void samplePathWavelengths(Pcg32&, Wavelengths&) {}
    RAYT_HD_INLINE Spec<float> reflectanceSpec(const KScene&, const Vec3<float>& rgb, const Wavelengths&) { return rgb; }
    RAYT_HD_INLINE Spec<float> illuminantSpec(const KScene&, const Vec3<float>& rgb, const Wavelengths&) { return rgb; }
    RAYT_HD_INLINE Spec<float> emissionSpec(const KScene&, const KEmission& e, const Wavelengths&) { return Spec<float>(e.rgb[0], e.rgb[1], e.rgb[2]); }
    RAYT_HD_INLINE Vec3<float> spectrumToRgb(const KScene&, const Spec<float>& L, const Wavelengths&) { return L; }

#endif

} // namespace rayt::kernel

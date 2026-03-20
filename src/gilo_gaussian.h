#pragma once

/// GILO: Gaussian Integral Linear Operators for Precomputed Graphics
/// Lu et al., SIGGRAPH Asia 2025
///
/// This header implements the core analytical Gaussian math for spectral rendering.
/// Conventions:
///   - All Gaussians are UNNORMALIZED: f(x) = weight * exp(-0.5*(x-mean)^2/variance)
///   - Wavelengths in nm, range [LAMBDA_MIN, LAMBDA_MAX]
///   - GaussianMixture1D represents a spectral function as a weighted sum of 1D Gaussians
///   - GaussianMixture2D represents a re-radiation kernel K(lambda_out, lambda_in)

#include "lajolla.h"
#include "spectrum.h"
#include <functional>
#include <vector>
#include <cmath>
#include <algorithm>

// Visible spectrum range [nm]
constexpr Real GILO_LAMBDA_MIN = 380.0;
constexpr Real GILO_LAMBDA_MAX = 720.0;
constexpr Real GILO_LAMBDA_RANGE = GILO_LAMBDA_MAX - GILO_LAMBDA_MIN;

// ─── 1D Gaussian ─────────────────────────────────────────────────────────────
// Represents: f(λ) = weight * exp(-0.5 * (λ - mean)² / variance)
// Note: unnormalized — does NOT include 1/sqrt(2πσ²) factor.
// Integral: ∫ f(λ) dλ = weight * sqrt(2π * variance)
struct Gaussian1D {
    Real weight;    // amplitude
    Real mean;      // center wavelength [nm]
    Real variance;  // σ² [nm²]

    Real eval(Real lambda) const {
        Real d = lambda - mean;
        return weight * std::exp(-0.5 * d * d / variance);
    }

    // ∫ f(λ) dλ = weight * sqrt(2π * variance)
    Real integrate() const {
        return weight * std::sqrt(2.0 * c_PI * variance);
    }

    bool is_valid() const { return variance > 0 && std::isfinite(weight); }
};

// ─── 2D Gaussian ─────────────────────────────────────────────────────────────
// Represents: K(λ_o, λ_i) = weight * exp(-0.5 * [d_o, d_i] Σ⁻¹ [d_o; d_i])
// where Σ = [[var_oo, cov_oi]; [cov_oi, var_ii]]
// and   d_o = λ_o - mean_o,  d_i = λ_i - mean_i
struct Gaussian2D {
    Real weight;             // amplitude
    Real mean_o, mean_i;    // center wavelengths [nm]
    Real var_oo, var_ii;    // diagonal variances [nm²]
    Real cov_oi;            // cross-covariance [nm²]

    Real eval(Real lambda_o, Real lambda_i) const {
        Real det = var_oo * var_ii - cov_oi * cov_oi;
        if (det <= 0) return 0;
        Real inv_det = 1.0 / det;
        Real d_o = lambda_o - mean_o;
        Real d_i = lambda_i - mean_i;
        Real q = inv_det * (var_ii * d_o * d_o - 2.0 * cov_oi * d_o * d_i + var_oo * d_i * d_i);
        return weight * std::exp(-0.5 * q);
    }

    bool is_valid() const {
        Real det = var_oo * var_ii - cov_oi * cov_oi;
        return det > 0 && std::isfinite(weight);
    }
};

// ─── Mixture types ───────────────────────────────────────────────────────────
using GaussianMixture1D = std::vector<Gaussian1D>;
using GaussianMixture2D = std::vector<Gaussian2D>;

// ─── Hadamard (pointwise) product of two 1D Gaussians ────────────────────────
// f_c(λ) = f_a(λ) * f_b(λ)
// Result (unnormalized Gaussian):
//   w_c    = w_a * w_b * exp(-0.5 * (μ_a - μ_b)² / (var_a + var_b))
//   μ_c    = (μ_a * var_b + μ_b * var_a) / (var_a + var_b)
//   var_c  = var_a * var_b / (var_a + var_b)
inline Gaussian1D hadamand(const Gaussian1D& a, const Gaussian1D& b) {
    Real var_sum = a.variance + b.variance;
    if (var_sum <= 0) return {0, 0.5 * (a.mean + b.mean), 1.0};
    Real var_c = a.variance * b.variance / var_sum;
    Real mu_c  = (a.mean * b.variance + b.mean * a.variance) / var_sum;
    Real d     = a.mean - b.mean;
    Real w_c   = a.weight * b.weight * std::exp(-0.5 * d * d / var_sum);
    return {w_c, mu_c, var_c > 0 ? var_c : 1e-8};
}

// ─── Analytical matvec: u(λ_o) = ∫ K(λ_o, λ_i) * g(λ_i) dλ_i ───────────────
// Core GILO integral — Section 4.1 of the paper.
// With K as Gaussian2D and g as Gaussian1D (both unnormalized), the result is
// an unnormalized 1D Gaussian using the Schur-complement formulas:
//   var_out  = var_oo − cov_oi² / (var_ii + var_g)              [Schur complement]
//   μ_out    = μ_o + cov_oi * (μ_g − μ_i) / (var_ii + var_g)   [conditional mean]
//   w_out    = w_K * w_g * exp(-0.5*(μ_i-μ_g)²/(var_ii+var_g)) * sqrt(2π*σ_12²)
//              where σ_12² = var_ii * var_g / (var_ii + var_g)
inline Gaussian1D matvec_mul(const Gaussian2D& K, const Gaussian1D& g) {
    Real var_sum = K.var_ii + g.variance;
    if (var_sum <= 0) return {0, K.mean_o, 1.0};

    Real d = K.mean_i - g.mean;
    Real var_out  = K.var_oo - K.cov_oi * K.cov_oi / var_sum;
    Real mean_out = K.mean_o + K.cov_oi * (g.mean - K.mean_i) / var_sum;

    // σ_12² = harmonic mean of var_ii and var_g
    Real sigma_12_sq = K.var_ii * g.variance / var_sum;

    // overlap factor
    Real overlap = std::exp(-0.5 * d * d / var_sum);
    Real w_out = K.weight * g.weight * overlap * std::sqrt(2.0 * c_PI * sigma_12_sq);

    if (var_out <= 0) var_out = 1e-8;
    return {w_out, mean_out, var_out};
}

// ─── Transposed matvec: u(λ_i) = ∫ K(λ_o, λ_i) * T(λ_o) dλ_o ───────────────
// Used in forward path tracing (camera→light direction) when passing through
// a fluorescent surface. The camera throughput T is in λ_o space; after the
// fluorescent interaction we transform it to λ_i space for upstream vertices.
inline Gaussian1D matvec_mul_transposed(const Gaussian2D& K, const Gaussian1D& T) {
    // Swap λ_o ↔ λ_i roles: transpose the kernel
    Gaussian2D K_T{K.weight, K.mean_i, K.mean_o, K.var_ii, K.var_oo, K.cov_oi};
    return matvec_mul(K_T, T);
}

// ─── Mixture operators ───────────────────────────────────────────────────────

// Apply 1D Gaussian mixture kernel K to input spectrum g:
//   u(λ_o) = ∫ K(λ_o, λ_i) g(λ_i) dλ_i
//   = ΣΣ matvec_mul(K_k, g_j)
inline GaussianMixture1D apply_1d_operator(
    const GaussianMixture2D& kernel,
    const GaussianMixture1D& input)
{
    GaussianMixture1D result;
    result.reserve(kernel.size() * input.size());
    for (const auto& K : kernel)
        for (const auto& g : input)
            result.push_back(matvec_mul(K, g));
    return result;
}

// Transposed version: T'(λ_i) = ∫ K(λ_o, λ_i) T(λ_o) dλ_o
inline GaussianMixture1D apply_1d_operator_transposed(
    const GaussianMixture2D& kernel,
    const GaussianMixture1D& input)
{
    GaussianMixture1D result;
    result.reserve(kernel.size() * input.size());
    for (const auto& K : kernel)
        for (const auto& T : input)
            result.push_back(matvec_mul_transposed(K, T));
    return result;
}

// Diagonal operator: multiply each lobe of 'diag' with each lobe of 'input'
// f(λ) = Σ_k Σ_j hadamand(diag_k, input_j)
inline GaussianMixture1D apply_diag_operator(
    const GaussianMixture1D& diag,
    const GaussianMixture1D& input)
{
    GaussianMixture1D result;
    result.reserve(diag.size() * input.size());
    for (const auto& d : diag)
        for (const auto& g : input)
            result.push_back(hadamand(d, g));
    return result;
}

// Scale all weights
inline GaussianMixture1D scale_mixture(const GaussianMixture1D& m, Real s) {
    GaussianMixture1D result = m;
    for (auto& g : result) g.weight *= s;
    return result;
}

// In-place scale (avoids copy)
inline void scale_mixture_inplace(GaussianMixture1D& m, Real s) {
    for (auto& g : m) g.weight *= s;
}

// Concatenate two mixtures
inline GaussianMixture1D concat_mixture(
    const GaussianMixture1D& a, const GaussianMixture1D& b)
{
    GaussianMixture1D result = a;
    result.insert(result.end(), b.begin(), b.end());
    return result;
}

// ─── Stochastic summation (paper Section 6.1, Eq. 20) ─────────────────────────
// When the mixture grows large, sample N lobes to bound computation.
// Unbiased: E[output sum] = input sum. Uses Weighted Reservoir Sampling (WRS)
// per paper/reference to minimize variance.
constexpr int GILO_STOCHASTIC_N = 8;   // paper uses N=4
constexpr int GILO_MAX_LOBES = 48;     // cap mixture size to control O(n²) growth

inline GaussianMixture1D sample_mixture_stochastic(
    const GaussianMixture1D& m, int N,
    const std::function<Real()>& rand)
{
    if (m.size() <= (size_t)N) return m;
    Real total = 0;
    for (const auto& g : m)
        total += std::abs(g.integrate());
    if (total <= 0) return m;

    // Weighted Reservoir Sampling: for each of N output slots, run WRS over lobes.
    // WRS picks one lobe per slot with p(k) ∝ |integrate(g_k)|; output scaled by 1/(N*p).
    GaussianMixture1D out;
    out.reserve(N);
    for (int slot = 0; slot < N; ++slot) {
        Real running_total = 0;
        size_t reservoir_idx = 0;
        Real reservoir_weight = 0;
        for (size_t i = 0; i < m.size(); ++i) {
            Real w_i = std::abs(m[i].integrate());
            running_total += w_i;
            if (running_total <= 0) continue;
            Real u = rand();
            if (u < w_i / running_total) {
                reservoir_idx = i;
                reservoir_weight = w_i;
            }
        }
        Real p = (running_total > 1e-10) ? (reservoir_weight / running_total) : Real(1) / m.size();
        Real scale = (p > 1e-10) ? Real(1) / (N * p) : Real(1) / N;
        out.push_back({m[reservoir_idx].weight * scale, m[reservoir_idx].mean, m[reservoir_idx].variance});
    }
    return out;
}

// Evaluate a 1D Gaussian mixture at wavelength λ
inline Real eval_mixture(const GaussianMixture1D& m, Real lambda) {
    Real v = 0;
    for (const auto& g : m) v += g.eval(lambda);
    return v;
}

// Inner product of two 1D Gaussian mixtures: ∫ a(λ) * b(λ) dλ
// Using analytical formula: ∫ G_a(λ) * G_b(λ) dλ = hadamand(a,b).integrate()
inline Real gauss_inner_product(
    const GaussianMixture1D& a, const GaussianMixture1D& b)
{
    Real result = 0;
    for (const auto& ga : a)
        for (const auto& gb : b) {
            Gaussian1D h = hadamand(ga, gb);
            result += h.integrate();
        }
    return result;
}

// ─── Spectral ↔ RGB conversion ────────────────────────────────────────────────
// Integrate a Gaussian mixture spectrum against CIE 1931 XYZ color matching
// functions (Wyman et al. approximation, already in lajolla spectrum.h),
// then convert to linear RGB.
// Uses numerical integration over [GILO_LAMBDA_MIN, GILO_LAMBDA_MAX] with 64 steps.
inline Vector3 gauss_spectrum_to_rgb(const GaussianMixture1D& spectrum) {
    if (spectrum.empty()) return {0, 0, 0};

    static const Real CIE_Y_integral = 106.856895;
    static const int  N              = 64;
    static const Real step           = GILO_LAMBDA_RANGE / N;

    Vector3 xyz{0, 0, 0};
    for (int i = 0; i < N; ++i) {
        Real lambda = GILO_LAMBDA_MIN + (i + 0.5) * step;
        Real s      = eval_mixture(spectrum, lambda);
        xyz += XYZintegral_coeff(lambda) * s;
    }
    xyz *= step / CIE_Y_integral;

    // Clamp XYZ to avoid negative values
    xyz[0] = std::max(xyz[0], Real(0));
    xyz[1] = std::max(xyz[1], Real(0));
    xyz[2] = std::max(xyz[2], Real(0));

    return XYZ_to_RGB(xyz);
}

// ─── Helper: a broad "unit" spectrum ─────────────────────────────────────────
// Represents f(λ) ≈ 1 over the visible range. Used as the initial throughput
// in the GILO path tracer. It is a single very wide Gaussian (σ ≫ spectral range).
inline GaussianMixture1D gilo_unit_spectrum() {
    // weight = 1, mean = 550 nm, variance = 1e8 nm²  (σ ≈ 10000 nm >> 340 nm range)
    // Over [380, 720] nm: f(λ) ≈ 1 * exp(−tiny) ≈ 1 ✓
    return {{1.0, 550.0, 1.0e8}};
}

// ─── Helper: build a GaussianMixture1D from {weight, mean, sigma} triples ────
inline GaussianMixture1D make_gspec_1d(
    std::initializer_list<std::array<Real, 3>> params)
{
    GaussianMixture1D m;
    for (auto& p : params)
        m.push_back({p[0], p[1], p[2] * p[2]}); // convert sigma→variance
    return m;
}

// ─── Helper: build a GaussianMixture2D from {w, mu_o, mu_i, sig_o, sig_i, cov} ─
inline GaussianMixture2D make_gspec_2d(
    std::initializer_list<std::array<Real, 6>> params)
{
    GaussianMixture2D m;
    for (auto& p : params)
        m.push_back({p[0], p[1], p[2], p[3]*p[3], p[4]*p[4], p[5]});
    return m;
}

// ─── Predefined spectral material parameters ─────────────────────────────────
// These are used by the GILO path tracer for scene materials that don't have
// explicit spectral parameters (e.g. standard Lambertian walls).
// Units: wavelength in nm, sigma in nm.

// Broad flat-ish white reflectance (≈0.73 across visible)
inline GaussianMixture1D gilo_white_reflectance() {
    return make_gspec_1d({{0.73, 550, 120}});
}

// Red wall: high reflectance above ~580 nm, low below
inline GaussianMixture1D gilo_red_reflectance() {
    return make_gspec_1d({{0.7, 650, 50}});
}

// Green wall: reflectance peaks at ~520 nm
inline GaussianMixture1D gilo_green_reflectance() {
    return make_gspec_1d({{0.7, 520, 40}});
}

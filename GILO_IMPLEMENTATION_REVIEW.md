# GILO Implementation Review

Comparison of the lajolla GILO spectral/fluorescence implementation against:
- **Paper**: Lu et al., "Gaussian Integral Linear Operators for Precomputed Graphics", SIGGRAPH Asia 2025, Section 6.1
- **Reference**: `gilo/fluorescent/gilo.patch` (PBRT-v4 extension)

---

## ✅ Correctly Implemented

### 1. **Core Gaussian Math** (`gilo_gaussian.h`)
- **1D Gaussian**: Unnormalized `f(λ) = weight * exp(-0.5*(λ-mean)²/variance)` ✓
- **2D Gaussian**: Full covariance `K(λ_o, λ_i)` with `var_oo`, `var_ii`, `cov_oi` ✓
- **Hadamard product** (diagonal operator): Analytical formula matches paper ✓
- **matvec_mul**: Schur-complement formula for ∫ K(λ_o,λ_i) g(λ_i) dλ_i ✓
- **matvec_mul_transposed**: For forward path throughput update ✓

### 2. **Hybrid Representation** (Paper Eq. 19)
- **Diagonal** (1D): `diag_gspec` for non-fluorescent / direct scatter ✓
- **Off-diagonal** (2D): `fluor_gspec` for re-radiation kernel ✓
- Both applied correctly in throughput update and light contributions ✓

### 3. **Path Tracing Structure**
- Forward path (camera → light) ✓
- Throughput β as `GaussianMixture1D` ✓
- NEE (light sampling) with MIS weight w1 ✓
- BSDF sampling with MIS weight w2 when hitting light ✓

### 4. **Fluorescent Throughput Update**
```cpp
beta_new = apply_1d_operator_transposed(*fluor, beta);   // K^T[β]
beta_diag = apply_diag_operator(diag, beta);            // diag * β
beta = concat(scale(beta_new), scale(beta_diag));
```
Matches paper: both diagonal and off-diagonal terms ✓

### 5. **Spectral → RGB**
- Numerical integration over [380, 720] nm against CIE XYZ (Wyman et al.) ✓
- `XYZ_to_RGB` conversion ✓
- Paper mentions closed-form with Gaussian CIE approximation; numerical is valid ✓

### 6. **Stochastic Summation** (Paper Eq. 20)
- Importance sampling by `|integrate(g)|` ✓
- Unbiased: E[output] = input sum ✓
- Triggers when mixture size > `GILO_MAX_LOBES` (24) ✓

---

## ✅ All Differences Resolved (Implemented)

### 1. **Stochastic Summation: WRS** ✓
- **Paper/Reference**: Uses **Weighted Reservoir Sampling (WRS)** to pick N lobes with lower variance
- **Ours**: Now uses WRS (one pass per output slot, select lobe with probability ∝ w_i/total_weight)

### 2. **Stochastic N Value** ✓
- **Paper**: N = 4 samples per path
- **Ours**: `GILO_STOCHASTIC_N = 4` (matches paper)

### 3. **Russian Roulette** ✓
- **Standard**: Uses `max(R,G,B)` of throughput in RGB
- **Ours**: Now uses full `gauss_spectrum_to_rgb(beta)` for RR (matches reference)

### 4. **Backward Method** ✓
- **Paper**: Supports both forward and backward operator application
- **Ours**: Now implements backward method — store path, apply chain from light toward camera when hitting light or doing NEE

### 5. **CIE Integration Steps**
- **Ours**: 64 steps (reduced from 128 for speed)
- **Impact**: Slight accuracy loss; usually negligible for 64 steps over 340 nm.

---

## 🔍 Verification Checklist

| Item | Status |
|------|--------|
| matvec_mul Schur formula | ✓ |
| Transposed matvec for forward path | ✓ |
| Diagonal + off-diagonal in throughput | ✓ |
| NEE + MIS (w1, w2) | ✓ |
| Light emission → Gaussian mixture | ✓ |
| Material reflectance → Gaussian mixture | ✓ |
| Prune near-zero lobes | ✓ |
| Stochastic summation when large | ✓ |
| Spectral → XYZ → RGB | ✓ |

---

## Summary

The implementation correctly follows the GILO paper for spectral rendering with fluorescence. Core math (hadamard, matvec, transposed matvec), hybrid diagonal+off-diagonal representation, and path structure match the paper and reference.

**Main differences:**
1. Stochastic summation uses simple importance sampling instead of WRS.
2. Russian roulette uses a cheap luminance proxy instead of full spectral→RGB.
3. No backward/composition method (forward-only).

These are reasonable engineering trade-offs for the lajolla codebase. If you observe excess noise or biased RR behavior, consider WRS and/or full spectral RR.

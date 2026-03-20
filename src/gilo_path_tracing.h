#pragma once

/// GILO spectral path tracer — Gaussian Integral Linear Operators
/// Lu et al., SIGGRAPH Asia 2025 (Section 6.1 — fluorescent spectral rendering)
///
/// Tracks per-path spectral radiance as a GaussianMixture1D (function of λ)
/// instead of an RGB triplet.  For non-fluorescent surfaces the throughput is
/// updated via element-wise Gaussian product (hadamand).  For FluorescentDiffuse
/// surfaces the throughput is updated via the analytical 2D-operator integral
/// (matvec_mul_transposed) — the core GILO contribution.
///
/// At the end of each path, the accumulated spectral radiance is integrated
/// against the CIE 1931 XYZ colour-matching functions to produce an RGB pixel.
///
/// Comparison vs. standard path_tracing():
///   - Standard: treats fluorescent material as normal Lambertian → colour noise,
///     wrong hue under narrow-band illumination.
///   - GILO:     correctly models the wavelength shift λ_in → λ_out, producing
///     accurate, noise-free spectral colours with far fewer samples.

#include "scene.h"
#include "pcg.h"
#include "gilo_gaussian.h"
#include "material.h"
#include "intersection.h"
#include "light.h"
#include "shape.h"
#include <vector>

// ──────────────────────────────────────────────────────────────────────────────
// Internal helpers
// ──────────────────────────────────────────────────────────────────────────────

/// Path vertex for backward method: store (diag, fluor, cos) at each bounce.
struct GiloPathVertex {
    GaussianMixture1D diag;
    GaussianMixture2D fluor_copy;  // copy when non-empty (pointer may not persist)
    bool has_fluor = false;
    Real cos_out = 0;
};

/// Pure spectral operator: (diag ⊙ g) + K_off[g].
/// No geometric factor (cos/π). Used for intermediate bounces in the backward
/// chain where the cos/π from the BSDF evaluation cancels with 1/pdf_bsdf.
static GaussianMixture1D apply_spectral_operator(
    const GaussianMixture1D& diag, const GaussianMixture2D* fluor,
    bool has_fluor, const GaussianMixture1D& g)
{
    if (has_fluor && fluor && !fluor->empty()) {
        return concat_mixture(
            apply_1d_operator(*fluor, g),
            apply_diag_operator(diag, g));
    }
    return apply_diag_operator(diag, g);
}

/// Apply BSDF evaluation to spectrum: (diag ⊙ g + K_off[g]) * cos/π.
/// Includes the Lambertian 1/π and the cosine term, equivalent to lajolla's
/// eval() which returns f*cos. Used only at the vertex where the BSDF is
/// explicitly evaluated (NEE target vertex or BSDF-hit vertex).
static GaussianMixture1D apply_material_operator(
    const GaussianMixture1D& diag, const GaussianMixture2D* fluor,
    bool has_fluor, Real cos_val, const GaussianMixture1D& g)
{
    return scale_mixture(
        apply_spectral_operator(diag, fluor, has_fluor, g),
        cos_val / c_PI);
}

/// Backward application: apply chain of operators from light toward camera.
/// The first application (nearest to light) uses apply_material_operator
/// which includes cos/π — this is the BSDF evaluation at the NEE/hit vertex.
/// Subsequent applications use apply_spectral_operator (pure spectral), since
/// at those bounces cos/π is canceled by 1/pdf_bsdf from cosine hemisphere
/// sampling.
static GaussianMixture1D apply_chain_backward(
    const std::vector<GiloPathVertex>& path,
    const GaussianMixture1D& prev_diag, const GaussianMixture2D* prev_fluor,
    bool prev_has_fluor, Real prev_cos,
    const GaussianMixture1D& Le)
{
    GaussianMixture1D result = apply_material_operator(
        prev_diag, prev_fluor, prev_has_fluor, prev_cos, Le);
    for (int i = (int)path.size() - 1; i >= 0; --i) {
        const GaussianMixture2D* fp = path[i].fluor_copy.empty() ? nullptr : &path[i].fluor_copy;
        result = apply_spectral_operator(
            path[i].diag, fp, path[i].has_fluor, result);
    }
    return result;
}

/// Get the GILO 1D spectral reflectance for any Material.
/// Returns pre-fitted diag_gspec if available; falls back to RGB approximation.
static GaussianMixture1D get_diag_gspec(const Material& mat, const Spectrum& rgb_refl) {
    if (auto* fd = std::get_if<FluorescentDiffuse>(&mat)) {
        if (!fd->diag_gspec.empty()) return fd->diag_gspec;
    }
    if (auto* lamb = std::get_if<Lambertian>(&mat)) {
        if (!lamb->diag_gspec.empty()) return lamb->diag_gspec;
    }
    // Fallback: single broad Gaussian scaled by luminance
    Real r = std::max(Real(0), rgb_refl[0]);
    Real g = std::max(Real(0), rgb_refl[1]);
    Real b = std::max(Real(0), rgb_refl[2]);
    Real lum = 0.2126 * r + 0.7152 * g + 0.0722 * b;
    if (lum < 1e-4) return {{0.01, 550.0, 1.0e8}};
    return {{lum, 550.0, 14400.0}};  // single broad Gaussian
}

/// Get the GILO 2D re-radiation kernel for a FluorescentDiffuse material.
/// Returns empty if the material is not fluorescent.
static const GaussianMixture2D* get_fluor_gspec(const Material& mat) {
    if (auto* fd = std::get_if<FluorescentDiffuse>(&mat)) {
        if (!fd->fluor_gspec.empty()) return &fd->fluor_gspec;
    }
    return nullptr;
}

/// Return the pre-fitted Gaussian emission for a light, or fall back to a
/// single broad Gaussian scaled by luminance.
static GaussianMixture1D light_emission_gspec(const Light& light) {
    if (auto* al = std::get_if<DiffuseAreaLight>(&light)) {
        if (!al->emission_gspec.empty()) return al->emission_gspec;
        Real lum = 0.2126 * al->intensity[0] + 0.7152 * al->intensity[1] + 0.0722 * al->intensity[2];
        if (lum < 1e-4) return {{0.01, 550.0, 1.0e8}};
        return {{lum, 550.0, 14400.0}};
    }
    return {{1.0, 550.0, 14400.0}};
}
/// Overload accepting raw RGB (used for envmaps / fallback).
static GaussianMixture1D light_emission_gspec(const Spectrum& Le) {
    Real lum = 0.2126 * std::max(Real(0), Le[0]) +
               0.7152 * std::max(Real(0), Le[1]) +
               0.0722 * std::max(Real(0), Le[2]);
    if (lum < 1e-4) return {{0.01, 550.0, 1.0e8}};
    return {{lum, 550.0, 14400.0}};
}

// ──────────────────────────────────────────────────────────────────────────────
// GILO path tracer
// ──────────────────────────────────────────────────────────────────────────────

/// Samples a cosine-weighted direction in the hemisphere around (0,0,1),
/// then rotates it into the shading frame.
static Vector3 gilo_sample_cos_hemisphere(const Vector2& rnd, const Frame& frame) {
    Real phi = c_TWOPI * rnd[0];
    Real s   = std::sqrt(std::max(Real(0), rnd[1]));
    Vector3 d_local{std::cos(phi) * s, std::sin(phi) * s,
                    std::sqrt(std::max(Real(0), Real(1) - rnd[1]))};
    return to_world(frame, d_local);
}

/// Add MIS contribution when BSDF-sampled ray hits a light (C2 * w2).
/// Uses backward method: apply chain of operators from light toward camera.
static void add_mis_light_contrib(
    Vector3& radiance,
    const std::vector<GiloPathVertex>& path,
    const GaussianMixture1D& prev_diag, const GaussianMixture2D* prev_fluor,
    bool prev_has_fluor, Real prev_cos_out,
    const GaussianMixture1D& Le_gspec,
    Real G, Real pdf_bsdf_sa, Real p1)
{
    Real p2 = pdf_bsdf_sa * G;
    if (p2 <= 0) return;
    GaussianMixture1D contrib = apply_chain_backward(
        path, prev_diag, prev_fluor, prev_has_fluor, prev_cos_out, Le_gspec);
    Real w2 = (p2 * p2) / (p1 * p1 + p2 * p2);
    radiance += gauss_spectrum_to_rgb(contrib) * G / p2 * w2;
}

Spectrum gilo_path_tracing(const Scene& scene,
                           int x, int y,
                           pcg32_state& rng) {
    int w = scene.camera.width;
    int h = scene.camera.height;

    Vector2 screen_pos{(x + next_pcg32_real<Real>(rng)) / w,
                       (y + next_pcg32_real<Real>(rng)) / h};
    Ray ray = sample_primary(scene.camera, screen_pos);
    RayDifferential ray_diff = init_ray_differential(w, h);

    GaussianMixture1D beta = gilo_unit_spectrum();
    Vector3 radiance{0, 0, 0};
    bool specular_bounce = false;

    // Path for backward method (apply operators from light toward camera)
    std::vector<GiloPathVertex> path;

    // Stash for MIS when next hit is a light
    PathVertex prev_vertex;
    GaussianMixture1D prev_diag;
    const GaussianMixture2D* prev_fluor = nullptr;
    bool prev_has_fluor = false;
    Real prev_cos_out = 0, prev_pdf_bsdf = 0;
    bool have_prev = false;

    for (int depth = 0; depth < scene.options.max_depth || scene.options.max_depth < 0; ++depth) {

        std::optional<PathVertex> hit_ = intersect(scene, ray, ray_diff);

        if (!hit_) {
            if (depth > 0 && have_prev && has_envmap(scene)) {
                const Light& envmap = get_envmap(scene);
                Spectrum Le = emission(envmap, -ray.dir, ray_diff.spread,
                                     PointAndNormal{}, scene);
                GaussianMixture1D Le_gspec = light_emission_gspec(Le);
                Real G = 1;
                PointAndNormal pn{Vector3{0,0,0}, -ray.dir};
                Real p1 = light_pmf(scene, scene.envmap_light_id) *
                    pdf_point_on_light(envmap, pn, prev_vertex.position, scene);
                add_mis_light_contrib(radiance, path, prev_diag, prev_fluor,
                    prev_has_fluor, prev_cos_out, Le_gspec, G, prev_pdf_bsdf, p1);
            } else if (depth == 0 || specular_bounce) {
                if (has_envmap(scene)) {
                    const Light& envmap = get_envmap(scene);
                    Spectrum Le = emission(envmap, -ray.dir, ray_diff.spread,
                                         PointAndNormal{}, scene);
                    GaussianMixture1D Le_gspec = light_emission_gspec(Le);
                    radiance += gauss_spectrum_to_rgb(
                        apply_diag_operator(beta, Le_gspec));
                }
            }
            break;
        }

        PathVertex vertex = *hit_;

        if (is_light(scene.shapes[vertex.shape_id])) {
            int hit_light_id = get_area_light_id(scene.shapes[vertex.shape_id]);
            const Light& hit_light = scene.lights[hit_light_id];
            if (depth == 0 || specular_bounce) {
                GaussianMixture1D Le_gspec = light_emission_gspec(hit_light);
                radiance += gauss_spectrum_to_rgb(
                    apply_diag_operator(beta, Le_gspec));
            } else if (have_prev) {
                GaussianMixture1D Le_gspec = light_emission_gspec(hit_light);
                Vector3 dir_bsdf = normalize(vertex.position - prev_vertex.position);
                Real dist2 = dot(vertex.position - prev_vertex.position,
                                vertex.position - prev_vertex.position);
                Real G = std::abs(dot(dir_bsdf, vertex.geometric_normal)) / dist2;
                PointAndNormal pn{vertex.position, vertex.geometric_normal};
                Real p1 = light_pmf(scene, hit_light_id) *
                    pdf_point_on_light(hit_light, pn,
                                       prev_vertex.position, scene);
                add_mis_light_contrib(radiance, path, prev_diag, prev_fluor,
                    prev_has_fluor, prev_cos_out, Le_gspec, G, prev_pdf_bsdf, p1);
            }
            break;
        }

        // Push the PREVIOUS vertex to path for the backward chain.
        // Must happen AFTER the light-hit check (which uses prev_* without
        // the prev vertex in path) and BEFORE the NEE (which needs the full
        // path including all prior vertices).
        if (have_prev) {
            GiloPathVertex pv;
            pv.diag = prev_diag;
            pv.has_fluor = prev_has_fluor;
            pv.cos_out = prev_cos_out;
            if (prev_has_fluor && prev_fluor) pv.fluor_copy = *prev_fluor;
            path.push_back(std::move(pv));
        }

        const Material& mat = scene.materials[vertex.material_id];
        TextureSpectrum tex = get_texture(mat);
        Spectrum rgb_refl = eval(tex, vertex.uv, vertex.uv_screen_size, scene.texture_pool);
        GaussianMixture1D diag = get_diag_gspec(mat, rgb_refl);
        const GaussianMixture2D* fluor = get_fluor_gspec(mat);

        Frame frame = vertex.shading_frame;
        if (dot(frame.n, -ray.dir) < 0) frame = -frame;

        // ── NEE (light sampling, w1) ─────────────────────────────────────────
        if (scene.options.max_depth < 0 || depth < scene.options.max_depth - 1) {
            Real light_pmf_u = next_pcg32_real<Real>(rng);
            int light_id = sample_light(scene, light_pmf_u);
            if (light_id >= 0) {
                const Light& light = scene.lights[light_id];
                Real light_pmf_val = light_pmf(scene, light_id);
                Vector2 uv_light{next_pcg32_real<Real>(rng), next_pcg32_real<Real>(rng)};
                Real shape_u = next_pcg32_real<Real>(rng);
                PointAndNormal light_pt =
                    sample_point_on_light(light, vertex.position, uv_light, shape_u, scene);

                Vector3 to_light = light_pt.position - vertex.position;
                Real dist2 = dot(to_light, to_light);
                Real dist = std::sqrt(dist2);
                Vector3 wi = to_light / dist;

                Real cos_theta_surf = std::max(dot(frame.n, wi), Real(0));
                Real cos_theta_light = std::max(-dot(light_pt.normal, wi), Real(0));
                if (cos_theta_surf > 0 && cos_theta_light > 0) {
                    Real eps = get_shadow_epsilon(scene);
                    Ray shadow_ray{vertex.position, wi, eps, (1 - eps) * dist};
                    if (!occluded(scene, shadow_ray)) {
                        GaussianMixture1D Le_gspec = light_emission_gspec(light);
                        Real pdf_light = pdf_point_on_light(light, light_pt,
                            vertex.position, scene) * light_pmf_val;
                        if (pdf_light > 0) {
                            // G = cos_light / dist² (lajolla convention: cos_surf
                            // is included in apply_material_operator via eval-like cos/π)
                            Real G = cos_theta_light / dist2;
                            Real geo_factor = G / pdf_light;
                            GaussianMixture1D contrib = apply_chain_backward(
                                path, diag, fluor, (fluor && !fluor->empty()),
                                cos_theta_surf, Le_gspec);
                            Vector3 dir_view = -ray.dir;
                            Real pdf_bsdf_sa = pdf_sample_bsdf(mat, dir_view, wi, vertex, scene.texture_pool);
                            Real p2 = pdf_bsdf_sa * G;
                            Real w1 = (p2 > 0) ? (pdf_light * pdf_light) / (pdf_light * pdf_light + p2 * p2) : Real(1);
                            radiance += gauss_spectrum_to_rgb(contrib) * geo_factor * w1;
                        }
                    }
                }
            }
        }

        // ── Russian roulette (full spectral→RGB per paper/reference) ──
        if (depth >= scene.options.rr_depth) {
            Vector3 beta_rgb = gauss_spectrum_to_rgb(beta);
            Real rr_prob = std::min(
                std::max({beta_rgb[0], beta_rgb[1], beta_rgb[2]}), Real(0.95));
            if (rr_prob < 1e-8 || next_pcg32_real<Real>(rng) >= rr_prob) break;
            scale_mixture_inplace(beta, Real(1) / rr_prob);
        }

        // ── Sample BSDF ──────────────────────────────────────────────────────
        Vector2 bsdf_rnd{next_pcg32_real<Real>(rng), next_pcg32_real<Real>(rng)};
        Vector3 dir_out = gilo_sample_cos_hemisphere(bsdf_rnd, frame);

        Real cos_out = std::max(dot(frame.n, dir_out), Real(0));
        if (cos_out <= 0) break;
        Real pdf_bsdf = cos_out / c_PI;

        // Stash for MIS and backward path (next hit may be a light)
        have_prev = true;
        prev_vertex = vertex;
        prev_diag = diag;
        prev_fluor = fluor;
        prev_has_fluor = (fluor && !fluor->empty());
        prev_cos_out = cos_out;
        prev_pdf_bsdf = pdf_bsdf;

        // ── Update throughput β ──────────────────────────────────────────────
        if (fluor && !fluor->empty()) {
            GaussianMixture1D beta_new = apply_1d_operator_transposed(*fluor, beta);
            GaussianMixture1D beta_diag = apply_diag_operator(diag, beta);
            beta = concat_mixture(
                scale_mixture(beta_new,  cos_out / (c_PI * pdf_bsdf)),
                scale_mixture(beta_diag, cos_out / (c_PI * pdf_bsdf)));
        } else {
            beta = scale_mixture(
                apply_diag_operator(diag, beta),
                cos_out / (c_PI * pdf_bsdf));
        }

        // Prune + stochastic summation (paper Eq. 20)
        {
            GaussianMixture1D pruned;
            for (const auto& g : beta)
                if (std::abs(g.weight) > 1e-8 && std::isfinite(g.weight))
                    pruned.push_back(g);
            if (pruned.empty()) break;
            beta = (pruned.size() > (size_t)GILO_MAX_LOBES)
                ? sample_mixture_stochastic(pruned, GILO_STOCHASTIC_N,
                    [&]() { return next_pcg32_real<Real>(rng); })
                : pruned;
        }

        specular_bounce = false;
        ray = Ray{vertex.position, dir_out,
                  get_intersection_epsilon(scene), infinity<Real>()};
        ray_diff = RayDifferential{Real(0), Real(0)};
    }

    // Clamp to remove fireflies (spectral mixtures can produce extreme outliers)
    constexpr Real MAX_PIXEL_VALUE = 50.0;
    radiance[0] = std::min(std::max(Real(0), radiance[0]), MAX_PIXEL_VALUE);
    radiance[1] = std::min(std::max(Real(0), radiance[1]), MAX_PIXEL_VALUE);
    radiance[2] = std::min(std::max(Real(0), radiance[2]), MAX_PIXEL_VALUE);
    return radiance;
}

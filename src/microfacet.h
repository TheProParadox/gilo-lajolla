#pragma once

#include "lajolla.h"
#include "spectrum.h"

/// A microfacet model assumes that the surface is composed of infinitely many little mirrors/glasses.
/// The orientation of the mirrors determines the amount of lights reflected.
/// The distribution of the orientation is determined empirically.
/// The distribution that fits the best to the data we have so far (which is not a lot of data)
/// is from Trowbridge and Reitz's 1975 paper "Average irregularity representation of a rough ray reflection",
/// wildly known as "GGX" (seems to stand for "Ground Glass X" https://twitter.com/CasualEffects/status/783018211130441728).
/// 
/// We will use a generalized version of GGX called Generalized Trowbridge and Reitz (GTR),
/// proposed by Brent Burley and folks at Disney (https://www.disneyanimation.com/publications/physically-based-shading-at-disney/)
/// as our normal distribution function. GTR2 is equivalent to GGX.

/// Schlick's Fresnel equation approximation
/// from "An Inexpensive BRDF Model for Physically-based Rendering", Schlick
/// https://citeseerx.ist.psu.edu/viewdoc/download?doi=10.1.1.50.2297&rep=rep1&type=pdf
/// See "Memo on Fresnel equations" from Sebastien Lagarde
/// for a really nice introduction.
/// https://seblagarde.wordpress.com/2013/04/29/memo-on-fresnel-equations/
// Helper to get "one" value for a type
template <typename T>
inline T get_one() {
    return T(Real(1));
}

template <>
inline Spectrum get_one<Spectrum>() {
    return make_const_spectrum(Real(1));
}

template <typename T>
inline T schlick_fresnel(const T &F0, Real cos_theta) {
    return F0 + (get_one<T>() - F0) *
        pow(max(1 - cos_theta, Real(0)), Real(5));
}

// https://renderwonk.com/publications/wp-generalization-adobe/gen-adobe.pdf
inline Spectrum schlick_generalized_fresnel(
    const Spectrum &base_clr,
    Real h_dot_out,
    Real alpha,
    Real tint_strength,
    const Spectrum &tint
) {
    Real cos82 = 0.13917310096; // cos(82°), for θ_max
    Spectrum r90 = make_const_spectrum(Real(1.0));

    Spectrum lazanyi_numerator = (r90 - base_clr + (base_clr - tint) * pow(Real(1) - cos82, alpha)) * tint_strength;
    Real lazanyi_denominator = cos82 * pow(1 - cos82, 6);
    Spectrum lazanyi_a = lazanyi_numerator / lazanyi_denominator;

    Spectrum f = base_clr + (r90 - base_clr) * pow(1 - h_dot_out, alpha) - lazanyi_a * h_dot_out * pow(1 - h_dot_out, 6);
    f.x = clamp(f.x, Real(0), Real(1));
    f.y = clamp(f.y, Real(0), Real(1));
    f.z = clamp(f.z, Real(0), Real(1));
    return f;
}


/// Fresnel equation of a dielectric interface.
/// https://seblagarde.wordpress.com/2013/04/29/memo-on-fresnel-equations/
/// n_dot_i: abs(cos(incident angle))
/// n_dot_t: abs(cos(transmission angle))
/// eta: eta_transmission / eta_incident
inline Real fresnel_dielectric(Real n_dot_i, Real n_dot_t, Real eta) {
    assert(n_dot_i >= 0 && n_dot_t >= 0 && eta > 0);
    Real rs = (n_dot_i - eta * n_dot_t) / (n_dot_i + eta * n_dot_t);
    Real rp = (eta * n_dot_i - n_dot_t) / (eta * n_dot_i + n_dot_t);
    Real F = (rs * rs + rp * rp) / 2;
    return F;
}

/// https://seblagarde.wordpress.com/2013/04/29/memo-on-fresnel-equations/
/// This is a specialized version for the code above, only using the incident angle.
/// The transmission angle is derived from 
/// n_dot_i: cos(incident angle) (can be negative)
/// eta: eta_transmission / eta_incident
inline Real fresnel_dielectric(Real n_dot_i, Real eta) {
    assert(eta > 0);
    Real n_dot_t_sq = 1 - (1 - n_dot_i * n_dot_i) / (eta * eta);
    if (n_dot_t_sq < 0) {
        // total internal reflection
        return 1;
    }
    Real n_dot_t = sqrt(n_dot_t_sq);
    return fresnel_dielectric(fabs(n_dot_i), n_dot_t, eta);
}

inline void AnisoTransform(const Real& roughness, const Real& aniso, Real& alpha_x, Real& alpha_y) {
    Real r2 = roughness * roughness;
    Real aspect = sqrt(1 - aniso * 0.9);
    alpha_x = max(Real(0.0001), r2 / aspect);
    alpha_y = max(Real(0.0001), r2 * aspect);
}

inline Real GTR2(Real n_dot_h, Real roughness) {
    Real alpha = roughness * roughness;
    Real a2 = alpha * alpha;
    Real t = 1 + (a2 - 1) * n_dot_h * n_dot_h;
    return a2 / (c_PI * t*t);
}

inline Real GTR2Aniso(Vector3f h, Real alpha_x, Real alpha_y){
    Real t = (h.x * h.x) / (alpha_x * alpha_x) + (h.y * h.y) / (alpha_y * alpha_y) + h.z * h.z;
    return 1 / (c_PI * alpha_x * alpha_y * t * t);
}

inline Real GTR1(Real n_dot_h, Real alpha_g) {
    Real a2 = alpha_g * alpha_g;
    Real t = 1 + (a2 - 1) * n_dot_h * n_dot_h;
    return (a2-1) / (c_PI * log(a2) * t);
}

inline Real GGX(Real n_dot_h, Real roughness) {
    return GTR2(n_dot_h, roughness);
}

/// The masking term models the occlusion between the small mirrors of the microfacet models.
/// See Eric Heitz's paper "Understanding the Masking-Shadowing Function in Microfacet-Based BRDFs"
/// for a great explanation.
/// https://jcgt.org/published/0003/02/03/paper.pdf
/// The derivation is based on Smith's paper "Geometrical shadowing of a random rough surface".
/// Note that different microfacet distributions have different masking terms.
inline Real smith_masking_gtr2(const Vector3 &v_local, Real roughness) {
    Real alpha = roughness * roughness;
    Real a2 = alpha * alpha;
    Vector3 v2 = v_local * v_local;
    Real Lambda = (-1 + sqrt(1 + (v2.x * a2 + v2.y * a2) / v2.z)) / 2;
    return 1 / (1 + Lambda);
}

inline Real smith_masking_gtr2_aniso(const Vector3 &v_local, Real alpha_x, Real alpha_y) {
    Real x_part = v_local.x * alpha_x;
    Real y_part = v_local.y * alpha_y;

    Real Lambda = (-1 + sqrt(1 + (x_part * x_part + y_part * y_part) / v_local.z / v_local.z) ) / 2;
    return 1 / (1 + Lambda);
}

/// See "Sampling the GGX Distribution of Visible Normals", Heitz, 2018.
/// https://jcgt.org/published/0007/04/01/
/// Anisotropic version (internal implementation)
inline Vector3 sample_visible_normals_impl(const Vector3 &local_dir_in, Real alpha_x, Real alpha_y, const Vector2 &rnd_param) {
    // The incoming direction is in the "ellipsodial configuration" in Heitz's paper
    if (local_dir_in.z < 0) {
        // Ensure the input is on top of the surface.
        return -sample_visible_normals_impl(-local_dir_in, alpha_x, alpha_y, rnd_param);
    }

    // Transform the incoming direction to the "hemisphere configuration".
    Vector3 hemi_dir_in = normalize(
        Vector3{alpha_x * local_dir_in.x, alpha_y * local_dir_in.y, local_dir_in.z});

    // Parameterization of the projected area of a hemisphere.
    // First, sample a disk.
    Real r = sqrt(rnd_param.x);
    Real phi = 2 * c_PI * rnd_param.y;
    Real t1 = r * cos(phi);
    Real t2 = r * sin(phi);
    // Vertically scale the position of a sample to account for the projection.
    Real s = (1 + hemi_dir_in.z) / 2;
    t2 = (1 - s) * sqrt(1 - t1 * t1) + s * t2;
    // Point in the disk space
    Vector3 disk_N{t1, t2, sqrt(max(Real(0), 1 - t1*t1 - t2*t2))};

    // Reprojection onto hemisphere -- we get our sampled normal in hemisphere space.
    Frame hemi_frame(hemi_dir_in);
    Vector3 hemi_N = to_world(hemi_frame, disk_N);

    // Transforming the normal back to the ellipsoid configuration
    return normalize(Vector3{alpha_x * hemi_N.x, alpha_y * hemi_N.y, max(Real(0), hemi_N.z)});
}

/// Anisotropic version (public interface)
inline Vector3 sample_visible_normals(const Vector3 &local_dir_in, Real alpha_x, Real alpha_y, const Vector2 &rnd_param) {
    return sample_visible_normals_impl(local_dir_in, alpha_x, alpha_y, rnd_param);
}

/// Isotropic version (for backward compatibility)
inline Vector3 sample_visible_normals(const Vector3 &local_dir_in, Real alpha, const Vector2 &rnd_param) {
    return sample_visible_normals_impl(local_dir_in, alpha, alpha, rnd_param);
}
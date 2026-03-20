#include "../microfacet.h"

// Disney Clearcoat BRDF: An achromatic specular component with modified NDF
// Implements Equation 11: fclearcoat = Fc * Dc * Gc / (4|n·ωin|)
Spectrum eval_op::operator()(const DisneyClearcoat &bsdf) const {
    if (dot(vertex.geometric_normal, dir_in) < 0 ||
            dot(vertex.geometric_normal, dir_out) < 0) {
        // No light below the surface
        return make_zero_spectrum();
    }
    Frame frame = vertex.shading_frame;
    if (dot(frame.n, dir_in) <= 0) {
        return make_zero_spectrum();
    }
    // Homework 1: implement this!
    
    // Compute half-vector for microfacet model
    Vector3 h_vec = normalize(dir_in + dir_out);
    Real ndh = dot(frame.n, h_vec);
    Real ndin = dot(frame.n, dir_in);
    Real ndout = dot(frame.n, dir_out);
    Real hdout = dot(h_vec, dir_out);
    if (ndout <= 0 || ndh <= 0) {
        return make_zero_spectrum();
    }

    // Map clearcoatGloss to alpha_g (Equation 14)
    // Higher gloss -> lower alpha (more specular)
    Real ccGloss = eval(bsdf.clearcoat_gloss, vertex.uv, vertex.uv_screen_size, texture_pool);
    Real alpha_g = (1 - ccGloss) * 0.1 + ccGloss * 0.001;

    // Schlick Fresnel with hard-coded η = 1.5 (Equation 13)
    // R0(η=1.5) = (1.5-1)²/(1.5+1)² = 0.04
    Real R0 = 0.04; //(1.5 - 1)^2 / (1.5 + 1)^2

    // Compute Fresnel term using half-vector
    Real Fc = schlick_fresnel(R0, fabs(hdout));
    // Modified GTR1 normal distribution (Equation 12)
    Real Dc = GTR1(ndh, alpha_g);
    // Smith masking with fixed roughness 0.25 (isotropic)
    Real Gc = smith_masking_gtr2_aniso(to_local(frame, dir_in), 0.25, 0.25) *
               smith_masking_gtr2_aniso(to_local(frame, dir_out), 0.25, 0.25);

    // Cook-Torrance microfacet BRDF (Equation 11)
    Real fcc = Fc * Dc * Gc / (Real(4) * ndin);
    return make_const_spectrum(fcc) * fmax(ndout, Real(0));
}

Real pdf_sample_bsdf_op::operator()(const DisneyClearcoat &bsdf) const {
    if (dot(vertex.geometric_normal, dir_in) < 0 ||
            dot(vertex.geometric_normal, dir_out) < 0) {
        // No light below the surface
        return 0;
    }
    // Flip the shading frame if it is inconsistent with the geometry normal
    Frame frame = vertex.shading_frame;
    if (dot(frame.n, dir_in) <= 0) {
        return 0;
    }
    // Homework 1: implement this!
    // PDF for importance sampling Dc|n·h|/(4|h·ωout|)
    Vector3 h_vec = normalize(dir_in + dir_out);
    Real ndout = dot(frame.n, dir_out);
    Real ndh = dot(frame.n, h_vec);
    if (ndout <= 0 || ndh <= 0) {
        return 0;
    }

    Real ccGloss = eval(bsdf.clearcoat_gloss, vertex.uv, vertex.uv_screen_size, texture_pool);
    Real alpha_g = (1 - ccGloss) * 0.1 + ccGloss * 0.001;

    // PDF proportional to Dc distribution
    Real Dc = GTR1(ndh, alpha_g);

    return Dc * ndh / (4 * ndout);
}

std::optional<BSDFSampleRecord>
        sample_bsdf_op::operator()(const DisneyClearcoat &bsdf) const {
    if (dot(vertex.geometric_normal, dir_in) < 0) {
        // No light below the surface
        return {};
    }
    // Flip the shading frame if it is inconsistent with the geometry normal
    Frame frame = vertex.shading_frame;
    if (dot(frame.n, dir_in) <= 0) {
        return {};
    }
    // Homework 1: implement this!
    // Importance sample Dc distribution using Equation 15
    // Sample micro normal in local frame using inverse CDF
    Real ccGloss = eval(bsdf.clearcoat_gloss, vertex.uv, vertex.uv_screen_size, texture_pool);
    Real alpha_val = (1 - ccGloss) * 0.1 + ccGloss * 0.001;
    Real a2 = alpha_val * alpha_val;

    // Sample elevation angle: cos(helevation) = sqrt((1 - α²^(1-u₀)) / (1 - α²))
    Real h_elev = acos(sqrt((1-pow(a2, 1-rnd_param_uv[0])) / (1-a2)));
    // Sample azimuth angle uniformly
    Real h_azim = 2 * c_PI * rnd_param_uv[1];

    // Construct local micro normal from spherical coordinates
    Vector3 h_local;
    h_local.x = sin(h_elev) * cos(h_azim);
    h_local.y = sin(h_elev) * sin(h_azim);
    h_local.z = cos(h_elev);

    // Transform to world space and reflect incoming direction
    Vector3 h_vec = to_world(frame, h_local);
    Vector3 refl = normalize(-dir_in + 2 * dot(dir_in, h_vec) * h_vec);
    return BSDFSampleRecord{
        refl,
        Real(0) /* eta */, ccGloss /* roughness */
    };
}

TextureSpectrum get_texture_op::operator()(const DisneyClearcoat &bsdf) const {
    return make_constant_spectrum_texture(make_zero_spectrum());
}
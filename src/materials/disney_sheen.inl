#include "../microfacet.h"

Spectrum eval_op::operator()(const DisneySheen &bsdf) const {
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
    // Disney Sheen BRDF: Models retroreflection at grazing angles (e.g., cloth)
    // Implements Equation 18: fsheen = Csheen(1 - |h·ωout|)^5|n·ωout|
    
    // Evaluate material parameters
    Spectrum baseColor = eval(bsdf.base_color, vertex.uv, vertex.uv_screen_size, texture_pool);
    Real sheenTint = eval(bsdf.sheen_tint, vertex.uv, vertex.uv_screen_size, texture_pool);
    
    // Compute color tint: normalized base color (preserves hue/saturation)
    Real lum = luminance(baseColor);
    Spectrum tint = make_const_spectrum(Real(1));
    if (lum > 0) tint = baseColor / lum;

    // Blend between white and tinted color based on sheenTint
    // Csheen = (1-sheenTint) + sheenTint·Ctint
    Spectrum sheen_val = (1 - sheenTint) + sheenTint * tint;
    Vector3 h_vec = normalize(dir_in + dir_out);
    
    // Modified Schlick Fresnel: (1 - |h·ωout|)^5 models grazing angle response
    return sheen_val * pow(1 - abs(dot(h_vec, dir_out)), 5) * max(Real(0), dot(frame.n, dir_out));
}

Real pdf_sample_bsdf_op::operator()(const DisneySheen &bsdf) const {
    if (dot(vertex.geometric_normal, dir_in) < 0 ||
            dot(vertex.geometric_normal, dir_out) < 0) {
        // No light below the surface
        return 0;
    }
    Frame frame = vertex.shading_frame;
    if (dot(frame.n, dir_in) <= 0) {
        return 0;
    }

    // Homework 1: implement this!
    return fmax(dot(frame.n, dir_out), Real(0)) / c_PI;
}

std::optional<BSDFSampleRecord>
        sample_bsdf_op::operator()(const DisneySheen &bsdf) const {
    if (dot(vertex.geometric_normal, dir_in) < 0) {
        // No light below the surface
        return {};
    }
    Frame frame = vertex.shading_frame;
    if (dot(frame.n, dir_in) <= 0) {
        return {};
    }

    // Homework 1: implement this!
    return BSDFSampleRecord{
        to_world(frame, sample_cos_hemisphere(rnd_param_uv)),
        Real(0) /* eta */, Real(1) /* roughness */ };
}

TextureSpectrum get_texture_op::operator()(const DisneySheen &bsdf) const {
    return bsdf.base_color;
}
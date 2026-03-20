#include "../microfacet.h"

Spectrum eval_op::operator()(const DisneyMetal &bsdf) const {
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
    // Disney Metal BRDF: Cook-Torrance microfacet model with anisotropic GGX
    // Implements Equation 6: fmetal = Fm * Dm * Gm / (4|n·ωin|)
    
    // Compute half-vector for microfacet model
    Vector3 h_vec = normalize(dir_in + dir_out);
    if(length_squared(h_vec) == 0) h_vec = frame.n;

    Real ndh = dot(frame.n, h_vec);
    Real ndin = dot(frame.n, dir_in);
    Real ndout = dot(frame.n, dir_out);
    Real hdout = dot(h_vec, dir_out);
    if (ndout <= 0 || ndh <= 0) {
        return make_zero_spectrum();
    }

    // Evaluate material parameters
    Spectrum baseColor = eval(bsdf.base_color, vertex.uv, vertex.uv_screen_size, texture_pool);
    Real rough = eval(bsdf.roughness, vertex.uv, vertex.uv_screen_size, texture_pool);
    rough = std::clamp(rough, Real(0.01), Real(1));
    Real aniso = eval(bsdf.anisotropic, vertex.uv, vertex.uv_screen_size, texture_pool);
    
    // Convert roughness and anisotropic to alpha_x, alpha_y (Equation 9)
    Real ax, ay;
    AnisoTransform(rough, aniso, ax, ay);

    Spectrum tint = Spectrum(0.0, 1.0, 0.0);
    Real tint_strength = 1.0;
    
    // Schlick Fresnel approximation (Equation 7)
    // Fm = baseColor + (1-baseColor)(1 - |h·ωout|)^5
    Spectrum Fm = schlick_fresnel(baseColor, hdout);
    // Spectrum Fm = schlick_generalized_fresnel(baseColor, hdout, 5.0, tint_strength, tint);

    // Anisotropic GGX normal distribution (Equation 8)
    Vector3f h_local = to_local(frame, h_vec);
    Real Dm = GTR2Aniso(h_local, ax, ay);
    // Anisotropic Smith masking-shadowing term (Equation 10)
    Real Gm = smith_masking_gtr2_aniso(to_local(frame, dir_in), ax, ay) *
               smith_masking_gtr2_aniso(to_local(frame, dir_out), ax, ay);

    // Cook-Torrance microfacet BRDF
    return Fm * Dm * Gm / (4 * ndin);
}

Real pdf_sample_bsdf_op::operator()(const DisneyMetal &bsdf) const {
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
    Vector3 h_vec = normalize(dir_in + dir_out);
    Real ndout = dot(frame.n, dir_out);
    Real ndh = dot(frame.n, h_vec);
    Real hdin = dot(h_vec, dir_in);
    if (ndout <= 0 || ndh <= 0) {
        return 0;
    }

    Real rough = eval(bsdf.roughness, vertex.uv, vertex.uv_screen_size, texture_pool);
    rough = std::clamp(rough, Real(0.01), Real(1));
    Real aniso = eval(bsdf.anisotropic, vertex.uv, vertex.uv_screen_size, texture_pool);
    Real ax, ay;
    AnisoTransform(rough, aniso, ax, ay);

    Vector3f h_local = to_local(frame, h_vec);
    Real D = GTR2Aniso(h_local, ax, ay);

    return D / (4 * hdin);
}

std::optional<BSDFSampleRecord>
        sample_bsdf_op::operator()(const DisneyMetal &bsdf) const {
    if (dot(vertex.geometric_normal, dir_in) < 0) {
        // No light below the surface
        return {};
    }
    Frame frame = vertex.shading_frame;
    if (dot(frame.n, dir_in) <= 0) {
        return {};
    }
    
    // Homework 1: implement this!
    // Importance sample using visible normal sampling (Heitz 2018)
    // Samples Dm * G(ωin) / (4|n·ωin|) for better efficiency
    Real rough = eval(bsdf.roughness, vertex.uv, vertex.uv_screen_size, texture_pool);
    rough = std::clamp(rough, Real(0.01), Real(1));
    Real aniso = eval(bsdf.anisotropic, vertex.uv, vertex.uv_screen_size, texture_pool);    
    Real ax, ay;
    AnisoTransform(rough, aniso, ax, ay);

    // Sample visible microfacet normal in local frame (anisotropic)
    Vector3 local_dir_in = to_local(frame, dir_in);
    Vector3 local_micro_normal = sample_visible_normals(local_dir_in, ax, ay, rnd_param_uv);
    
    // Transform to world space and compute reflection direction
    Vector3 h_vec = to_world(frame, local_micro_normal);
    Vector3 refl = normalize(-dir_in + 2 * dot(dir_in, h_vec) * h_vec);
    return BSDFSampleRecord{
        refl,
        Real(0) /* eta */, rough /* roughness */
    };
}

TextureSpectrum get_texture_op::operator()(const DisneyMetal &bsdf) const {
    return bsdf.base_color;
}
#include "lajolla.h"

Spectrum eval_op::operator()(const DisneyDiffuse &bsdf) const {
    if (dot(vertex.geometric_normal, dir_in) < 0 ||
            dot(vertex.geometric_normal, dir_out) < 0) {
        // No light below the surface
        return make_zero_spectrum();
    }

    Frame frame = vertex.shading_frame;
    Real ndin = dot(frame.n, dir_in);
    Real ndout = dot(frame.n, dir_out);
    if (ndin <= 0 || ndout <= 0) {
        return make_zero_spectrum();
    }

    // Homework 1: implement this!
    // Disney Diffuse BRDF: Combines base diffuse and subsurface scattering approximation
    // Implements Equation 5: fdiffuse = (1-subsurface)·fbaseDiffuse + subsurface·fsubsurface
    
    // Evaluate material parameters
    Spectrum baseColor = eval(bsdf.base_color, vertex.uv, vertex.uv_screen_size, texture_pool);
    Real rough = eval(bsdf.roughness, vertex.uv, vertex.uv_screen_size, texture_pool);
    Real subsurface = eval(bsdf.subsurface, vertex.uv, vertex.uv_screen_size, texture_pool);

    // Compute half-vector for Fresnel calculations
    Vector3 h = dir_in + dir_out;
    if(length_squared(h) == 0) h = frame.n;
    h = normalize(h);
    Real hdout = max(0.0, dot(h, dir_out));

    // Schlick Fresnel approximation helper
    auto FresnelSchlick = [](Real F0, Real cosTheta) {
        return 1.0 + (F0 - 1.0) * pow(1.0 - cosTheta, 5);
    };

    // Subsurface scattering factor (Equation 4)
    Real FSS90 = rough * hdout * hdout;
    
    // Subsurface coefficient using modified Lommel-Seeliger law (Equation 3)
    Real denominator = ndin + ndout;
    if(denominator < 0.06) denominator = 0.06;
    Real ssCoeff = 1.25 * (FresnelSchlick(FSS90, ndin) * FresnelSchlick(FSS90, ndout) * (1.0 / denominator - 0.5) + 0.5);

    /* 2012 Disney */
    // Real FD90 = 0.5 + 2 * FSS90;
    // Real baseCoeff = FresnelSchlick(FD90, ndin) * FresnelSchlick(FD90, ndout);
    // return base_color / c_PI * ( (1.0 - subsurface) * baseCoeff + subsurface * ssCoeff ) * ndout;
    
    /* 2015 Disney - Enhanced with retroreflection */
    // Retroreflection term: models peak at grazing angles for rough materials
    Real FL = pow((1 - ndin), Real(5));
    Real FV = pow((1 - ndout), Real(5));
    Real Rr = 2 * FSS90;
    Real retroCoeff = Rr * (FL + FV + FL * FV * (Rr - 1));
    // Blend between base diffuse and subsurface based on subsurface parameter
    Real lambertCoeff = (1.0 - subsurface) + subsurface * ssCoeff;
    return baseColor / c_PI * (lambertCoeff * (1 - 0.5 * FL) * (1 - 0.5 * FV) + retroCoeff) * ndout;
}

Real pdf_sample_bsdf_op::operator()(const DisneyDiffuse &bsdf) const {
    if (dot(vertex.geometric_normal, dir_in) < 0 ||
            dot(vertex.geometric_normal, dir_out) < 0) {
        // No light below the surface
        return 0;
    }

    Frame frame = vertex.shading_frame;
    if (dot(frame.n, dir_in) < 0) {
        return 0;
    }
    
    // Homework 1: implement this!
    return fmax(dot(frame.n, dir_out), Real(0)) / c_PI;
}

std::optional<BSDFSampleRecord> sample_bsdf_op::operator()(const DisneyDiffuse &bsdf) const {
    if (dot(vertex.geometric_normal, dir_in) < 0) {
        // No light below the surface
        return {};
    }

    Frame frame = vertex.shading_frame;
    if (dot(frame.n, dir_in) < 0) {
        return {};
    }
    
    // Homework 1: implement this!
    Real rough = eval(bsdf.roughness, vertex.uv, vertex.uv_screen_size, texture_pool);
    
    Vector3 dir_out = to_world(frame, sample_cos_hemisphere(rnd_param_uv));
    if(dot(dir_out, frame.n) < 0) {
        std::cout << "dir_out: " << dir_out << std::endl;
        std::cout << "frame.n: " << frame.n << std::endl;
        exit(0);
    }

    return BSDFSampleRecord{
        to_world(frame, sample_cos_hemisphere(rnd_param_uv)),
        Real(0) /* eta */, rough /* roughness */};
}

TextureSpectrum get_texture_op::operator()(const DisneyDiffuse &bsdf) const {
    return bsdf.base_color;
}
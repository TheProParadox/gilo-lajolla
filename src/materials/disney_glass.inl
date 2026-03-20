#include "../microfacet.h"

inline Real square(Real x) { return x * x; }

// Disney Glass BSDF: Dielectric microfacet model with reflection and transmission
// Implements Equation 16: reflection and refraction cases
Spectrum eval_op::operator()(const DisneyGlass &bsdf) const {
    // Determine if ray is reflecting or refracting based on geometric normal
    bool reflect = dot(vertex.geometric_normal, dir_in) *
                   dot(vertex.geometric_normal, dir_out) > 0;
    // Flip the shading frame if it is inconsistent with the geometry normal
    Frame frame = vertex.shading_frame;
    if (dot(frame.n, dir_in) * dot(vertex.geometric_normal, dir_in) < 0) {
        frame = -frame;
    }
    // Homework 1: implement this!
    
    // Evaluate material parameters
    Spectrum baseColor = eval(bsdf.base_color, vertex.uv, vertex.uv_screen_size, texture_pool);
    Real rough = eval(bsdf.roughness, vertex.uv, vertex.uv_screen_size, texture_pool);
    Real aniso = eval(bsdf.anisotropic, vertex.uv, vertex.uv_screen_size, texture_pool);
    Real ax, ay;
    AnisoTransform(rough, aniso, ax, ay);

    // Determine if ray is inside or outside the object
    bool inner = dot(vertex.geometric_normal, dir_in) < 0;
    Real eta = inner ? 1 / bsdf.eta : bsdf.eta;

    Real ndin = fabs(dot(frame.n, dir_in));
    Real ndout = fabs(dot(frame.n, dir_out));

    // Compute generalized half-vector (Walter et al. 2007)
    // For reflection: h = normalize(ωin + ωout)
    // For refraction: h = normalize(ωin + η·ωout)
    Vector3 h_vec;
    if(reflect)h_vec = normalize(dir_in + dir_out); 
    else h_vec = normalize(-dir_in - eta * dir_out);
    // Handle edge case when vectors are nearly opposite
    if(length_squared(-dir_in - eta * dir_out) < 1e-3) {
        h_vec = normalize(cross(cross(dir_out, frame.n), dir_out));
    }
    if (dot(h_vec, frame.n) < 0) h_vec = -h_vec;

    Real hdin = dot(h_vec, dir_in); // cos(theta_i)
    Real hdout = dot(h_vec, dir_out); // cos(theta_t)

    // Actual dielectric Fresnel (Equation 17) - more accurate than Schlick for η ≈ 1
    Real Fg =  fresnel_dielectric(hdin, eta);
    // Anisotropic Smith masking-shadowing term
    Real Gg = smith_masking_gtr2_aniso(to_local(frame, dir_in), ax, ay) *
               smith_masking_gtr2_aniso(to_local(frame, dir_out), ax, ay);
    // Anisotropic GGX normal distribution
    Vector3f h_local = to_local(frame, h_vec);
    Real Dg = GTR2Aniso(h_local, ax, ay);
    
    if (reflect)
    {
        // Reflection case: fglass = baseColor * Fg * Dg * Gg / (4|n·ωin|)
        return baseColor * Fg * Gg * Dg / (4 * ndin);
    }
    else
    {
        // Refraction case: fglass = baseColor * (1-Fg) * Dg * Gg * |h·ωout + h·ωin| / (|n·ωin| * (η·h·ωin + h·ωout)²)
        // Note: Using baseColor instead of sqrt(baseColor) as per current implementation
        Real denom = hdin + hdout * eta;
        return baseColor * ((1 - Fg) * Gg * Dg * abs(hdin * hdout)) * eta * eta / (abs(ndin) * denom * denom);
        // return sqrt(baseColor) * ((1 - Fg) * Gg * Dg * abs(hdin * hdout)) / (abs(ndin) * denom * denom);
    }
}

Real pdf_sample_bsdf_op::operator()(const DisneyGlass &bsdf) const {
    bool reflect = dot(vertex.geometric_normal, dir_in) *
                   dot(vertex.geometric_normal, dir_out) > 0;
    // Flip the shading frame if it is inconsistent with the geometry normal
    Frame frame = vertex.shading_frame;
    if (dot(frame.n, dir_in) * dot(vertex.geometric_normal, dir_in) < 0) {
        frame = -frame;
    }
    // Homework 1: implement this!
    Spectrum baseColor = eval(bsdf.base_color, vertex.uv, vertex.uv_screen_size, texture_pool);
    Real rough = eval(bsdf.roughness, vertex.uv, vertex.uv_screen_size, texture_pool);
    Real aniso = eval(bsdf.anisotropic, vertex.uv, vertex.uv_screen_size, texture_pool);
    Real ax, ay;
    AnisoTransform(rough, aniso, ax, ay);


    bool inner = dot(vertex.geometric_normal, dir_in) < 0;
    Real eta = inner ? 1 / bsdf.eta : bsdf.eta;

    Vector3 h_vec;
    if(reflect)h_vec = normalize(dir_in + dir_out); 
    else h_vec = normalize(dir_in + eta * dir_out);
    if(length_squared(-dir_in - eta * dir_out) < 1e-3) {
        h_vec = normalize(cross(cross(dir_out, frame.n), dir_out));
    }
    if (dot(h_vec, frame.n) < 0) h_vec = -h_vec;

    Real hdin = dot(h_vec, dir_in);
    Real hdout = dot(h_vec, dir_out);


    Real Fg = fresnel_dielectric(hdin, eta);
    Vector3f h_local = to_local(frame, h_vec);
    Real Dg = GTR2Aniso(h_local, ax, ay);
    if (reflect) return (Fg * Dg) / (4 * fabs(hdin));
    else
    {
        Real num = hdin + hdout * eta;
        if (fabs(num) < 1e-4) num = 1e-4;
        Real jac = eta * eta / (num * num);
        return (1 - Fg) * Dg * fabs(hdout * hdin / dot(frame.n, dir_in)) * jac;
    }
}


Vector3 reflect(const Vector3 &i, const Vector3 &h) {
    return normalize(-i + 2 * dot(i, h) * h);
}

Vector3 refract(const Vector3 &i, const Vector3 &h, Real eta) {
    Real cos_theta_i = dot(i, h);
    Real sin2_theta_i = max(Real(0), 1 - cos_theta_i * cos_theta_i);
    Real sin2_theta_t = sin2_theta_i / (eta * eta);

    // Total Internal Reflection
    if (sin2_theta_t >= 1) return Vector3(0, 0, 0);
    auto half = h;
    if(cos_theta_i < 0) half = -h;

    Real cos_theta_t = sqrt(1 - sin2_theta_t);
    if (fabs(cos_theta_t) < 1e-6) cos_theta_t = 1e-6;
    return normalize(-i / eta + (fabs(cos_theta_i) / eta - cos_theta_t) * half + 1e-6 * half);
}

std::optional<BSDFSampleRecord>
        sample_bsdf_op::operator()(const DisneyGlass &bsdf) const {
    // Flip the shading frame if it is inconsistent with the geometry normal
    Frame frame = vertex.shading_frame;
    if (dot(frame.n, dir_in) * dot(vertex.geometric_normal, dir_in) < 0) {
        frame = -frame;
    }
    // Homework 1: implement this!
    // Importance sample using visible normal sampling, then decide reflection/refraction via Fresnel
    Real rough = eval(bsdf.roughness, vertex.uv, vertex.uv_screen_size, texture_pool);
    Real aniso = eval(bsdf.anisotropic, vertex.uv, vertex.uv_screen_size, texture_pool);
    Real ax, ay;
    AnisoTransform(rough, aniso, ax, ay);

    // Sample a micro normal and transform it to world space -- this is our half-vector
    bool inner = dot(vertex.geometric_normal, dir_in) < 0;
    Real eta = inner ? 1 / bsdf.eta : bsdf.eta;
    Vector3 local_in = to_local(frame, dir_in);
    Vector3 h_vec = to_world(frame, sample_visible_normals(local_in, ax, ay, rnd_param_uv));
    if (dot(h_vec, frame.n) < 0) h_vec = -h_vec;
    
    // Use Fresnel to probabilistically choose between reflection and refraction
    Real Fg = fresnel_dielectric(dot(h_vec, dir_in), eta);
    if (Fg > rnd_param_w)
    {
        // Reflection: reflect incoming direction over half-vector
        Vector3 refl = reflect(dir_in, h_vec);
        return BSDFSampleRecord{ refl, Real(0), rough };
    }
    else
    {
        // Refraction: compute refracted direction using Snell's law
        Vector3 refr = refract(dir_in, h_vec, eta);
        if(length_squared(refr) < 1e-6) return {}; // Total internal reflection
        return BSDFSampleRecord{ refr, eta, rough };
    }
}

TextureSpectrum get_texture_op::operator()(const DisneyGlass &bsdf) const {
    return bsdf.base_color;
}


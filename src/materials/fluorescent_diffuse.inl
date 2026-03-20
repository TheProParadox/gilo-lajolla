/// FluorescentDiffuse material — GILO spectral rendering extension.
/// In standard (RGB) mode: behaves exactly like Lambertian.
/// In GILO mode (gilo_path_tracing.h): uses diag_gspec + fluor_gspec.

Spectrum eval_op::operator()(const FluorescentDiffuse &bsdf) const {
    if (dot(vertex.geometric_normal, dir_in) < 0 ||
            dot(vertex.geometric_normal, dir_out) < 0) {
        return make_zero_spectrum();
    }
    Frame frame = vertex.shading_frame;
    if (dot(frame.n, dir_in) < 0) {
        frame = -frame;
    }
    return fmax(dot(frame.n, dir_out), Real(0)) *
           eval(bsdf.reflectance, vertex.uv, vertex.uv_screen_size, texture_pool) / c_PI;
}

Real pdf_sample_bsdf_op::operator()(const FluorescentDiffuse &bsdf) const {
    if (dot(vertex.geometric_normal, dir_in) < 0 ||
            dot(vertex.geometric_normal, dir_out) < 0) {
        return Real(0);
    }
    Frame frame = vertex.shading_frame;
    if (dot(frame.n, dir_in) < 0) {
        frame = -frame;
    }
    return fmax(dot(frame.n, dir_out), Real(0)) / c_PI;
}

std::optional<BSDFSampleRecord> sample_bsdf_op::operator()(const FluorescentDiffuse &bsdf) const {
    if (dot(vertex.geometric_normal, dir_in) < 0) {
        return {};
    }
    Frame frame = vertex.shading_frame;
    if (dot(frame.n, dir_in) < 0) {
        frame = -frame;
    }
    return BSDFSampleRecord{
        to_world(frame, sample_cos_hemisphere(rnd_param_uv)),
        Real(0) /* eta */, Real(1) /* roughness */};
}

TextureSpectrum get_texture_op::operator()(const FluorescentDiffuse &bsdf) const {
    return bsdf.reflectance;
}

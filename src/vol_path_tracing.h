#pragma once
#include "scene.h"
#include "pcg.h"

// Helper functions
void update_medium(const PathVertex &hit, Vector3 ray_dir, int &medium_id) {
    if (hit.interior_medium_id != hit.exterior_medium_id) {
        bool exiting = dot(hit.geometric_normal, ray_dir) > 0;  // watch out: normal flips at interface
        medium_id = exiting ? hit.exterior_medium_id : hit.interior_medium_id;
    }
}

std::pair<const Light &, int> sample_light(const Scene &scene, pcg32_state &rng) {
    Vector2 uv(next_pcg32_real<Real>(rng), next_pcg32_real<Real>(rng));
    Real light_pmf = next_pcg32_real<Real>(rng);
    Real shape_pmf = next_pcg32_real<Real>(rng);
    int light_id = sample_light(scene, light_pmf);
    return {scene.lights[light_id], light_id};
}

PointAndNormal sample_point_on_light(const Scene &scene, const Light &light, const Vector3 &ref_point, pcg32_state &rng) {
    Vector2 uv(next_pcg32_real<Real>(rng), next_pcg32_real<Real>(rng));
    Real shape_pmf = next_pcg32_real<Real>(rng);
    PointAndNormal light_pt = sample_point_on_light(light, ref_point, uv, shape_pmf, scene);
    return light_pt;
}

// The simplest volumetric renderer:
// single absorption only homogeneous volume
// only handle directly visible light sources
Spectrum vol_path_tracing_1(const Scene &scene,
                            int x, int y, /* pixel coordinates */
                            pcg32_state &rng) {
    // Homework 2: implememt this!
    int h = scene.camera.height;
    int w = scene.camera.width;
    // Jittered sample position for anti-aliasing
    Vector2 screen_pos((x + next_pcg32_real<Real>(rng)) / w,
                       (y + next_pcg32_real<Real>(rng)) / h);
    Ray ray = sample_primary(scene.camera, screen_pos);
    std::optional<PathVertex> isect = intersect(scene, ray);

    if (!isect) {
        return make_zero_spectrum();
    }

    PathVertex hit = *isect;
    // Distance through medium: Beer-Lambert law L = exp(-sigma_a * t) * L_e
    Real t = distance(ray.org, hit.position);
    Spectrum sigma_a = get_sigma_a(scene.media[0], hit.position);
    Spectrum transmittance = exp(-sigma_a * t);
    Spectrum Le = make_zero_spectrum();

    if (is_light(scene.shapes[hit.shape_id])) {
        Le = emission(hit, -ray.dir, scene);
    }

    return transmittance * Le;
}

// The second simplest volumetric renderer: 
// single monochromatic homogeneous volume with single scattering,
// no need to handle surface lighting, only directly visible light source
Spectrum vol_path_tracing_2(const Scene &scene,
                            int x, int y, /* pixel coordinates */
                            pcg32_state &rng) {
    // Homework 2: implememt this!
    int h = scene.camera.height;
    int w = scene.camera.width;
    Vector2 screen_pos((x + next_pcg32_real<Real>(rng)) / w,
                       (y + next_pcg32_real<Real>(rng)) / h);
    Ray ray = sample_primary(scene.camera, screen_pos);
    RayDifferential ray_diff = RayDifferential{Real(0), Real(0)};
    std::optional<PathVertex> isect = intersect(scene, ray, ray_diff);
    
    Real t_hit = infinity<Real>();
    Medium medium = scene.media[scene.camera.medium_id];
    PathVertex hit;
    if (isect) {
        hit = *isect;
        int medium_id = dot(hit.shading_frame.n, hit.geometric_normal) < 0 ? hit.interior_medium_id : hit.exterior_medium_id;
        medium = scene.media[medium_id];
        t_hit = distance(hit.position, ray.org);
    }

    // Homogeneous medium: sigma independent of position (Eq. 12 inverse CDF)
    Spectrum sigma_a = get_sigma_a(medium, Vector3(0, 0, 0));
    Spectrum sigma_s = get_sigma_s(medium, Vector3(0, 0, 0));
    Spectrum sigma_t = sigma_a + sigma_s;

    Real t = -log(1 - next_pcg32_real<Real>(rng)) / sigma_t[0]; 
    if (t >= t_hit) {
        // Reached surface: include emission. Eq. 13: trans/trans_pdf = 1 when t >= t_hit
        if (!is_light(scene.shapes[hit.shape_id])) {
            return make_zero_spectrum();
        }
        return emission(hit, -ray.dir, scene);
    } else {
        // Scattered in volume: single scattering (Eq. 9). Evaluate L_scatter1 via NEE.
        Vector3 scatter_pt = ray.org + t * ray.dir;

        // Next event estimation: sample point on light, compute geometry G and transmittance
        Vector2 light_uv(next_pcg32_real<Real>(rng), next_pcg32_real<Real>(rng));
        Real light_w = next_pcg32_real<Real>(rng);
        Real shape_w = next_pcg32_real<Real>(rng);
        int light_id = sample_light(scene, light_w);
        const Light &light = scene.lights[light_id];
        PointAndNormal light_sample = sample_point_on_light(light, scatter_pt, light_uv, shape_w, scene);

        Spectrum L_trans = make_zero_spectrum();
        Real pdf_trans = 0;
        {
            Real dist_to_light = distance(light_sample.position, scatter_pt);
            Vector3 dir_to_light = normalize(light_sample.position - scatter_pt);

            Real G = 0;
            Ray shadow_ray{scatter_pt, dir_to_light, get_shadow_epsilon(scene), dist_to_light - get_shadow_epsilon(scene)};
            if (!occluded(scene, shadow_ray))
                G = max(abs(dot(dir_to_light, light_sample.normal)), Real(0)) / (dist_to_light * dist_to_light);

            Real pdf_light = light_pmf(scene, light_id) *
                pdf_point_on_light(light, light_sample, scatter_pt, scene);

            Spectrum L_emit = make_zero_spectrum();
            if (pdf_light > 0 && G > 0)
                L_emit = emission(light, -dir_to_light, Real(0), light_sample, scene);

            PhaseFunction phase_function = get_phase_function(medium);
            Spectrum rho = eval(phase_function, -ray.dir, dir_to_light);

            Spectrum trans_to_light = exp(-dist_to_light * sigma_t);
            Real sigma_t_mono = sigma_t[0];

            L_trans = exp(-t * sigma_t_mono) * rho * G * trans_to_light * L_emit;
            pdf_trans = pdf_light * exp(-t * sigma_t_mono) * sigma_t_mono;
        }
        if (pdf_trans <= 0)
            // no light source below surface
            return make_zero_spectrum();


        return sigma_s * L_trans / pdf_trans;


        // BONUS: Equiangular sampling [Kulla 2012] + MIS with transmittance sampling.
        // Uncomment block below to enable. See hw2_readme.md for comparison images.
        /*
        Spectrum L_equi = make_zero_spectrum();
        Real pdf_equi = 0;
        {
            Vector3 dir_a = light_sample.position - ray.org;
            Real a = dot(dir_a, ray.dir) / length_squared(ray.dir);
            Real b = t_hit - a;
            Real D = length(ray.dir * a + ray.org - light_sample.position);
            Real theta_a = atan(a / D);
            Real theta_b = atan(b / D);

            Real u_rand = next_pcg32_real<Real>(rng);
            t = a + D * tan((theta_a + theta_b) * u_rand - theta_a);
            scatter_pt = ray.org + t * ray.dir;

            Real dist_to_light = distance(light_sample.position, scatter_pt);
            Vector3 dir_to_light = normalize(light_sample.position - scatter_pt);

            Real G = 0;
            Ray shadow_ray{scatter_pt, dir_to_light, get_shadow_epsilon(scene), dist_to_light - get_shadow_epsilon(scene)};
            if (!occluded(scene, shadow_ray))
                G = max(abs(dot(dir_to_light, light_sample.normal)), Real(0)) / (dist_to_light * dist_to_light);

            Real pdf_light = light_pmf(scene, light_id) * pdf_point_on_light(light, light_sample, scatter_pt, scene);
            Spectrum L_emit = make_zero_spectrum();
            if (pdf_light > 0 && G > 0)
                L_emit = emission(light, -dir_to_light, Real(0), light_sample, scene);

            PhaseFunction phase_function = get_phase_function(medium);
            Spectrum rho = eval(phase_function, -ray.dir, dir_to_light);
            Spectrum trans_to_light = exp(-dist_to_light * sigma_t);
            Real sigma_t_mono = sigma_t[0];

            L_equi = exp(-t * sigma_t_mono) * rho * G * trans_to_light * L_emit;
            pdf_equi = pdf_light * D / ((theta_a + theta_b) * (D*D + dist_to_light * dist_to_light));
        }

        Real pdf_sum = pdf_trans + pdf_equi;
        if (pdf_sum == 0)
            return make_zero_spectrum();
        return sigma_s * (L_trans + L_equi) / pdf_sum;
        */
    }
}

// The third volumetric renderer (not so simple anymore):
// multiple monochromatic homogeneous volumes with multiple scattering
// no need to handle surface lighting, only directly visible light source
Spectrum vol_path_tracing_3(const Scene &scene,
                            int x, int y, /* pixel coordinates */
                            pcg32_state &rng) {
    // Homework 2: implememt this!
    int h = scene.camera.height;
    int w = scene.camera.width;
    Vector2 screen_pos((x + next_pcg32_real<Real>(rng)) / w,
                       (y + next_pcg32_real<Real>(rng)) / h);
    Ray ray = sample_primary(scene.camera, screen_pos);
    RayDifferential ray_diff = RayDifferential{Real(0), Real(0)};
    int current_medium = scene.camera.medium_id;

    Spectrum current_path_throughput = Spectrum(1, 1, 1);
    Spectrum radiance = make_zero_spectrum();
    int bounces = 0;

    while (true) {
        bool scatter = false;
        std::optional<PathVertex> isect = intersect(scene, ray, ray_diff);
        Real t_hit = infinity<Real>();
        PathVertex hit;
        if (isect) {
            hit = *isect;
            t_hit = distance(ray.org, hit.position);
        }
        Spectrum transmittance = Spectrum(1, 1, 1);
        Real pdf_transmittance = 1;

        // Free-flight sampling (Eq. 12): t ~ sigma_t * exp(-sigma_t*t). If t < t_hit, scatter; else hit surface.
        if (current_medium >= 0) {
            Spectrum sigma_a = get_sigma_a(scene.media[current_medium], ray.org);
            Spectrum sigma_s = get_sigma_s(scene.media[current_medium], ray.org);
            Spectrum sigma_t_v = sigma_a + sigma_s;
            Real sigma_t = sigma_a.x + sigma_s.x;
            Real u = next_pcg32_real<Real>(rng);
            Real t = -log(1 - u) / sigma_t; 
            if (t < t_hit) {
                pdf_transmittance = exp(-sigma_t * t) * sigma_t;
                transmittance = exp(-sigma_t_v * t);
                scatter = true;
                ray.org = ray.org + t * ray.dir;
            } else {
                pdf_transmittance = exp(-sigma_t * t_hit);
                transmittance = exp(-sigma_t_v * t_hit);
            }
        }

        current_path_throughput *= transmittance / pdf_transmittance;

        // Reach surface: add emission (Eq. 14 boundary term exp(-sigma_t*t_hit)*L_e)
        if (!scatter && hit.shape_id >= 0) {
            Spectrum Le = make_zero_spectrum();
            if (is_light(scene.shapes[hit.shape_id])) {
                Le = emission(hit, -ray.dir, scene);
            }
            radiance += current_path_throughput * Le;
        }

        // opaque surface so path ends (no surface lighting, no NEE)
        if (bounces == scene.options.max_depth - 1 && scene.options.max_depth != -1) {
            break;
        }

        // Index-matching surface (material_id == -1): pass through, update medium, no scattering
        if (!scatter && isect) {
            if (hit.material_id == -1) {
                if (hit.interior_medium_id != hit.exterior_medium_id) {
                    bool getting_out = dot(hit.geometric_normal, ray.dir) > 0;  // ray dir into surface = entering
                    current_medium = getting_out ? hit.exterior_medium_id : hit.interior_medium_id;
                }
                ray.org = hit.position + ray.dir * get_intersection_epsilon(scene);
                bounces++;
                continue;
            }
        }

        if (scatter) {
            // Sample L_scatter via phase function (Eq. 15): throughput *= rho/pdf * sigma_s
            Vector2 phase_uv(next_pcg32_real<Real>(rng), next_pcg32_real<Real>(rng));
            PhaseFunction phase_f = get_phase_function(scene.media[current_medium]);
            auto next_dir_ = sample_phase_function(phase_f, -ray.dir, phase_uv);
            Vector3 next_dir;
            if (next_dir_) {
                next_dir = *next_dir_;
            }
            Spectrum phase = eval(phase_f, -ray.dir, next_dir);
            Real pdf_phase = pdf_sample_phase(phase_f, -ray.dir, next_dir);
            current_path_throughput *= (phase / pdf_phase) * get_sigma_s(scene.media[current_medium], ray.org);
            ray.dir = next_dir;
        } else {
            break;
        }

        // Russian roulette (Eq. 16): Prr = min(|throughput|, 0.95)
        Real rr_prob = 1;
        if (bounces >= scene.options.rr_depth) {
            rr_prob = min(length(current_path_throughput), 0.95);
            if (next_pcg32_real<Real>(rng) > rr_prob) {
                break;
            } else {
                current_path_throughput /= rr_prob;
            }
        }
        bounces++;
    }
    return radiance;
}

// The fourth volumetric renderer:
// multiple monochromatic homogeneous volumes with multiple scattering
// with MIS between next event estimation and phase function sampling
// still no surface lighting
Spectrum vol_path_tracing_4(const Scene &scene,
                            int x, int y, /* pixel coordinates */
                            pcg32_state &rng) {
    // Homework 2: implememt this!
    int h = scene.camera.height;
    int w = scene.camera.width;
    Vector2 screen_pos((x + next_pcg32_real<Real>(rng)) / w,
                       (y + next_pcg32_real<Real>(rng)) / h);
    Ray ray = sample_primary(scene.camera, screen_pos);
    int current_medium = scene.camera.medium_id;


    Spectrum current_path_throughput = Spectrum(1, 1, 1);
    Spectrum radiance = make_zero_spectrum();
    int bounces = 0;

    // MIS caches: dir_pdf (phase pdf), nee_p_cache (last scatter pos), multi_trans_pdf
    Real pdf_sampling_phase_cache = 0;
    Vector3 pos_cache = ray.org;
    Spectrum phase_cache = make_zero_spectrum();
    Real pdf_multi_trans_cache = 1;
    bool never_scatter = true;

    while (true) {
        bool scatter = false;
        std::optional<PathVertex> isect = intersect(scene, ray);
        Real t_hit = infinity<Real>();
        PathVertex hit;
        if (isect) {
            hit = *isect;
            t_hit = distance(ray.org, hit.position);
        }
        Spectrum transmittance = Spectrum(1, 1, 1);
        Real pdf_transmittance = 1;


        if (current_medium >= 0) {
            Spectrum sigma_a = get_sigma_a(scene.media[current_medium], ray.org);
            Spectrum sigma_s = get_sigma_s(scene.media[current_medium], ray.org);
            Spectrum sigma_t_v = sigma_a + sigma_s;
            Real sigma_t = sigma_a.x + sigma_s.x;  // the volume is monochromatic
            Real u = next_pcg32_real<Real>(rng);
            Real t = -log(1 - u) / sigma_t;
            if (t < t_hit) {
                pdf_transmittance = exp(-sigma_t * t) * sigma_t;
                transmittance = exp(-sigma_t_v * t);
                scatter = true;
                never_scatter = false;
                ray.org = ray.org + t * ray.dir;
            } else {
                pdf_transmittance = exp(-sigma_t * t_hit);
                transmittance = exp(-sigma_t_v * t_hit);
                ray.org = ray.org + t_hit * ray.dir;
            }
            pdf_multi_trans_cache *= pdf_transmittance;
        }

        current_path_throughput *= transmittance / pdf_transmittance;

        // Hit opaque surface: add emission. MIS if path scattered before (NEE could have hit light).
        if (!scatter && hit.material_id >= 0) {
            if (never_scatter) {
                // Direct visibility: NEE impossible. Full weight (no MIS).
                if (is_light(scene.shapes[hit.shape_id])) {
                    Spectrum Le = emission(hit, -ray.dir, scene);
                    radiance += current_path_throughput * Le;
                }
            } else {
                if (is_light(scene.shapes[hit.shape_id])) {
                    // pdf_nee uses pos_cache: NEE would have been issued from last scatter pt
                    int id = get_area_light_id(scene.shapes[hit.shape_id]);
                    Real pdf_nee = light_pmf(scene, id) * pdf_point_on_light(scene.lights[id],
                                                                             PointAndNormal{hit.position, hit.geometric_normal},
                                                                             pos_cache,
                                                                             scene);
                    Vector3 dir_out = normalize(hit.position - pos_cache);
                    Real G = abs(dot(dir_out, hit.geometric_normal)) / distance_squared(pos_cache, hit.position);
                    Real pdf_dir = pdf_sampling_phase_cache * pdf_multi_trans_cache * G;
                    Real w = (pdf_dir * pdf_dir) / (pdf_dir * pdf_dir + pdf_nee * pdf_nee);
                    // Real w = 0.0;  // debug: force phase sampling only
                    radiance += current_path_throughput * emission(hit, -ray.dir, scene) * w;
                }
            }
        }
        // v4: opaque surface → path ends (no surface lighting)
        if (bounces == scene.options.max_depth - 1 && scene.options.max_depth != -1) {
            break;
        }

        // hit index-matching surface
        if (!scatter && isect) {
            if (hit.material_id == -1) {
                if (hit.interior_medium_id != hit.exterior_medium_id) {
                    bool getting_out = dot(hit.geometric_normal, ray.dir) > 0;
                    current_medium = getting_out ? hit.exterior_medium_id : hit.interior_medium_id;
                }
                ray.org = hit.position + ray.dir * get_intersection_epsilon(scene);
                bounces++;
                continue;
            }
        }

        if (scatter) {
            // NEE: sample light, trace shadow ray through media (skip index-matching interfaces)
            auto [light, light_id] = sample_light(scene, rng);
            PointAndNormal p_light = sample_point_on_light(scene, light, ray.org, rng);

            Vector3 p_org = ray.org;
            Vector3 p = p_org;
            Real T_light = 1;
            int shadow_medium = current_medium;
            int shadow_bounces = 0;
            Real p_trans_dir = 1;
            while (true) {
                Ray shadow_ray = Ray{p, normalize(p_light.position - p), get_shadow_epsilon(scene), (1 - get_shadow_epsilon(scene)) * distance(p_light.position, p)};
                // Ray shadow_ray = Ray{p, normalize(p_light.position - p), Real(0), infinity<Real>()};  // tried this, self-intersection
                std::optional<PathVertex> intersection_ = intersect(scene, shadow_ray);
                Real t = distance(p, p_light.position);
                if (intersection_) {
                    t = distance(p, intersection_->position);
                }
                if (shadow_medium >= 0) {
                    Real sigma_t = get_sigma_a(scene.media[shadow_medium], p).x + get_sigma_s(scene.media[shadow_medium], p).x;
                    T_light *= exp(-sigma_t * t);
                    p_trans_dir *= exp(-sigma_t * t);
                }
                if (!intersection_) {
                    break;
                } else {
                    if (intersection_->material_id >= 0) {
                        // opaque blocks - was returning zero here before but breaks MIS
                        T_light = 0;
                        break;
                    }
                    shadow_bounces++;
                    if (scene.options.max_depth != -1 && bounces + shadow_bounces + 1 >= scene.options.max_depth) {
                        // return make_zero_spectrum();
                        T_light = 0;
                        break;
                    }
                    if (intersection_->material_id == -1) {
                        if (intersection_->interior_medium_id != intersection_->exterior_medium_id) {
                            bool getting_out = dot(intersection_->geometric_normal, shadow_ray.dir) > 0;
                            shadow_medium = getting_out ? intersection_->exterior_medium_id : intersection_->interior_medium_id;
                        }
                    }
                    p = p + t * shadow_ray.dir;
                }
            }

            Spectrum sigma_s = get_sigma_s(scene.media[current_medium], p_org);
            PhaseFunction phase_f = get_phase_function(scene.media[current_medium]);

            if (T_light > 0) {
                Vector3 dir_out = normalize(p_light.position - p_org);
                Real G = abs(dot(dir_out, p_light.normal)) / distance_squared(p_org, p_light.position);
                Spectrum Le_light = emission(light, -dir_out, Real(0), p_light, scene);
                Real pdf_nee = light_pmf(scene, light_id) * pdf_point_on_light(light, p_light, p_org, scene);
                Spectrum phase = eval(phase_f, -ray.dir, dir_out);
                Spectrum contribution = T_light * G * phase * Le_light / pdf_nee;
                Real pdf_phase = pdf_sample_phase(phase_f, -ray.dir, dir_out) * G * p_trans_dir;
                Real w = (pdf_nee * pdf_nee) / (pdf_nee * pdf_nee + pdf_phase * pdf_phase);  // power heuristic MIS
                radiance += current_path_throughput * sigma_s * contribution * w;
            }

            // Phase function sampling (continue path in volume)
            Vector2 phase_uv = Vector2{next_pcg32_real<Real>(rng), next_pcg32_real<Real>(rng)};
            auto next_dir_ = sample_phase_function(phase_f, -ray.dir, phase_uv);
            Vector3 next_dir;
            if (next_dir_) {
                next_dir = *next_dir_;
            }
            Spectrum phase = eval(phase_f, -ray.dir, next_dir);
            Real pdf_phase = pdf_sample_phase(phase_f, -ray.dir, next_dir);

            pos_cache = ray.org;
            phase_cache = phase;
            pdf_sampling_phase_cache = pdf_phase;
            pdf_multi_trans_cache = 1;  // reset: new segment from scatter vertex
            current_path_throughput *= (phase / pdf_phase) * sigma_s;
            ray.dir = next_dir;
        } else {
            // hit a surface
            break;
        }

        Real rr_prob = 1;
        if (bounces >= scene.options.rr_depth) {
            rr_prob = min(length(current_path_throughput), 0.95);
            if (next_pcg32_real<Real>(rng) > rr_prob) {
                break;
            } else {
                current_path_throughput /= rr_prob;
            }
        }
        bounces++;
    }
    return radiance;
}

// The fifth volumetric renderer:
// multiple monochromatic homogeneous volumes with multiple scattering
// with MIS between next event estimation and phase function sampling
// with surface lighting
Spectrum vol_path_tracing_5(const Scene &scene,
                            int x, int y, /* pixel coordinates */
                            pcg32_state &rng) {
    // Homework 2: implememt this!
    int h = scene.camera.height;
    int w = scene.camera.width;
    Vector2 screen_pos((x + next_pcg32_real<Real>(rng)) / w,
                       (y + next_pcg32_real<Real>(rng)) / h);
    Ray ray = sample_primary(scene.camera, screen_pos);
    int current_medium = scene.camera.medium_id;

    Spectrum current_path_throughput = Spectrum(1, 1, 1);
    Spectrum radiance = make_zero_spectrum();
    int bounces = 0;

    // Caches for calculating pdf of NEE.
    Vector3 pos_cache = ray.org;  // for NEE
    Real pdf_sampling_cache = 0;
    Real pdf_multi_trans_cache = 1;
    bool never_scatter_or_bsdf = true;

    while (true) {
        bool scatter = false;
        std::optional<PathVertex> isect = intersect(scene, ray);
        Real t_hit = infinity<Real>();
        PathVertex hit;
        if (isect) {
            hit = *isect;
            t_hit = distance(ray.org, hit.position);
        }
        Spectrum transmittance = make_const_spectrum(Real(1));
        Real pdf_transmittance = 1;

        if (current_medium >= 0) {
            Spectrum sigma_a = get_sigma_a(scene.media[current_medium], ray.org);
            Spectrum sigma_s = get_sigma_s(scene.media[current_medium], ray.org);
            Spectrum sigma_t_v = sigma_a + sigma_s;
            Real sigma_t = sigma_a.x + sigma_s.x;  // the volume is monochromatic
            Real u = next_pcg32_real<Real>(rng);
            Real t = -log(1 - u) / sigma_t;
            if (t < t_hit) {
                pdf_transmittance = exp(-sigma_t * t) * sigma_t;
                transmittance = exp(-sigma_t_v * t);
                scatter = true;
                ray.org = ray.org + t * ray.dir;
            } else {
                pdf_transmittance = exp(-sigma_t * t_hit);
                transmittance = exp(-sigma_t_v * t_hit);
                ray.org = ray.org + t_hit * ray.dir;
            }
            pdf_multi_trans_cache *= pdf_transmittance;
        }

        current_path_throughput *= transmittance / pdf_transmittance;

        // hit object
        if (!scatter && isect) {
            if (is_light(scene.shapes[hit.shape_id])) {
                if (never_scatter_or_bsdf) {
                    Spectrum Le = emission(hit, -ray.dir, scene);
                    radiance += current_path_throughput * Le;  // Direct hit: no MIS
                } else {
                    // MIS: phase/BSDF sampling could have reached this light
                    int id = get_area_light_id(scene.shapes[hit.shape_id]);
                    Real pdf_nee = light_pmf(scene, id) * pdf_point_on_light(scene.lights[id],
                                                                             PointAndNormal{hit.position, hit.geometric_normal},
                                                                             pos_cache,
                                                                             scene);
                    Vector3 dir_out = normalize(hit.position - pos_cache);
                    Real G = abs(dot(dir_out, hit.geometric_normal)) / distance_squared(pos_cache, hit.position);
                    Real pdf_dir = pdf_sampling_cache * pdf_multi_trans_cache * G;
                    Real w = (pdf_dir * pdf_dir) / (pdf_dir * pdf_dir + pdf_nee * pdf_nee);
                    radiance += current_path_throughput * emission(hit, -ray.dir, scene) * w;
                }
            }
        }

        if (bounces == scene.options.max_depth - 1 && scene.options.max_depth != -1) {
            break;
        }

        if (!scatter && isect) {
            if (hit.material_id == -1) {
                // Hit index-matching surface
                update_medium(hit, ray.dir, current_medium);
                Vector3 N = dot(ray.dir, hit.geometric_normal) > 0 ? hit.geometric_normal : -hit.geometric_normal;  // step into correct medium
                ray.org = hit.position + N * get_intersection_epsilon(scene);
                bounces++;
                continue;
            } else {
                // Hit surface case
                // NEE
                Vector3 p_org = hit.position;
                auto [light, light_id] = sample_light(scene, rng);
                PointAndNormal p_light = sample_point_on_light(scene, light, p_org, rng);

                Vector3 p = p_org;
                Vector3 dir_in = -ray.dir;
                Vector3 dir_out = normalize(p_light.position - p_org);
                Real T_light = 1;
                Real p_trans_dir = 1;
                int shadow_medium = current_medium;
                int shadow_bounces = 0;
                while (true) {
                    Ray shadow_ray = Ray{p, dir_out, get_shadow_epsilon(scene), (1 - get_shadow_epsilon(scene)) * distance(p_light.position, p)};
                    std::optional<PathVertex> intersection_ = intersect(scene, shadow_ray);
                    Real t = distance(p, p_light.position);
                    if (intersection_) {
                        t = distance(p, intersection_->position);
                    }
                    if (shadow_medium >= 0) {
                        Real sigma_t = get_sigma_a(scene.media[shadow_medium], p).x + get_sigma_s(scene.media[shadow_medium], p).x;
                        T_light *= exp(-sigma_t * t);
                        p_trans_dir *= exp(-sigma_t * t);
                    }
                    if (!intersection_) {
                        break;
                } else {
                    PathVertex intersection = *intersection_;
                    if (intersection.material_id >= 0) {
                            // opaque blocks
                            T_light = 0;
                            break;
                        }
                        shadow_bounces++;
                        if (scene.options.max_depth != -1 && bounces + shadow_bounces + 1 >= scene.options.max_depth) {
                            T_light = 0;
                            break;
                        }
                        if (intersection.material_id == -1) {
                            // hit index-matching surface
                            update_medium(intersection, shadow_ray.dir, shadow_medium);
                        }
                        p = p + t * shadow_ray.dir;
                    }
                }

                const Material &mat = scene.materials[hit.material_id];

                if (T_light > 0) {
                    Real pdf_nee = light_pmf(scene, light_id) * pdf_point_on_light(light, p_light, p_org, scene);
                    if (pdf_nee <= 0) {
                        break;
                    }
                    Vector3 dir_out = normalize(p_light.position - p_org);
                    Real G = abs(dot(dir_out, p_light.normal)) / distance_squared(p_org, p_light.position);
                    Spectrum Le_light = emission(light, -dir_out, Real(0), p_light, scene);
                    Spectrum f = eval(mat, dir_in, dir_out, hit, scene.texture_pool);
                    Real pdf_bsdf = G * pdf_sample_bsdf(mat, dir_in, dir_out, hit, scene.texture_pool);
                    Spectrum contribution = T_light * G * f * Le_light / pdf_nee;
                    Real w = (pdf_nee * pdf_nee) / (pdf_nee * pdf_nee + pdf_bsdf * pdf_bsdf);
                    radiance += current_path_throughput * contribution * w;
                }

                // BSDF sampling
                Vector2 bsdf_rnd_param_uv{next_pcg32_real<Real>(rng), next_pcg32_real<Real>(rng)};
                Real bsdf_rnd_param_w = next_pcg32_real<Real>(rng);
                std::optional<BSDFSampleRecord> bsdf_sample_ = sample_bsdf(mat, dir_in, hit, scene.texture_pool, bsdf_rnd_param_uv, bsdf_rnd_param_w);
                if (!bsdf_sample_) {
                    break;
                }
                const BSDFSampleRecord &bsdf_sample = *bsdf_sample_;
                Vector3 next_dir = bsdf_sample.dir_out;
                Spectrum bsdf = eval(mat, dir_in, next_dir, hit, scene.texture_pool);
                Real pdf_bsdf = pdf_sample_bsdf(mat, dir_in, next_dir, hit, scene.texture_pool);
                if (pdf_bsdf <= 0) {
                    break;
                }
                current_path_throughput *= bsdf / pdf_bsdf;
                pdf_sampling_cache = pdf_bsdf;

                pdf_multi_trans_cache = 1;
                Vector3 N = dot(next_dir, hit.geometric_normal) > 0 ? hit.geometric_normal : -hit.geometric_normal;
                ray.org = hit.position + N * get_intersection_epsilon(scene);
                ray.dir = next_dir;
                update_medium(hit, ray.dir, current_medium);
                pos_cache = ray.org;
                never_scatter_or_bsdf = false;
            }
        }

        if (scatter) {
            // Volume scatter case

            // NEE + phase sampling (same as v4)
            auto [light, light_id] = sample_light(scene, rng);
            PointAndNormal p_light = sample_point_on_light(scene, light, ray.org, rng);

            Vector3 p = ray.org;
            Real T_light = 1;
            int shadow_medium = current_medium;
            int shadow_bounces = 0;
            Real p_trans_dir = 1;
            while (true) {
                Ray shadow_ray = Ray{p, normalize(p_light.position - p), get_shadow_epsilon(scene), (1 - get_shadow_epsilon(scene)) * distance(p_light.position, p)};
                std::optional<PathVertex> intersection_ = intersect(scene, shadow_ray);
                Real t = distance(p, p_light.position);
                if (intersection_) {
                    t = distance(p, intersection_->position);
                }
                if (shadow_medium >= 0) {
                    Real sigma_t = get_sigma_a(scene.media[shadow_medium], p).x + get_sigma_s(scene.media[shadow_medium], p).x;
                    T_light *= exp(-sigma_t * t);
                    p_trans_dir *= exp(-sigma_t * t);
                }
                if (!intersection_) {
                    break;
                } else {
                    PathVertex intersection = *intersection_;
                    if (intersection.material_id >= 0) {
                        T_light = 0;
                        break;
                    }
                    shadow_bounces++;
                    if (scene.options.max_depth != -1 && bounces + shadow_bounces + 1 >= scene.options.max_depth) {
                        T_light = 0;
                        break;
                    }
                    if (intersection.material_id == -1) {
                        update_medium(intersection, shadow_ray.dir, shadow_medium);
                    }
                    p = p + t * shadow_ray.dir;
                }
            }

            Spectrum sigma_s = get_sigma_s(scene.media[current_medium], ray.org);
            PhaseFunction phase_f = get_phase_function(scene.media[current_medium]);

            if (T_light > 0) {
                Real pdf_nee = light_pmf(scene, light_id) * pdf_point_on_light(light, p_light, ray.org, scene);
                if (pdf_nee <= 0) {
                    break;
                }
                Vector3 dir_out = normalize(p_light.position - ray.org);
                Real G = abs(dot(dir_out, p_light.normal)) / distance_squared(ray.org, p_light.position);
                Spectrum Le_light = emission(light, -dir_out, Real(0), p_light, scene);
                Spectrum phase = eval(phase_f, -ray.dir, dir_out);
                Spectrum contribution = T_light * G * phase * Le_light / pdf_nee;
                Real pdf_phase = pdf_sample_phase(phase_f, -ray.dir, dir_out) * G * p_trans_dir;
                Real w = (pdf_nee * pdf_nee) / (pdf_nee * pdf_nee + pdf_phase * pdf_phase);
                radiance += current_path_throughput * sigma_s * contribution * w;
            }

            // Phase sampling
            Vector2 phase_uv = Vector2{next_pcg32_real<Real>(rng), next_pcg32_real<Real>(rng)};
            auto next_dir_ = sample_phase_function(phase_f, -ray.dir, phase_uv);
            if (!next_dir_) {
                break;
            }
            Vector3 next_dir = *next_dir_;
            Spectrum phase = eval(phase_f, -ray.dir, next_dir);
            Real pdf_phase = pdf_sample_phase(phase_f, -ray.dir, next_dir);

            current_path_throughput *= (phase / pdf_phase) * sigma_s;
            pos_cache = ray.org;
            pdf_sampling_cache = pdf_phase;
            pdf_multi_trans_cache = 1;
            ray.dir = next_dir;
            never_scatter_or_bsdf = false;
        }

        Real rr_prob = 1;
        if (bounces >= scene.options.rr_depth) {
            rr_prob = min(length(current_path_throughput), 0.95);
            if (next_pcg32_real<Real>(rng) > rr_prob) {
                break;
            } else {
                current_path_throughput /= rr_prob;
            }
        }
        bounces++;
    }
    return radiance;
}

// The final volumetric renderer:
// multiple chromatic heterogeneous volumes with multiple scattering
// with MIS between next event estimation and phase function sampling
// with surface lighting
Spectrum vol_path_tracing(const Scene &scene,
                          int x, int y, /* pixel coordinates */
                          pcg32_state &rng) {
    // Homework 2: implememt this!
    int h = scene.camera.height;
    int w = scene.camera.width;
    Vector2 screen_pos((x + next_pcg32_real<Real>(rng)) / w,
                       (y + next_pcg32_real<Real>(rng)) / h);
    Ray ray = sample_primary(scene.camera, screen_pos);
    int current_medium = scene.camera.medium_id;

    Spectrum current_path_throughput = make_const_spectrum(Real(1));
    Spectrum radiance = make_zero_spectrum();
    int bounces = 0;

    // MIS caches: pos_cache (nee origin), pdf_sampling_cache, pdf_trans_dir/nee for ratio tracking
    Vector3 pos_cache = ray.org;
    Real pdf_sampling_cache = 0;
    Spectrum pdf_trans_dir_cache = make_const_spectrum(Real(1));
    Spectrum pdf_trans_nee_cache = make_const_spectrum(Real(1));
    bool never_scatter_or_bsdf = true;

    while (true) {
        bool scatter = false;
        std::optional<PathVertex> isect = intersect(scene, ray);
        Real t_hit = infinity<Real>();
        PathVertex hit;
        if (isect) {
            hit = *isect;
            t_hit = distance(ray.org, hit.position);
        }
        Spectrum transmittance = make_const_spectrum(Real(1));
        Spectrum pdf_transmittance_dir = make_const_spectrum(Real(1));
        Spectrum pdf_transmittance_nee = make_const_spectrum(Real(1));

        if (current_medium >= 0) {
            // Delta tracking: homogenize with majorant, sample channel for chromatic MIS (heterogeneous vols)
            const Medium &med = scene.media[current_medium];
            Spectrum sigma_m = get_majorant(med, ray);
            Real u = next_pcg32_real<Real>(rng);
            Real channel = std::clamp(int(u * 3), 0, 2);
            Real accum_t = 0;
            int iteration = 0;
            while (true) {
                if (sigma_m[channel] <= 0) {
                    break;
                }
                if (iteration >= scene.options.max_null_collisions) {
                    // fallback: too many nulls, just advance to surface
                    Real dt = t_hit - accum_t;
                    transmittance *= exp(-sigma_m * dt);
                    pdf_transmittance_dir *= exp(-sigma_m * dt);
                    pdf_transmittance_nee *= exp(-sigma_m * dt);
                    ray.org = ray.org + t_hit * ray.dir;
                    break;
                }
                Real t = -log(1 - next_pcg32_real<Real>(rng)) / sigma_m[channel];
                Real dt = t_hit - accum_t;
                accum_t = min(accum_t + t, t_hit);
                if (t < dt) {
                    Vector3 p = ray.org + accum_t * ray.dir;
                    Spectrum sigma_t = get_sigma_a(med, p) + get_sigma_s(med, p);
                    Spectrum real_prob = sigma_t / sigma_m;
                    if (next_pcg32_real<Real>(rng) < real_prob[channel]) {
                        // Real collision: scatter
                        scatter = true;
                        transmittance *= exp(-sigma_m * t) / max(sigma_m);  // had to use max(sigma_m) bc sigma_t can be 0
                        pdf_transmittance_dir *= exp(-sigma_m * t) * sigma_m * real_prob / max(sigma_m);
                        // don't need to account for pdf_trans_nee since we scatter
                        ray.org = ray.org + accum_t * ray.dir;
                        break;
                    } else {
                        // Null collision: sigma_n = sigma_m - sigma_t. Continue straight.
                        transmittance *= exp(-sigma_m * t) * (sigma_m - sigma_t) / max(sigma_m);
                        pdf_transmittance_dir *= exp(-sigma_m * t) * sigma_m * (1 - real_prob) / max(sigma_m);
                        pdf_transmittance_nee *= exp(-sigma_m * t) * sigma_m / max(sigma_m);
                    }
                } else {
                    transmittance *= exp(-sigma_m * dt);
                    pdf_transmittance_dir *= exp(-sigma_m * dt);
                    pdf_transmittance_nee *= exp(-sigma_m * dt);
                    ray.org = ray.org + t_hit * ray.dir;
                    break;
                }
                iteration++;
            }
            if (sigma_m[channel] <= 0) {
                // zero majorant - vacuous medium, just walk to surface
                ray.org = ray.org + t_hit * ray.dir;
            }

            pdf_trans_dir_cache *= pdf_transmittance_dir;
            pdf_trans_nee_cache *= pdf_transmittance_nee;
        }

        current_path_throughput *= transmittance / avg(pdf_transmittance_dir);  // avg over RGB for MIS (chromatic)

        // Hit surface: emission with MIS weight
        if (!scatter && isect) {
            if (is_light(scene.shapes[hit.shape_id])) {
                if (never_scatter_or_bsdf) {
                    Spectrum Le = emission(hit, -ray.dir, scene);
                    radiance += current_path_throughput * Le;  // Direct hit: no MIS
                } else {
                    // MIS: phase/BSDF + transmittance could have reached light
                    int id = get_area_light_id(scene.shapes[hit.shape_id]);
                    Real pdf_nee = light_pmf(scene, id) * pdf_point_on_light(scene.lights[id],
                                                                             PointAndNormal{hit.position, hit.geometric_normal},
                                                                             pos_cache,
                                                                             scene);
                    pdf_nee *= avg(pdf_trans_nee_cache);
                    Vector3 dir_out = normalize(hit.position - pos_cache);
                    Real G = abs(dot(dir_out, hit.geometric_normal)) / distance_squared(pos_cache, hit.position);
                    Real pdf_dir = pdf_sampling_cache * avg(pdf_trans_dir_cache) * G;
                    Real w = (pdf_dir * pdf_dir) / (pdf_dir * pdf_dir + pdf_nee * pdf_nee);
                    radiance += current_path_throughput * emission(hit, -ray.dir, scene) * w;
                }
            }
        }

        if (bounces == scene.options.max_depth - 1 && scene.options.max_depth != -1) {
            break;
        }

        if (!scatter && isect) {
            if (hit.material_id == -1) {
                // Hit index-matching surface
                update_medium(hit, ray.dir, current_medium);
                Vector3 N = dot(ray.dir, hit.geometric_normal) > 0 ? hit.geometric_normal : -hit.geometric_normal;  // step into correct medium
                ray.org = hit.position + N * get_intersection_epsilon(scene);
                bounces++;
                continue;
            } else {
                // NEE
                Vector3 p_org = hit.position;
                auto [light, light_id] = sample_light(scene, rng);
                PointAndNormal p_light = sample_point_on_light(scene, light, p_org, rng);

                Vector3 p = p_org;
                Vector3 dir_in = -ray.dir;
                Vector3 dir_out = normalize(p_light.position - p_org);
                Spectrum T_light = make_const_spectrum(1);
                Spectrum p_trans_dir = make_const_spectrum(1);
                Spectrum p_trans_nee = make_const_spectrum(1);
                int shadow_medium = current_medium;
                int shadow_bounces = 0;
                while (true) {
                    Ray shadow_ray = Ray{p, dir_out, get_shadow_epsilon(scene), (1 - get_shadow_epsilon(scene)) * distance(p_light.position, p)};
                    std::optional<PathVertex> intersection_ = intersect(scene, shadow_ray);
                    Real next_t = distance(p, p_light.position);
                    if (intersection_) {
                        next_t = distance(p, intersection_->position);
                    }
                    if (shadow_medium >= 0) {
                        const Medium &med = scene.media[shadow_medium];
                        Spectrum sigma_m = get_majorant(med, shadow_ray);
                        Real u = next_pcg32_real<Real>(rng);
                        Real channel = std::clamp(int(u * 3), 0, 2);
                        Real accum_t = 0;
                        int iteration = 0;
                        while (true) {
                            if (sigma_m[channel] <= 0) {
                                break;
                            }
                            if (iteration >= scene.options.max_null_collisions) {
                                Real dt = next_t - accum_t;
                                p = p + dt * dir_out;
                                T_light *= exp(-sigma_m * dt);
                                p_trans_dir *= exp(-sigma_m * dt);
                                p_trans_nee *= exp(-sigma_m * dt);
                                break;
                            }
                            Real t = -log(1 - next_pcg32_real<Real>(rng)) / sigma_m[channel];
                            Real dt = next_t - accum_t;
                            accum_t = min(accum_t + t, next_t);
                            if (t < dt) {
                                // didn't hit surface, null-scattering
                                p = p + t * dir_out;
                                Spectrum sigma_t = get_sigma_a(med, p) + get_sigma_s(med, p);
                                T_light *= exp(-sigma_m * t) * (sigma_m - sigma_t) / max(sigma_m);
                                p_trans_nee *= exp(-sigma_m * t) * sigma_m / max(sigma_m);
                                Spectrum real_prob = sigma_t / sigma_m;
                                p_trans_dir *= exp(-sigma_m * t) * sigma_m * (1 - real_prob) / max(sigma_m);
                                if (max(T_light) <= 0) {
                                    break;
                                }
                            } else {
                                // reach next_t
                                p = p + dt * dir_out;
                                T_light *= exp(-sigma_m * dt);
                                p_trans_dir *= exp(-sigma_m * dt);
                                p_trans_nee *= exp(-sigma_m * dt);
                                break;
                            }
                            iteration++;
                        }
                    }
                    if (!intersection_) {
                        break;
                    } else {
                        PathVertex intersection = *intersection_;
                        if (intersection.material_id >= 0) {
                            T_light = make_zero_spectrum();
                            break;
                        }
                        shadow_bounces++;
                        if (scene.options.max_depth != -1 && bounces + shadow_bounces + 1 >= scene.options.max_depth) {
                            T_light = make_zero_spectrum();
                            break;
                        }
                        if (intersection.material_id == -1) {
                            update_medium(intersection, shadow_ray.dir, shadow_medium);
                        }
                        p = intersection.position;
                    }
                }

                const Material &mat = scene.materials[hit.material_id];

                if (max(T_light) > 0) {
                    T_light.x = T_light.x > 0 ? T_light.x : 0;  // clamp to avoid fp weirdness
                    T_light.y = T_light.y > 0 ? T_light.y : 0;
                    T_light.z = T_light.z > 0 ? T_light.z : 0;
                    Real pdf_nee = light_pmf(scene, light_id) * pdf_point_on_light(light, p_light, p_org, scene);
                    if (pdf_nee <= 0) {
                        break;
                    }
                    pdf_nee *= avg(p_trans_nee);
                    Real G = abs(dot(dir_out, p_light.normal)) / distance_squared(p_org, p_light.position);
                    Spectrum Le_light = emission(light, -dir_out, Real(0), p_light, scene);
                    Spectrum f = eval(mat, dir_in, dir_out, hit, scene.texture_pool);
                    Real pdf_bsdf = G * pdf_sample_bsdf(mat, dir_in, dir_out, hit, scene.texture_pool) * avg(p_trans_dir);
                    Real w = (pdf_nee * pdf_nee) / (pdf_nee * pdf_nee + pdf_bsdf * pdf_bsdf);
                    Spectrum contribution = T_light * G * f * Le_light / pdf_nee;
                    radiance += current_path_throughput * contribution * w;
                }

                // BSDF sampling
                Vector2 bsdf_rnd_param_uv{next_pcg32_real<Real>(rng), next_pcg32_real<Real>(rng)};
                Real bsdf_rnd_param_w = next_pcg32_real<Real>(rng);
                std::optional<BSDFSampleRecord> bsdf_sample_ = sample_bsdf(mat, dir_in, hit, scene.texture_pool, bsdf_rnd_param_uv, bsdf_rnd_param_w);
                if (!bsdf_sample_) {
                    break;
                }
                const BSDFSampleRecord &bsdf_sample = *bsdf_sample_;
                Vector3 next_dir = bsdf_sample.dir_out;
                Spectrum bsdf = eval(mat, dir_in, next_dir, hit, scene.texture_pool);
                Real pdf_bsdf = pdf_sample_bsdf(mat, dir_in, next_dir, hit, scene.texture_pool);
                if (pdf_bsdf <= 0) {
                    break;
                }
                current_path_throughput *= bsdf / pdf_bsdf;

                Vector3 N = dot(next_dir, hit.geometric_normal) > 0 ? hit.geometric_normal : -hit.geometric_normal;
                ray.org = hit.position + N * get_intersection_epsilon(scene);
                ray.dir = next_dir;
                update_medium(hit, ray.dir, current_medium);

                pos_cache = ray.org;
                pdf_sampling_cache = pdf_bsdf;
                pdf_trans_dir_cache = make_const_spectrum(1);
                pdf_trans_nee_cache = make_const_spectrum(1);
                never_scatter_or_bsdf = false;
            }
        }

        if (scatter) {
            // Volume scatter

            // NEE
            Vector3 p_org = ray.org;
            auto [light, light_id] = sample_light(scene, rng);
            PointAndNormal p_light = sample_point_on_light(scene, light, p_org, rng);

            Vector3 p = p_org;
            Vector3 dir_in = -ray.dir;
            Vector3 dir_out = normalize(p_light.position - p_org);
            Spectrum T_light = make_const_spectrum(1);
            Spectrum p_trans_dir = make_const_spectrum(1);
            Spectrum p_trans_nee = make_const_spectrum(1);
            int shadow_medium = current_medium;
            int shadow_bounces = 0;
            while (true) {
                Ray shadow_ray = Ray{p, dir_out, get_shadow_epsilon(scene), (1 - get_shadow_epsilon(scene)) * distance(p_light.position, p)};
                std::optional<PathVertex> intersection_ = intersect(scene, shadow_ray);
                Real next_t = distance(p, p_light.position);
                if (intersection_) {
                    next_t = distance(p, intersection_->position);
                }
                if (shadow_medium >= 0) {
                    const Medium &med = scene.media[shadow_medium];
                    Spectrum sigma_m = get_majorant(med, shadow_ray);
                    Real u = next_pcg32_real<Real>(rng);
                    Real channel = std::clamp(int(u * 3), 0, 2);
                    Real accum_t = 0;
                    int iteration = 0;
                    while (true) {
                        if (sigma_m[channel] <= 0) {
                            break;
                        }
                        if (iteration >= scene.options.max_null_collisions) {
                            Real dt = next_t - accum_t;
                            p = p + dt * dir_out;
                            T_light *= exp(-sigma_m * dt);
                            p_trans_dir *= exp(-sigma_m * dt);
                            p_trans_nee *= exp(-sigma_m * dt);
                            break;
                        }
                        Real t = -log(1 - next_pcg32_real<Real>(rng)) / sigma_m[channel];
                        Real dt = next_t - accum_t;
                        accum_t = min(accum_t + t, next_t);
                        if (t < dt) {
                            // didn't hit surface, null-scattering
                            p = p + t * dir_out;
                            Spectrum sigma_t = get_sigma_a(med, p) + get_sigma_s(med, p);
                            T_light *= exp(-sigma_m * t) * (sigma_m - sigma_t) / max(sigma_m);
                            p_trans_nee *= exp(-sigma_m * t) * sigma_m / max(sigma_m);
                            Spectrum real_prob = sigma_t / sigma_m;
                            p_trans_dir *= exp(-sigma_m * t) * sigma_m * (1 - real_prob) / max(sigma_m);
                            if (max(T_light) <= 0) {
                                break;
                            }
                        } else {
                            // reach next_t
                            p = p + dt * dir_out;
                            T_light *= exp(-sigma_m * dt);
                            p_trans_dir *= exp(-sigma_m * dt);
                            p_trans_nee *= exp(-sigma_m * dt);
                            break;
                        }
                        iteration++;
                    }
                }
                if (!intersection_) {
                    break;
                } else {
                    PathVertex intersection = *intersection_;
                    if (intersection.material_id >= 0) {
                        T_light = make_zero_spectrum();
                        break;
                    }
                    shadow_bounces++;
                    if (scene.options.max_depth != -1 && bounces + shadow_bounces + 1 >= scene.options.max_depth) {
                        T_light = make_zero_spectrum();
                        break;
                    }
                    if (intersection.material_id == -1) {
                        update_medium(intersection, shadow_ray.dir, shadow_medium);
                    }
                    p = intersection.position;
                }
            }

            Spectrum sigma_s = get_sigma_s(scene.media[current_medium], ray.org);
            PhaseFunction phase_f = get_phase_function(scene.media[current_medium]);

            if (max(T_light) > 0) {
                T_light.x = T_light.x > 0 ? T_light.x : 0;
                T_light.y = T_light.y > 0 ? T_light.y : 0;
                T_light.z = T_light.z > 0 ? T_light.z : 0;
                Real pdf_nee = light_pmf(scene, light_id) * pdf_point_on_light(light, p_light, p_org, scene);
                if (pdf_nee <= 0) {
                    break;
                }
                pdf_nee *= avg(p_trans_nee);
                Real G = abs(dot(dir_out, p_light.normal)) / distance_squared(ray.org, p_light.position);
                Spectrum Le_light = emission(light, -dir_out, Real(0), p_light, scene);
                Spectrum phase = eval(phase_f, dir_in, dir_out);
                Real pdf_phase = pdf_sample_phase(phase_f, dir_in, dir_out) * G * avg(p_trans_dir);
                Real w = (pdf_nee * pdf_nee) / (pdf_nee * pdf_nee + pdf_phase * pdf_phase);
                Spectrum contribution = T_light * G * phase * Le_light / pdf_nee;
                radiance += current_path_throughput * sigma_s * contribution * w;
            }

            // Phase sampling
            Vector2 phase_uv = Vector2{next_pcg32_real<Real>(rng), next_pcg32_real<Real>(rng)};
            auto next_dir_ = sample_phase_function(phase_f, -ray.dir, phase_uv);
            Vector3 next_dir;
            if (next_dir_) {
                next_dir = *next_dir_;
            }
            Spectrum phase = eval(phase_f, -ray.dir, next_dir);
            Real pdf_phase = pdf_sample_phase(phase_f, -ray.dir, next_dir);

            current_path_throughput *= (phase / pdf_phase) * sigma_s;

            ray.dir = next_dir;

            pos_cache = ray.org;
            pdf_sampling_cache = pdf_phase;
            pdf_trans_dir_cache = make_const_spectrum(1);
            pdf_trans_nee_cache = make_const_spectrum(1);
            never_scatter_or_bsdf = false;
        }

        Real rr_prob = 1;
        if (bounces >= scene.options.rr_depth) {
            rr_prob = min(length(current_path_throughput), 0.95);
            if (next_pcg32_real<Real>(rng) > rr_prob) {
                break;
            } else {
                current_path_throughput /= rr_prob;
            }
        }
        bounces++;
    }
    return radiance;
}
## Homework 2 Submission

### By - Bhavik Chandna, A69033934

All images are at images/HW2_* folders according to volpath1, ...., volpath5.

### Single monochromatic absorption-only homogeneous volume

#### Q2.1
I see the sphere looking fully bright filled with uniform light blue color. The scene does not have any attenuation. It seems that there is nothing even between. The reason is with the sigma_a = 0, there is no absorption and transmittance term turns 1 (no light energy lost through medium). The radiance at the camera is L = 1*Le = Le, which means the emissive surface is seen with no attenuation.

#### Q2.2
To add volume emission, I importance sample a distance t along the camera ray according to the transmittance distribution p(t) = sigma_a * exp(-sigma_a * t) using inverse transform sampling with t = -log(1 - u) / sigma_a where u is a uniform random number. If t is less than the surface hit distance, I evaluate the volume emission at the sampled point weighted by transmittance divided by PDF. Otherwise, the ray reaches the surface and I evaluate the surface emission weighted by the transmittance to that surface. This Monte Carlo approach samples either volume or surface emission per ray, maintaining an unbiased estimate of the volumetric rendering integral by properly accounting for the sampling probabilities.

```
def L(screen_pos, rng):
    ...
    isect = intersect(scene, camera_ray)
    u = next(rng)
    t = -log(1 - u) / sigma_a
    if t < isect.t_hit:
        trans_pdf = exp(-sigma_a * t) * sigma_a
        trans = exp(-sigma_a * t)
    else:
        trans_pdf = exp(-sigma_a * t)
        trans = exp(-sigma_a * t)
    return trans * Le(t) / trans_pdf
    ...
```

### Single monochromatic homogeneous volume with absorption and single-scattering, no surface lighting

#### Q3.1
If you see interaction of light with smoke or fog, the exponential shape captures the behavior of the rays of light scatter very close to where they start, and fewer travel far without interaction. We add the extra sigma_t term makes sure the total probability adds up to 1, so it becomes a valid pdf. The normalization constant is found by integrating:

integral from 0 to infinity of exp(-sigma_t * s) ds = 1/sigma_t

Therefore, the normalized PDF is p(t) = sigma_t * exp(-sigma_t * t), which integrates to 1 over [0, infinity).

#### Q3.2
Equation 13 gives P(t >= t_hit) = exp(-sigma_t * t_hit), which is the probability of reaching the surface without scattering. In the code, when the sampled distance t >= t_hit, we reach the surface and the PDF for this event is trans_pdf = exp(-sigma_t * t_hit). We use this PDF to correctly weight the surface emission contribution (transmittance / trans_pdf) * L_e. This approach maintains an unbiased Monte Carlo estimator. By doing this weighting, we correctly compensate for how often we sample this particular outcome, ensuring the expected value of our estimator equals the true integral. This is importance sampling - the PDF accounts for the probability of this particular path (reaching the surface directly).

#### Q3.3
When I am increasing sigma_a from 0.1 to 0.5 to 0.7 to 1, i can see the rendered images becomes more darker, the light brightening at the right side fades away which means shorter visible light parts and less light reaches due to medium absorbing more radiance.. If I vary sigma_s from 0.1 to 0.5 to 0.7 to 1, I see it the sphere becoming brighter and foggier and more the lighting would spread out. More scattering means more light bounces around inside the volume, creating a glowing/participating media effect.  Absorption controls how much light disappears, while scattering controls how much light spreads around.

#### Q3.4
In the slides it was taught the HG phase function controls directional bias of scattering. The g parameter controls the anisotropy (directionality) of scattering. For g=0, the light scatters equally in all directions (isotropic scattering) and the rendered image is uniformly bright. For g>0, forward scattering happens and light prefers to continue in the same direction. For g<0, backward scattering happens and light prefers to scatter back toward the source. For positive g (0.5 and 0.9), I can see the sphere has strong light area having a glow effect. For g=0, the fog is uniform. For negative g (-0.5 and -0.9), the volume appears brighter when viewed from the light source direction and more reflective. Higher |g| values make the scattering more directional, creating stronger anisotropic effects.

#### Q3.5
I have done the bonus question. The equiangular+MIS code is currently **commented out** in `vol_path_tracing.h`. To enable it: (1) comment out the `return sigma_s * L_trans / pdf_trans;` line and the `pdf_trans <= 0` check, (2) uncomment the equiangular block below it. Rendering comparisons: transmittance-only sampling case is a bit noisier; the second case gives a clean image with noticeably smoother illumination gradients in the scattering medium. Output with MIS: `images/volpath_test2_eq.exr`. 

### Multiple monochromatic homogeneous volumes with absorption and multiple-scattering using only phase function sampling, no surface lighting

#### Q4.1
The scattering coefficient sigma_s controls how often light scatter. When sigma_s is low, light mostly travels straight, producing sharp edges and a thin, transparent appearance dominated by single scattering. When sigma_s is high, light scatters frequently, making the volume appear brighter giving it a glow effect, with multiple scattering becoming important. 

The absorption coefficient simga_a controls how quickly light energy is lost in medium. Low sigma_a allows light to survive longer, making the volume brighter and allowing multiple scattering to contribute. High sigma_a absorbs light quickly, resulting in darker, denser images where long paths contribute little.

The ratio sigma_s / sigma_t defines the medium's albedo, which determines whether light is scattered or absorbed at each interaction. High albedo (sigma_s dominant) creates bright, fog-like volumes where light bounces many times before being absorbed, requiring higher max_depth to capture all the indirect illumination. Low albedo (sigma_a dominant) creates dark volumes where light is quickly absorbed after few bounces, so lower max_depth suffices since higher-order scattering contributes negligibly to the final image.

#### Q4.2
If I change the g parameter similar as 3.4, the radiance will concentrate more near the region of the light source, out of the same reason with the last section. Additionally, the contrast of the sphere volume and the background volume becomes smaller.

#### Q4.3
I believe gaussian shape is a reasonable choice as we want a phase function which should be symettric as we want it to produce same value when the angle between the incoming and outgoing directions is the same and integral over sphere should be 1. Two parameters are mean and variance to control the direction of scattering and the spread out of scattering. By adjusting these parameters, the phase function can smoothly transition from isotropic scattering to strongly directional scattering while remaining physically valid.

### Multiple monochromatic homogeneous volumes with absorption and multiple-scattering with both phase function sampling and next event estimation, no surface lighting

#### Q5.1
NEE will be more efficient for the case when light source is small and hard to hit. Phase function sampling chooses random directions. Small light will have a low angle, so most phase-sampled directions get missed. NEE explicitly connects scattering points to the light. In the test scenes, the first scene will be more efficient using NEE, since it has a much smaller light source.

#### Q5.2
Both can appear visually similar as they scatter light diffusely in all directions. Although The radiance on the surface of an object composed of dense volume appears more evenly distributed compared to the lambertian surface. This is because the first case will have a lot of light scattering events inside the volume before exiting. The isotropic phase function then makes the light redistributed in many direction. But for the second case, the lambertian surface only reflect the light to a specific direction.

#### Q5.3
I believe volume representation of scenes is a more general and physically accurate case compared to mesh and other representations, everything in the real world is volumetric and this is why Jim Kajiya stated like that in 1991. The reason why it has not happened yet is that volume rendering is too computationally expensive. Games and films still need real-time fast iterations.

### Multiple monochromatic homogeneous volumes with absorption and multiple-scattering with both phase function sampling and next event estimation, with surface lighting

#### Q6.1
When varying the index of refraction of the dielectric interface from 1.0 to 1.33 to 1.5 to 1.9, the radiance from the light source passing through the dielectric sphere becomes increasingly concentrated and focused. This occurs because higher IOR values bend light more strongly according to Snell's law (n1 * sin(theta1) = n2 * sin(theta2)), amplifying the convex lens effect where rays converge more tightly after refraction. Additionally, higher IOR increases Fresnel reflection at the surface, causing more light to reflect rather than transmit at grazing angles, which affects the overall brightness distribution.

#### Q6.2
For the first case of a "transparent glass with blue homogeneous medium inside", the color intensity is different at different parts, I can see the lid being darker and more saturated blue and the body being lighter and more transparent. You can see subsurface scattering too. For blue tinted glass case, there is uniform color irrespective of distance from light source. There is no subsurface/volumetric effect.

### Multiple chromatic heterogeneous volumes with absorption and multiple-scattering with both phase function sampling and next event estimation, with surface lighting

#### Q7.1
null scattering works best when the volume density is smooth. For these cases, most collision samples are real scattering events and few null collisions. The null scattering is inefficient if the only a few places having large density because there will be many fake null collisions and many rejections, resulting in expensive construction of free-path samples. If you want to improve the current sampling scheme for inefficient case, use a non-tight majorant sigma_m that can bound the medium approx. Rather than defining the sampling PDF directly from sigma_m, reformulate probabilities in terms of sigma_t and the difference simga_n = simga_m - sigma_t. Real collision have probability sigma_t/(sigma_t + sigma_n) and fake will have 1- . This normalization will help to spatially varying majority.

#### Q7.2
The core challenge with above case is that the null scattering events sample the medium at discrete points, but emission occurs continuously along the ray. If you only account for emission at real scattering events, you'll miss the radiance emitted between samples, creating bias. So a practical solution will be to treat volumetric emission like light sources. At each null or real scattering event, explicitly sample the emissive volume and compute direct lighting. This ensures null events do not miss emission. Mathematically, 

At each sampled point x_i : 

i) Sample a point on the emissive volume x_light with PDF p(x_light)
ii) Evaluate direct emission: L_direct = (sigma_a(x_light) * L_e(x_light, omega)) / p(x_light) * T(x_i, x_light) where T term is the transmittance between current point and emission point which can estimated.
iii) Update throughput based on the event type : if real, then throughput *= sigma_s(x_i) / sigma_bar * phase_function but if null event, then throughput *= sigma_n(x_i) / sigma_bar. 

This above approach works cause you are explicity doing improtance sampling the emission distribution.


#### Q7.3
An unbiased solution is important because it guarantees convergence to the physically correct result, which is especially important in volume rendering where errors can accumulate over many scattering events. However, in real-time or interactive applications, biased but faster methods are acceptable to achieve visually plausible results. Bias can be introduced by assuming uniform volumes, using lower resolution densities, limiting scattering depth, or reducing the sampling rate to lower computational cost.

#### Q7.4
I have done bonus question! I did not got a lot of time time for the full complex scene (heterogeneous volumes with the VDB converter, etc.). I saw some examples of which good scenes i can build fast so i put together a simple **sunset ocean with atmosphere** scene using built-in shapes and rendered it with the volume renderer. (Not the most realistic thing but I tried). The scene features:

- **Participating media**: Homogeneous atmosphere with blue-biased sigma_a/sigma_s and Henyey–Greenstein phase function (g = 0.2).
- **Sphere**: Orange emissive sphere (PLY) as the sun at the horizon.
- **Ocean**: PLY mesh with roughplastic (dark blue diffuse, white specular for sun reflection, low roughness).
- **Camera**: lookAt from (-6, 0.7, 0) toward horizon, Z-up (Blender convention).

The scene demonstrates volumetric path tracing with light scattering through the atmosphere. The xml file is defined in `scenes/hw2.xml`. Rendered output: `images/hw2.exr`. It is not that good, so I removed the atmosphere as the participating media and it improved you can see `images/hw2_without_air.exr` for that result too.
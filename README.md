# lajolla

UCSD CSE 272 renderer

## Updated Code by Bhavik Chandna, A69033934

- [x] HW0 DONE
- [x] HW1 DONE
- [x] HW2 DONE
- [x] Final Project DONE

---

## Final Project: Gaussian Integral Linear Operators (GILO)

Implementation of **"Gaussian Integral Linear Operators for Precomputed Graphics"** by Lu et al. (SIGGRAPH Asia 2025) in the lajolla renderer, focusing on **spectral rendering with fluorescence** (Section 6.1 of the paper).

### What is GILO?

GILO represents spectral quantities (light emission, surface reflectance, fluorescent re-radiation kernels) as **Gaussian mixtures** over wavelength. This allows spectral rendering integrals to be evaluated **analytically in closed form** rather than via Monte Carlo sampling. For fluorescent materials — which absorb light at one wavelength and re-emit at another — GILO eliminates colour noise entirely by computing the wavelength integral exactly using the **Schur complement** of 2D Gaussian kernels.

### Implementation Overview

| File | Purpose |
|------|---------|
| `src/gilo_gaussian.h` | Core Gaussian algebra: 1D/2D Gaussians, Hadamard product, analytical matvec (Schur complement), stochastic summation via Weighted Reservoir Sampling |
| `src/gilo_path_tracing.h` | Spectral path tracer with backward operator composition, NEE with MIS, spectral Russian roulette |
| `src/material.h` | Extended `Lambertian` with `diag_gspec`, new `FluorescentDiffuse` material |
| `src/light.h` | Extended `DiffuseAreaLight` with `emission_gspec` |
| `src/materials/fluorescent_diffuse.inl` | BSDF eval/sample/pdf for fluorescent material |
| `src/parsers/parse_scene.cpp` | XML parsing for all GILO extensions |
| `scenes/gilo/` | Test scenes (GI + fluorescence, direct illumination, white light) |
| `scripts/run_gilo_experiments.sh` | Automated experiment suite |
| `scripts/gilo_compare.py` | MSE computation and plot generation |
| `handouts/gilo_progress_report.tex` | Full LaTeX report |

### Key Results

GILO achieves **3--6x lower MSE** than the standard RGB path tracer at equal sample counts in scenes with fluorescent materials and narrowband illumination. The convergence plots and comparison images are in `images/gilo_results/plots/`.

### Running GILO

```bash
# Build
mkdir build && cd build && cmake .. && cmake --build . && cd ..

# Render a fluorescent Cornell box with GILO
./build/lajolla scenes/gilo/scene_A_gi.xml -o gilo_render.exr

# Run the full experiment suite
bash scripts/run_gilo_experiments.sh

# Generate comparison plots
python3 scripts/gilo_compare.py
```

### Reference

> Haolin Lu, Yash Belhe, Gurprit Singh, Tzu-Mao Li, Toshiya Hachisuka. "Gaussian Integral Linear Operators for Precomputed Graphics." ACM Trans. Graph. (Proc. SIGGRAPH Asia), 2025.

---

## HW1 Images

The `images/HW1` folder contains all rendered images requested for testing and the final rendered image.

- `disney_bsdf.exr` - Test render of the complete Disney BSDF material
- `disney_bsdf_array.exr` - Test render showing an array of Disney BSDF materials
- `disney_clearcoat.exr` - Test render of the Disney clearcoat material component
- `disney_diffuse.exr` - Test render of the Disney diffuse material component
- `disney_glass.exr` - Test render of the Disney glass material component
- `disney_metal.exr` - Test render of the Disney metal material component
- `disney_sheen.exr` - Test render of the Disney sheen material component
- `hw1.exr` - Final rendered image for Homework 1 (A TV I Created in blender.)

# Build
All the dependencies are included. Use CMake to build.
If you are on Unix systems, try
```
mkdir build
cd build
cmake ..
cmake --build .
```
It requires compilers that support C++17 (gcc version >= 8, clang version >= 7, Apple Clang version >= 11.0, MSVC version >= 19.14).

Apple M1 users: you might need to build Embree from scratch since the prebuilt MacOS binary provided is built for x86 machines. (But try build command above first.)

# Run
Try 
```
cd build
./lajolla ../scenes/cbox/cbox.xml
```
This will generate an image "image.exr".

To view the image, use [hdrview](https://github.com/wkjarosz/hdrview), or [tev](https://github.com/Tom94/tev).


# Acknowledgement
The renderer is heavily inspired by [pbrt](https://pbr-book.org/), [mitsuba](http://www.mitsuba-renderer.org/index_old.html), and [SmallVCM](http://www.smallvcm.com/).

We use [Embree](https://www.embree.org/) for ray casting.

We use [pugixml](https://pugixml.org/) to parse XML files.

We use [pcg](https://www.pcg-random.org/) for random number generation.

We use [stb_image](https://github.com/nothings/stb) and [tinyexr](https://github.com/syoyo/tinyexr) for reading & writing images.

We use [miniz](https://github.com/richgel999/miniz) for compression & decompression.

We use [tinyply](https://github.com/ddiakopoulos/tinyply) for parsing PLY files.

Many scenes in the scenes folder are directly downloaded from [http://www.mitsuba-renderer.org/download.html](http://www.mitsuba-renderer.org/download.html). Scenes courtesy of Wenzel Jakob, Cornell Program of Computer Graphics, Marko Dabrovic, Eric Veach, Jonas Pilo, and Bernhard Vogl.

# lajolla

UCSD CSE 272 renderer

## Updated Code by Bhavik Chandna, A69033934

- [x] HW0 DONE
- [x] HW1 DONE

# Images
The `images` folder contains all rendered images requested for testing and the final rendered image.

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

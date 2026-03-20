#!/bin/bash
# ============================================================================
# GILO Experiment Suite — Render all experiments for progress report
#
# Usage:  cd lajolla_public && bash scripts/run_gilo_experiments.sh
#
# Experiments:
#   A) GI + Fluorescence (paper Fig.27): GILO vs Standard, depth=4, 64 SPP
#   B) Direct Illumination (paper Fig.25): GILO vs Standard, depth=2, 32 SPP
#   C) White Light + Fluorescence: GILO vs Standard, depth=4, 64 SPP
#   D) Convergence: GILO at 16/32/64/256 SPP, depth=4
#   E) Reference: GILO + Standard at 512 SPP (moderate quality, not too slow)
# ============================================================================

set -e
LAJOLLA="./build/lajolla"
SCENE_DIR="scenes/gilo"
OUT="images/gilo_results"
mkdir -p "$OUT"

# Helper: patch spp and depth in-place in a temp file next to the scene
render() {
    local scene="$1" spp="$2" depth="$3" outfile="$4"
    local sdir; sdir="$(dirname "$scene")"
    local tmp="${sdir}/_tmp_$$.xml"

    sed -e "s|sampleCount\" value=\"[0-9 ]*\"|sampleCount\" value=\"${spp}\"|" \
        -e "s|maxDepth\" value=\"[0-9]*\"|maxDepth\" value=\"${depth}\"|" \
        "$scene" > "$tmp"

    echo "────────────────────────────────────────────────────────"
    echo "  Rendering: $outfile"
    echo "  Scene:     $scene"
    echo "  SPP=$spp   Depth=$depth"
    echo "────────────────────────────────────────────────────────"
    /usr/bin/time -p "$LAJOLLA" "$tmp" -o "$outfile" 2>&1
    rm -f "$tmp"
    echo ""
}

echo "╔══════════════════════════════════════════════════════════╗"
echo "║  GILO Experiment Suite — Starting renders               ║"
echo "╚══════════════════════════════════════════════════════════╝"
echo ""

# ── A) Global Illumination (Paper Fig.27) ────────────────────────
echo "▶ Experiment A: GI with two fluorescent materials (depth=4)"
render "$SCENE_DIR/scene_A_gi.xml"          64  4  "$OUT/A_gilo_64spp.exr"
render "$SCENE_DIR/scene_A_gi_standard.xml" 64  4  "$OUT/A_std_64spp.exr"

# ── B) Direct Illumination (Paper Fig.25) ────────────────────────
echo "▶ Experiment B: Direct illumination, narrowband blue light (depth=2)"
render "$SCENE_DIR/scene_B_direct.xml"          32  2  "$OUT/B_gilo_32spp.exr"
render "$SCENE_DIR/scene_B_direct_standard.xml" 32  2  "$OUT/B_std_32spp.exr"

# ── C) White Light ────────────────────────────────────────────────
echo "▶ Experiment C: White light + fluorescence (classic cbox, depth=4)"
render "$SCENE_DIR/scene_C_whitelight.xml"          64  4  "$OUT/C_gilo_64spp.exr"
render "$SCENE_DIR/scene_C_whitelight_standard.xml" 64  4  "$OUT/C_std_64spp.exr"

# ── D) Convergence Study ─────────────────────────────────────────
echo "▶ Experiment D: Convergence — GILO + Standard at varying SPP"
for spp in 16 32 64 256; do
    render "$SCENE_DIR/scene_A_gi.xml"          "$spp"  4  "$OUT/D_gilo_${spp}spp.exr"
    render "$SCENE_DIR/scene_A_gi_standard.xml" "$spp"  4  "$OUT/D_std_${spp}spp.exr"
done

# ── E) Reference renders (512 SPP — moderate time) ───────────────
echo "▶ Experiment E: Reference renders (512 SPP)"
render "$SCENE_DIR/scene_A_gi.xml"          512  4  "$OUT/E_gilo_ref_512spp.exr"
render "$SCENE_DIR/scene_A_gi_standard.xml" 512  4  "$OUT/E_std_ref_512spp.exr"

echo ""
echo "╔══════════════════════════════════════════════════════════╗"
echo "║  All renders complete!                                  ║"
echo "║  Results in: $OUT/                            ║"
echo "║  Next: python3 scripts/gilo_compare.py                  ║"
echo "╚══════════════════════════════════════════════════════════╝"

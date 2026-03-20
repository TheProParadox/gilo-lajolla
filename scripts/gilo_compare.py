#!/usr/bin/env python3
"""
GILO Experiment — Metrics & publication-quality plots.

Usage:  cd lajolla_public && python3 scripts/gilo_compare.py

References:
  GILO renders  → compared against E_gilo_ref_512spp.exr  (GILO 512 SPP)
  Standard renders → compared against E_std_ref_512spp.exr (Standard 512 SPP)

Plots saved as PDF + PNG in  images/gilo_results/plots/
"""

import os, sys
import numpy as np

try:
    import OpenEXR, Imath
except ImportError:
    print("ERROR: pip install OpenEXR"); sys.exit(1)

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
import matplotlib.ticker as ticker

BASE = "images/gilo_results"
PLOT_DIR = os.path.join(BASE, "plots")

# ── Theme ────────────────────────────────────────────────────────────────────

C = {
    'gilo': '#2563EB', 'gilo_l': '#93C5FD',
    'std':  '#DC2626', 'std_l':  '#FCA5A5',
    'acc':  '#F59E0B',
    'bg':   '#0F172A', 'card': '#1E293B',
    'txt':  '#F1F5F9', 'grid': '#334155',
}

plt.rcParams.update({
    'figure.facecolor':  C['bg'],   'axes.facecolor':  C['card'],
    'axes.edgecolor':    C['grid'], 'axes.labelcolor':  C['txt'],
    'text.color':        C['txt'],  'xtick.color':      C['txt'],
    'ytick.color':       C['txt'],  'grid.color':       C['grid'],
    'grid.alpha':        0.4,       'font.family':      'sans-serif',
    'font.size':         11,        'axes.titlesize':   14,
    'axes.titleweight':  'bold',    'axes.labelsize':   12,
    'legend.facecolor':  C['card'], 'legend.edgecolor': C['grid'],
    'legend.fontsize':   10,        'savefig.dpi':      200,
    'savefig.bbox':      'tight',   'savefig.pad_inches': 0.15,
})


# ── I/O & helpers ────────────────────────────────────────────────────────────

def read_exr(path):
    f = OpenEXR.InputFile(path)
    dw = f.header()['dataWindow']
    w, h = dw.max.x - dw.min.x + 1, dw.max.y - dw.min.y + 1
    pt = Imath.PixelType(Imath.PixelType.FLOAT)
    return np.stack([np.frombuffer(f.channel(c, pt), np.float32).reshape(h, w)
                     for c in 'RGB'], -1)


def tonemap(img, exposure=1.0):
    x = np.clip(img * exposure, 0, None)
    m = x / (1.0 + x)
    g = np.where(m <= 0.0031308, 12.92 * m,
                 1.055 * np.power(np.clip(m, 1e-7, None), 1/2.4) - 0.055)
    return np.clip(g, 0, 1)


def mse(a, b, clamp=50.0):
    return float(np.mean((np.clip(a, 0, clamp) - np.clip(b, 0, clamp))**2))


def rmse(a, b, clamp=50.0):
    return float(np.sqrt(mse(a, b, clamp)))


def ppixel_mse(a, b, clamp=50.0):
    return np.mean((np.clip(a, 0, clamp) - np.clip(b, 0, clamp))**2, axis=-1)


def save(fig, name):
    for ext in ('pdf', 'png'):
        fig.savefig(os.path.join(PLOT_DIR, f"{name}.{ext}"))
    print(f"    -> plots/{name}.pdf  plots/{name}.png")
    plt.close(fig)


def label_box(ax, txt, x=0.02, y=0.96):
    ax.text(x, y, txt, transform=ax.transAxes, fontsize=11, fontweight='bold',
            color='white', va='top',
            bbox=dict(boxstyle='round,pad=0.3', fc='black', alpha=0.65))


# ── Plot 1: Side-by-side GILO | Standard | Error map ────────────────────────

def plot_comparison(g_img, s_img, g_ref, s_ref, title, fname):
    """Compare GILO and Standard side-by-side. Each measured against its OWN reference."""
    fig = plt.figure(figsize=(16, 5.5))
    gs = GridSpec(1, 4, figure=fig, width_ratios=[1, 1, 1, 0.04], wspace=0.06)

    tm_g, tm_s = tonemap(g_img), tonemap(s_img)

    err_g = ppixel_mse(g_img, g_ref) if g_ref is not None else np.zeros(g_img.shape[:2])
    err_s = ppixel_mse(s_img, s_ref) if s_ref is not None else np.zeros(s_img.shape[:2])
    vmax = max(np.percentile(err_g, 99), np.percentile(err_s, 99), 1e-6)

    ax1 = fig.add_subplot(gs[0])
    ax1.imshow(tm_g); ax1.axis('off')
    ax1.set_title('GILO', color=C['gilo_l'], pad=8)
    mse_g = mse(g_img, g_ref) if g_ref is not None else 0
    label_box(ax1, f"MSE: {mse_g:.4f}")

    ax2 = fig.add_subplot(gs[1])
    ax2.imshow(tm_s); ax2.axis('off')
    ax2.set_title('Standard', color=C['std_l'], pad=8)
    mse_s = mse(s_img, s_ref) if s_ref is not None else 0
    label_box(ax2, f"MSE: {mse_s:.4f}")

    ax3 = fig.add_subplot(gs[2])
    composite = np.zeros((*err_g.shape, 3))
    composite[..., 0] = np.clip(err_s / vmax, 0, 1)   # red = std error
    composite[..., 2] = np.clip(err_g / vmax, 0, 1)   # blue = gilo error
    ax3.imshow(composite); ax3.axis('off')
    ax3.set_title('Error (Red = Std,  Blue = GILO)', fontsize=11, pad=8)

    cax = fig.add_subplot(gs[3])
    sm = plt.cm.ScalarMappable(cmap='inferno', norm=plt.Normalize(0, vmax))
    sm.set_array([])
    cb = fig.colorbar(sm, cax=cax)
    cb.set_label('Per-pixel MSE', fontsize=10)
    cb.ax.tick_params(labelsize=8)

    fig.suptitle(title, fontsize=16, fontweight='bold', y=1.02)
    save(fig, fname)


# ── Plot 2: Convergence curves (GILO + Standard on same axes) ───────────────

def plot_convergence(gilo_data, std_data):
    """gilo_data / std_data: list of (spp, mse) tuples, sorted by spp."""
    fig, ax = plt.subplots(figsize=(8.5, 5.5))

    def draw(data, color, light, label):
        ss = [d[0] for d in data]
        ms = [d[1] for d in data]
        ax.plot(ss, ms, 'o-', color=color, lw=2.5, markersize=9,
                markerfacecolor=light, markeredgecolor='white', mew=1.5,
                zorder=5, label=label)
        for s, m in zip(ss, ms):
            ax.annotate(f'{m:.4f}', (s, m), textcoords='offset points',
                        xytext=(8, 10), fontsize=8.5, color=light, fontweight='bold')
        if len(ss) >= 2:
            c = np.polyfit(np.log(np.array(ss, float)), np.log(np.array(ms, float)), 1)
            xs = np.linspace(min(ss)*0.8, max(ss)*1.2, 100)
            ax.plot(xs, np.exp(np.polyval(c, np.log(xs))), '--', color=color,
                    lw=1.3, alpha=0.5, label=f'  fit (slope {c[0]:.2f})')

    if gilo_data:
        draw(gilo_data, C['gilo'], C['gilo_l'], 'GILO')
    if std_data:
        draw(std_data, C['std'], C['std_l'], 'Standard')

    all_spp = sorted(set(d[0] for d in gilo_data + std_data))
    ax.set_xscale('log', base=2)
    ax.set_yscale('log')
    ax.xaxis.set_major_formatter(ticker.ScalarFormatter())
    ax.set_xticks(all_spp)
    ax.set_xlabel('Samples Per Pixel (SPP)')
    ax.set_ylabel('MSE (vs own 512-SPP reference)')
    ax.set_title('Convergence — GILO vs Standard Path Tracer')
    ax.legend(framealpha=0.9)
    ax.grid(True, which='both', ls=':', alpha=0.3)
    save(fig, 'convergence_curve')


# ── Plot 3: MSE bar chart ───────────────────────────────────────────────────

def plot_mse_bars(experiments):
    labels    = [e['label'] for e in experiments]
    g_mses    = [e['gilo_mse'] for e in experiments]
    s_mses    = [e['std_mse']  for e in experiments]

    x = np.arange(len(labels)); w = 0.35
    fig, ax = plt.subplots(figsize=(9, 5.5))
    bg = ax.bar(x - w/2, g_mses, w, label='GILO', color=C['gilo'],
                edgecolor='white', lw=0.5, alpha=0.9, zorder=3)
    bs = ax.bar(x + w/2, s_mses, w, label='Standard', color=C['std'],
                edgecolor='white', lw=0.5, alpha=0.9, zorder=3)
    for b in bg:
        ax.text(b.get_x()+b.get_width()/2, b.get_height(), f'{b.get_height():.4f}',
                ha='center', va='bottom', fontsize=9, fontweight='bold', color=C['gilo_l'])
    for b in bs:
        ax.text(b.get_x()+b.get_width()/2, b.get_height(), f'{b.get_height():.4f}',
                ha='center', va='bottom', fontsize=9, fontweight='bold', color=C['std_l'])
    ax.set_xticks(x); ax.set_xticklabels(labels)
    ax.set_ylabel('MSE (each vs own 512-SPP reference)')
    ax.set_title('Error Comparison — GILO vs Standard')
    ax.legend(framealpha=0.9)
    ax.grid(True, axis='y', ls=':', alpha=0.3); ax.set_axisbelow(True)
    save(fig, 'mse_bar_chart')


# ── Plot 4: Convergence image grid (GILO top, Standard bottom) ──────────────

def plot_convergence_grid(imgs, gilo_ref, std_ref):
    spps = [16, 32, 64, 256]
    gk = [(s, f"D_gilo_{s}spp.exr") for s in spps if f"D_gilo_{s}spp.exr" in imgs]
    sk = [(s, f"D_std_{s}spp.exr")  for s in spps if f"D_std_{s}spp.exr"  in imgs]
    n = max(len(gk), len(sk))
    if n == 0:
        return

    fig, axes = plt.subplots(2, n, figsize=(4*n, 8.5),
                             gridspec_kw={'height_ratios': [1, 1],
                                          'hspace': 0.12, 'wspace': 0.04})
    if n == 1:
        axes = axes.reshape(2, 1)

    for i, (spp, key) in enumerate(gk):
        tm = tonemap(imgs[key])
        axes[0, i].imshow(tm); axes[0, i].axis('off')
        m = mse(imgs[key], gilo_ref) if gilo_ref is not None else 0
        axes[0, i].set_title(f'{spp} SPP — MSE {m:.4f}', fontsize=11, pad=6)

    for i, (spp, key) in enumerate(sk):
        tm = tonemap(imgs[key])
        axes[1, i].imshow(tm); axes[1, i].axis('off')
        m = mse(imgs[key], std_ref) if std_ref is not None else 0
        axes[1, i].set_title(f'{spp} SPP — MSE {m:.4f}', fontsize=11, pad=6)

    axes[0, 0].text(-0.08, 0.5, 'GILO', transform=axes[0, 0].transAxes,
                    fontsize=13, fontweight='bold', va='center', rotation=90,
                    color=C['gilo_l'])
    axes[1, 0].text(-0.08, 0.5, 'Standard', transform=axes[1, 0].transAxes,
                    fontsize=13, fontweight='bold', va='center', rotation=90,
                    color=C['std_l'])

    fig.suptitle('Convergence — Render Quality vs Sample Count',
                 fontsize=15, fontweight='bold', y=1.01)
    save(fig, 'convergence_grid')


# ── Plot 5: Per-channel R/G/B error ─────────────────────────────────────────

def plot_channel_mse(imgs, gilo_ref, std_ref):
    if gilo_ref is None or std_ref is None:
        return
    pairs = [
        ("A_gilo_64spp.exr", "A_std_64spp.exr", "GI (64 SPP)"),
        ("B_gilo_32spp.exr", "B_std_32spp.exr", "Direct (32 SPP)"),
        ("C_gilo_64spp.exr", "C_std_64spp.exr", "White (64 SPP)"),
    ]
    valid = [(g, s, l) for g, s, l in pairs if g in imgs and s in imgs]
    if not valid:
        return

    ch_names = ['R', 'G', 'B']
    ch_col = ['#EF4444', '#22C55E', '#3B82F6']
    n = len(valid)
    fig, axes = plt.subplots(1, n, figsize=(5*n, 5), sharey=True)
    if n == 1:
        axes = [axes]

    for idx, (gk, sk, label) in enumerate(valid):
        gi, si = imgs[gk], imgs[sk]
        g_ch = [float(np.mean((np.clip(gi[...,c],0,50)-np.clip(gilo_ref[...,c],0,50))**2)) for c in range(3)]
        s_ch = [float(np.mean((np.clip(si[...,c],0,50)-np.clip(std_ref[...,c],0,50))**2))  for c in range(3)]
        x = np.arange(3); w = 0.35
        axes[idx].bar(x-w/2, g_ch, w, color=[cc+'99' for cc in ch_col],
                      edgecolor=C['gilo'], lw=2, label='GILO')
        axes[idx].bar(x+w/2, s_ch, w, color=[cc+'44' for cc in ch_col],
                      edgecolor=C['std'], lw=2, label='Standard', linestyle='--')
        axes[idx].set_xticks(x); axes[idx].set_xticklabels(ch_names, fontsize=12, fontweight='bold')
        axes[idx].set_title(label, fontsize=12)
        axes[idx].grid(True, axis='y', ls=':', alpha=0.3); axes[idx].set_axisbelow(True)
        if idx == 0:
            axes[idx].set_ylabel('Channel MSE (vs own ref)')
            axes[idx].legend(framealpha=0.9, fontsize=9)

    fig.suptitle('Per-Channel Error — GILO vs Standard', fontsize=14, fontweight='bold', y=1.02)
    save(fig, 'channel_mse')


# ── Main ─────────────────────────────────────────────────────────────────────

def main():
    if not os.path.isdir(BASE):
        print(f"ERROR: {BASE} not found."); sys.exit(1)
    os.makedirs(PLOT_DIR, exist_ok=True)

    exrs = sorted(f for f in os.listdir(BASE) if f.endswith('.exr'))
    if not exrs:
        print("No EXR files found."); sys.exit(1)

    print(f"\n  Reading {len(exrs)} EXR files...")
    imgs = {}
    for f in exrs:
        print(f"    {f}")
        imgs[f] = read_exr(os.path.join(BASE, f))

    gilo_ref = imgs.get("E_gilo_ref_512spp.exr")
    std_ref  = imgs.get("E_std_ref_512spp.exr")

    if gilo_ref is None:
        print("\n  WARNING: E_gilo_ref_512spp.exr missing — MSE for GILO will be 0")
    if std_ref is None:
        print("\n  WARNING: E_std_ref_512spp.exr missing — MSE for Standard will be 0")

    # ── MSE Table ────────────────────────────────────────────────
    rows = []
    print(f"\n{'='*72}")
    print(f"  {'Render':<38} {'Ref':<10} {'MSE':>10} {'RMSE':>10}")
    print(f"{'='*72}")

    for k in sorted(imgs):
        if k.startswith('E_'):
            continue
        if 'gilo' in k:
            ref, ref_name = gilo_ref, 'GILO-512'
        else:
            ref, ref_name = std_ref, 'Std-512'
        if ref is None:
            continue
        m, r = mse(imgs[k], ref), rmse(imgs[k], ref)
        label = k.replace('.exr', '')
        print(f"  {label:<38} {ref_name:<10} {m:>10.5f} {r:>10.5f}")
        rows.append((label, ref_name, m, r))

    print(f"{'='*72}")

    # ── CSV ──────────────────────────────────────────────────────
    csv_path = os.path.join(BASE, "mse_results.csv")
    with open(csv_path, 'w') as f:
        f.write("experiment,reference,mse,rmse\n")
        for label, ref_name, m, r in rows:
            f.write(f"{label},{ref_name},{m:.6f},{r:.6f}\n")
    print(f"\n  CSV -> {csv_path}")

    # ── Plots ────────────────────────────────────────────────────
    print(f"\n  Generating plots...\n")

    # 1. Side-by-side comparisons
    comps = [
        ("A_gilo_64spp.exr", "A_std_64spp.exr",
         "Experiment A — GI + Fluorescence (64 SPP)", "comparison_A_gi"),
        ("B_gilo_32spp.exr", "B_std_32spp.exr",
         "Experiment B — Direct Illumination, Blue Light (32 SPP)", "comparison_B_direct"),
        ("C_gilo_64spp.exr", "C_std_64spp.exr",
         "Experiment C — White Light + Fluorescence (64 SPP)", "comparison_C_white"),
        ("E_gilo_ref_512spp.exr", "E_std_ref_512spp.exr",
         "Reference — 512 SPP", "comparison_ref"),
    ]
    for gk, sk, title, fname in comps:
        if gk in imgs and sk in imgs:
            print(f"  [comparison] {fname}")
            plot_comparison(imgs[gk], imgs[sk], gilo_ref, std_ref, title, fname)

    # 2. Convergence curves (both integrators)
    spps = [16, 32, 64, 256]
    gilo_conv, std_conv = [], []
    for s in spps:
        gk = f"D_gilo_{s}spp.exr"
        sk = f"D_std_{s}spp.exr"
        if gk in imgs and gilo_ref is not None:
            gilo_conv.append((s, mse(imgs[gk], gilo_ref)))
        if sk in imgs and std_ref is not None:
            std_conv.append((s, mse(imgs[sk], std_ref)))
    if gilo_conv or std_conv:
        print("  [convergence curve]")
        plot_convergence(gilo_conv, std_conv)

    # 3. MSE bar chart
    bar_data = []
    for gk, sk, title, _ in comps[:3]:
        if gk in imgs and sk in imgs and gilo_ref is not None and std_ref is not None:
            bar_data.append({
                'label': title.split('—')[1].strip().split('(')[0].strip(),
                'gilo_mse': mse(imgs[gk], gilo_ref),
                'std_mse':  mse(imgs[sk], std_ref),
            })
    if bar_data:
        print("  [MSE bar chart]")
        plot_mse_bars(bar_data)

    # 4. Convergence image grid
    print("  [convergence grid]")
    plot_convergence_grid(imgs, gilo_ref, std_ref)

    # 5. Per-channel error
    print("  [channel MSE]")
    plot_channel_mse(imgs, gilo_ref, std_ref)

    print(f"\n  Done! All plots in {PLOT_DIR}/")
    print(f"  Use the PDFs for your LaTeX report.\n")


if __name__ == "__main__":
    main()

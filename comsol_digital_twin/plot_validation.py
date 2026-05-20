#!/usr/bin/env python3
"""
COMSOL Digital Twin Validation — Visualization for scientific review.

Generates two figures:
  1. Per-coil magnitude validation (bb/scB ratios at each position)
  2. Sim/Ana validation (COMSOL vs analytical dipole formula)
"""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np

# ============================================================
# DATA: Per-coil |bb|/|scB| ratios from compute_txcal.py
# ============================================================

positions = [
    "(0, 6, 0)\nr = 6.00 m\non-axis",
    "(3, 5, 1)\nr = 5.92 m\noff-axis",
    "(2, 8, 1)\nr = 8.31 m\nfar-field",
]

# bb/scB per-coil magnitude ratios
bb_scB = {
    "X-coil (dipole X)": [1.036, 1.058, 1.060],
    "Z-coil (dipole Y)": [1.005, 1.106, 1.082],
    "Y-coil (dipole Z)": [1.007, 1.097, 1.058],
}

# cos_sim per coil
cos_sims = {
    "X-coil": [0.998, 0.968, 0.990],
    "Z-coil": [0.993, 0.979, 0.972],
    "Y-coil": [0.995, 0.901, 0.917],
}

# Sim/Ana at (1,4,0) — COMSOL vs analytical dipole (interior point)
sim_ana_labels = ["Bx", "By", "Bz"]
sim_ana_data = {
    "X-coil": [1.11, 1.00, None],   # Bz=0 analytically
    "Z-coil": [1.00, 0.95, None],
    "Y-coil": [None, None, 1.09],
}

# ============================================================
# FIGURE 1: Per-coil magnitude validation
# ============================================================

fig, axes = plt.subplots(1, 2, figsize=(14, 5.5), gridspec_kw={'width_ratios': [2, 1.2]})
fig.suptitle("COMSOL Digital Twin — Validation Against Measured Data",
             fontsize=14, fontweight='bold', y=0.98)

ax1 = axes[0]
x = np.arange(len(positions))
width = 0.22
colors = ['#2196F3', '#4CAF50', '#FF9800']
coil_names = list(bb_scB.keys())

for idx, (coil, ratios) in enumerate(bb_scB.items()):
    bars = ax1.bar(x + (idx - 1) * width, ratios, width,
                   label=coil, color=colors[idx], alpha=0.85, edgecolor='white', linewidth=0.5)
    for bar, val in zip(bars, ratios):
        ax1.text(bar.get_x() + bar.get_width()/2, bar.get_height() + 0.005,
                 "%.1f%%" % ((val - 1) * 100), ha='center', va='bottom', fontsize=8, fontweight='bold')

ax1.axhline(y=1.0, color='black', linestyle='-', linewidth=1.0, alpha=0.7)
ax1.axhspan(0.9, 1.1, alpha=0.08, color='green')
ax1.axhspan(0.8, 1.2, alpha=0.05, color='green')
ax1.set_ylim(0.85, 1.20)
ax1.set_xticks(x)
ax1.set_xticklabels(positions, fontsize=9)
ax1.set_ylabel("|bb| / |scB|  (measured / predicted)", fontsize=10)
ax1.set_title("Per-Coil Magnitude Ratio: Measured vs Analytical Model", fontsize=11, pad=10)
ax1.legend(loc='upper left', fontsize=8, framealpha=0.9)
ax1.text(0.98, 0.02, "Green band: ±10% / ±20%", transform=ax1.transAxes,
         ha='right', va='bottom', fontsize=7, color='gray')
ax1.grid(axis='y', alpha=0.3)

# Panel 2: Direction accuracy (cos_sim)
ax2 = axes[1]
x2 = np.arange(len(positions))
width2 = 0.22

for idx, (coil, sims) in enumerate(cos_sims.items()):
    bars = ax2.bar(x2 + (idx - 1) * width2, sims, width2,
                   label=coil, color=colors[idx], alpha=0.85, edgecolor='white', linewidth=0.5)
    for bar, val in zip(bars, sims):
        ax2.text(bar.get_x() + bar.get_width()/2, bar.get_height() + 0.002,
                 "%.3f" % val, ha='center', va='bottom', fontsize=7)

ax2.axhline(y=1.0, color='black', linestyle='-', linewidth=1.0, alpha=0.7)
ax2.set_ylim(0.85, 1.05)
ax2.set_xticks(x2)
ax2.set_xticklabels(["(0,6,0)", "(3,5,1)", "(2,8,1)"], fontsize=9)
ax2.set_ylabel("Cosine Similarity", fontsize=10)
ax2.set_title("Field Direction Accuracy", fontsize=11, pad=10)
ax2.grid(axis='y', alpha=0.3)

plt.tight_layout(rect=[0, 0, 1, 0.94])
plt.savefig('/mnt/user-data/outputs/validation_magnitudes.png', dpi=180, bbox_inches='tight',
            facecolor='white')
plt.close()

# ============================================================
# FIGURE 2: Full summary — Sim/Ana + calibration chain
# ============================================================

fig2, axes2 = plt.subplots(1, 2, figsize=(14, 5.5), gridspec_kw={'width_ratios': [1, 1.5]})
fig2.suptitle("COMSOL Simulation Accuracy — Two-Stage Validation",
              fontsize=14, fontweight='bold', y=0.98)

# Panel A: Sim/Ana at interior point
ax3 = axes2[0]
ax3.set_title("Stage 1: COMSOL vs Analytical Dipole\nat (1, 4, 0) m  [r = 4.12 m]", fontsize=10, pad=10)

bar_data = []
bar_labels = []
bar_colors_list = []
coil_short = ["X-coil", "Z-coil", "Y-coil"]
component_labels = ["Bx", "By", "Bz"]

for ci, (coil, vals) in enumerate(sim_ana_data.items()):
    for vi, val in enumerate(vals):
        if val is not None:
            bar_data.append(val)
            bar_labels.append("%s\n%s" % (coil_short[ci], component_labels[vi]))
            bar_colors_list.append(colors[ci])

x3 = np.arange(len(bar_data))
bars3 = ax3.bar(x3, bar_data, 0.5, color=bar_colors_list, alpha=0.85, edgecolor='white')
for bar, val in zip(bars3, bar_data):
    ax3.text(bar.get_x() + bar.get_width()/2, bar.get_height() + 0.005,
             "%.2f" % val, ha='center', va='bottom', fontsize=9, fontweight='bold')

ax3.axhline(y=1.0, color='black', linestyle='-', linewidth=1.0, alpha=0.7)
ax3.axhspan(0.95, 1.05, alpha=0.08, color='green')
ax3.axhspan(0.9, 1.1, alpha=0.05, color='green')
ax3.set_ylim(0.85, 1.20)
ax3.set_xticks(x3)
ax3.set_xticklabels(bar_labels, fontsize=8)
ax3.set_ylabel("Sim / Analytical", fontsize=10)
ax3.text(0.02, 0.02, "Only non-zero components shown\n(on-axis point has zero cross-terms)",
         transform=ax3.transAxes, fontsize=7, color='gray', va='bottom')
ax3.grid(axis='y', alpha=0.3)

# Panel B: End-to-end error summary
ax4 = axes2[1]
ax4.set_title("Stage 2: End-to-End  |  COMSOL → computeCal → type 67", fontsize=10, pad=10)

# Combined error per position
positions_short = ["(0,6,0)\n6.0m", "(3,5,1)\n5.9m", "(2,8,1)\n8.3m"]
mean_ratios = [
    np.mean([1.036, 1.005, 1.007]),
    np.mean([1.058, 1.106, 1.097]),
    np.mean([1.060, 1.082, 1.058]),
]
min_ratios = [
    min(1.036, 1.005, 1.007),
    min(1.058, 1.106, 1.097),
    min(1.060, 1.082, 1.058),
]
max_ratios = [
    max(1.036, 1.005, 1.007),
    max(1.058, 1.106, 1.097),
    max(1.060, 1.082, 1.058),
]

x4 = np.arange(len(positions_short))
err_low = [m - lo for m, lo in zip(mean_ratios, min_ratios)]
err_high = [hi - m for m, hi in zip(mean_ratios, max_ratios)]

bars4 = ax4.bar(x4, [(m - 1) * 100 for m in mean_ratios], 0.5,
                color=['#2196F3', '#4CAF50', '#FF9800'], alpha=0.85, edgecolor='white')
ax4.errorbar(x4, [(m - 1) * 100 for m in mean_ratios],
             yerr=[[e * 100 for e in err_low], [e * 100 for e in err_high]],
             fmt='none', ecolor='black', capsize=5, linewidth=1.5)

for bar, val in zip(bars4, mean_ratios):
    ax4.text(bar.get_x() + bar.get_width()/2, bar.get_height() + 0.8,
             "%.1f%%" % ((val - 1) * 100), ha='center', va='bottom', fontsize=10, fontweight='bold')

ax4.axhline(y=0, color='black', linestyle='-', linewidth=0.8, alpha=0.5)
ax4.axhspan(-10, 10, alpha=0.05, color='green')
ax4.set_ylim(-2, 14)
ax4.set_xticks(x4)
ax4.set_xticklabels(positions_short, fontsize=9)
ax4.set_ylabel("Mean deviation from ideal (%)", fontsize=10)
ax4.text(0.98, 0.98, "Error bars: min/max across 3 TX coils",
         transform=ax4.transAxes, ha='right', va='top', fontsize=7, color='gray')
ax4.grid(axis='y', alpha=0.3)

plt.tight_layout(rect=[0, 0, 1, 0.94])
plt.savefig('/mnt/user-data/outputs/validation_summary.png', dpi=180, bbox_inches='tight',
            facecolor='white')
plt.close()

print("Generated:")
print("  /mnt/user-data/outputs/validation_magnitudes.png")
print("  /mnt/user-data/outputs/validation_summary.png")

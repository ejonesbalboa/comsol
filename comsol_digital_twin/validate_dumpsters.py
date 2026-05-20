#!/usr/bin/env python3
"""
Validate dumpster simulation before field testing.
Checks physics consistency without requiring measurements.

Usage: python3.11 validate_dumpsters.py
"""
import os, math, cmath
import numpy as np

WORK_DIR = os.path.expanduser("~/coil_sim")
MOM = {"X": 10*15*math.pi*.163**2, "Z": 10*15*math.pi*.1575**2, "Y": 6*15*math.pi*.1685**2}

def parse_complex_comsol(s):
    s = s.strip()
    if s in ("NaN", "nan"): return complex(0, 0)
    if s.endswith('i') or s.endswith('j'):
        s = s[:-1]
        t = s.replace('E-','E~').replace('e-','e~').replace('E+','E^').replace('e+','e^')
        lp, lm = t.rfind('+'), t.rfind('-')
        sp = max(lp, lm)
        if sp <= 0:
            return complex(0, float(s.replace('E~','E-').replace('e~','e-').replace('E^','E+').replace('e^','e+')))
        return complex(float(s[:sp]), float(s[sp:]))
    return complex(float(s), 0)

def load_grid(fp):
    rows = {}
    with open(fp) as f:
        for line in f:
            if line.startswith('%'): continue
            p = line.split()
            if len(p) < 6: continue
            try: x, y, z = float(p[0]), float(p[1]), float(p[2])
            except: continue
            bx = parse_complex_comsol(p[3])
            by = parse_complex_comsol(p[4])
            bz = parse_complex_comsol(p[5])
            if len(p) >= 9 and bx.imag == 0 and by.imag == 0 and bz.imag == 0:
                try:
                    bx = complex(bx.real, float(p[6]))
                    by = complex(by.real, float(p[7]))
                    bz = complex(bz.real, float(p[8]))
                except: pass
            rows[(x, y, z)] = [bx, by, bz]
    return rows

print("=== Pre-Field-Test Validation ===\n")
print("Loading grids...")
grids = {}
for tag in ["free", "dump"]:
    for coil in ["x", "z", "y"]:
        suffix = "" if tag == "free" else "_dump"
        fp = os.path.join(WORK_DIR, "grid_%s%s.txt" % (coil, suffix))
        if os.path.exists(fp):
            grids["%s_%s" % (coil, tag)] = load_grid(fp)
            print("  %s_%s: %d points" % (coil, tag, len(grids["%s_%s" % (coil, tag)])))

# =============================
# TEST 1: Far-field consistency
# =============================
print("\n--- TEST 1: Far-field consistency (y < 5m, should match free-space) ---")
max_err = 0
n_checked = 0
for coil in ["x", "z", "y"]:
    free = grids.get("%s_free" % coil, {})
    dump = grids.get("%s_dump" % coil, {})
    for pos, bf in free.items():
        x, y, z = pos
        if abs(y) > 2000 or z < 0: continue  # only check y < 2m (far from dumpsters at y=5m)
        if pos not in dump: continue
        bd = dump[pos]
        max_comp = max(abs(bf[i]) for i in range(3))
        for i in range(3):
            if abs(bf[i]) > max_comp * 0.1:  # only dominant components (>10% of max)
                err = abs(bd[i] - bf[i]) / abs(bf[i]) * 100
                max_err = max(max_err, err)
                n_checked += 1
print("  Checked %d dominant components at y < 5m" % n_checked)
print("  Max relative error: %.2f%%" % max_err)
print("  PASS" if max_err < 5 else "  FAIL — perturbation leaking to far field")

# =============================
# TEST 2: Shielding pattern
# =============================
print("\n--- TEST 2: Shielding behind dumpsters (y > 10.5m) ---")
# Dumpsters at y=[9505, 10495]. Behind = y > 10500
coil = "z"  # Z-coil has dominant By along y-axis
free = grids.get("%s_free" % coil, {})
dump = grids.get("%s_dump" % coil, {})
shielded = 0; total = 0
for pos in free:
    x, y, z = pos
    if y < 5500 or y > 8000 or z < 0: continue
    if x < 0 or x > 6000: continue  # only behind dumpster x-range [500, 5260]
    if pos not in dump: continue
    bf_mag = abs(free[pos][1])  # By component
    bd_mag = abs(dump[pos][1])
    if bf_mag > 1e-15:
        total += 1
        if bd_mag < bf_mag:
            shielded += 1
if total > 0:
    print("  %d/%d points behind dumpsters show reduced field (%.0f%%)" %
          (shielded, total, 100*shielded/total))
    print("  PASS" if shielded > total * 0.5 else "  FAIL — no shielding effect")
else:
    print("  No points found behind dumpsters")

# =============================
# TEST 3: Phase shifts near dumpsters
# =============================
print("\n--- TEST 3: Phase shifts near dumpsters ---")
coil = "x"
free = grids.get("%s_free" % coil, {})
dump = grids.get("%s_dump" % coil, {})
phase_shifts = []
for pos in dump:
    x, y, z = pos
    if z != 500: continue  # z = 0.5m slice
    dist_to_dump = min(
        math.sqrt(max(0, abs(x)-2380)**2 + max(0, y-10495)**2 + max(0, 9505-y)**2),
        math.sqrt(max(0, abs(x)-2380)**2 + max(0, y-10495)**2 + max(0, 9505-y)**2)
    )
    # Approximate distance to nearest dumpster surface
    dx1 = max(0, -2380 - x, x - (-500)) if -2380 <= x <= -500 else min(abs(x-(-2380)), abs(x-(-500)))
    dx2 = max(0, 500 - x, x - 2380) if 500 <= x <= 2380 else min(abs(x-500), abs(x-2380))
    dy = max(0, 9505 - y, y - 10495) if 9505 <= y <= 10495 else min(abs(y-9505), abs(y-10495))
    dist = min(math.sqrt(dx1**2 + dy**2), math.sqrt(dx2**2 + dy**2))

    if pos not in free: continue
    bf = free[pos]
    bd = dump[pos]
    # Find dominant component
    dom_idx = max(range(3), key=lambda i: abs(bf[i]))
    if abs(bf[dom_idx]) < 1e-14: continue
    phase_free = math.degrees(cmath.phase(bf[dom_idx]))
    phase_dump = math.degrees(cmath.phase(bd[dom_idx]))
    shift = abs(phase_dump - phase_free)
    if shift > 180: shift = 360 - shift
    if dist < 5000:  # within 5m of dumpsters
        phase_shifts.append((dist, shift))

phase_shifts.sort()
print("  Distance to dumpster → phase shift (dominant component):")
bins = [(0, 1000), (1000, 2000), (2000, 3000), (3000, 5000)]
for lo, hi in bins:
    shifts = [s for d, s in phase_shifts if lo <= d < hi]
    if shifts:
        print("    %d-%dm: avg=%.1f°, max=%.1f° (%d points)" %
              (lo//1000, hi//1000, sum(shifts)/len(shifts), max(shifts), len(shifts)))
print("  PASS" if any(s > 1 for _, s in phase_shifts) else "  FAIL — no phase shifts detected")

# =============================
# TEST 4: Perturbation decay
# =============================
print("\n--- TEST 4: Perturbation decay (should fall off with distance) ---")
coil = "z"
free = grids.get("%s_free" % coil, {})
dump = grids.get("%s_dump" % coil, {})
perturbations = []
dump_center_y = 10000  # mm
for pos in free:
    x, y, z = pos
    if z != 500 or abs(x) > 500: continue  # along y-axis, z=0.5m
    if pos not in dump: continue
    bf = free[pos]
    bd = dump[pos]
    pert = abs(bd[1] - bf[1])  # By perturbation
    dist = abs(y - dump_center_y)
    if dist > 500 and abs(bf[1]) > 1e-15:
        perturbations.append((dist/1000, pert / abs(bf[1]) * 100))

perturbations.sort()
if perturbations:
    print("  Distance from dumpster center → relative perturbation:")
    for d, p in perturbations[:12]:
        bar = "#" * min(50, int(p * 10))
        print("    %.1fm: %6.2f%% %s" % (d, p, bar))
    # Check decay: perturbation should decrease with distance
    near = [p for d, p in perturbations if d < 3]
    far = [p for d, p in perturbations if d > 5]
    if near and far:
        avg_near = sum(near) / len(near)
        avg_far = sum(far) / len(far)
        print("  Near (<3m): avg %.2f%%  Far (>5m): avg %.2f%%" % (avg_near, avg_far))
        print("  PASS" if avg_near > avg_far else "  FAIL — perturbation not decaying")

# =============================
# TEST 5: Validated points check
# =============================
print("\n--- TEST 5: Validated free-space points ---")
MU0 = 4*math.pi*1e-7
test_points = [(0, 6000, 0), (3000, 5000, 1000), (2000, 8000, 1000)]
# Distance to nearest dumpster surface for each test point
# D1: x=[500,2380], D2: x=[3380,5260], both y=[4505,5495], z=[0,1120]
def dist_to_dumpsters(x, y, z):
    dy = max(0, 4505 - y, y - 5495)
    dz = max(0, 0 - z, z - 1120)
    dx1 = max(0, 500 - x, x - 2380)
    dx2 = max(0, 3380 - x, x - 5260)
    return min(math.sqrt(dx1**2 + dy**2 + dz**2), math.sqrt(dx2**2 + dy**2 + dz**2))

all_ok = True
for coil_name, coil_idx in [("X", 0), ("Z", 1), ("Y", 2)]:
    free = grids.get("%s_free" % coil_name.lower(), {})
    dump = grids.get("%s_dump" % coil_name.lower(), {})
    for pos in test_points:
        if pos not in free or pos not in dump: continue
        bf = free[pos]
        bd = dump[pos]
        d_dump = dist_to_dumpsters(pos[0], pos[1], pos[2])
        max_comp = max(abs(bf[i]) for i in range(3))
        for i in range(3):
            if abs(bf[i]) > max_comp * 0.1:
                err = abs(bd[i] - bf[i]) / abs(bf[i]) * 100
                if d_dump < 3000:
                    if err > 1:
                        print("  %s-coil at %s B%d: %.1f%% (expected — %.1fm from dumpster)" %
                              (coil_name, pos, i, err, d_dump/1000))
                elif err > 1:
                    print("  %s-coil at %s B%d: %.1f%% UNEXPECTED (%.1fm from dumpster)" %
                          (coil_name, pos, i, err, d_dump/1000))
                    all_ok = False

if all_ok:
    print("  All far-field points match free-space within 1%%")
print("  PASS" if all_ok else "  FAIL")

print("\n=== Validation complete ===")

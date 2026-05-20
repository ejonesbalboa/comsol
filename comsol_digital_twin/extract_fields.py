#!/usr/bin/env python3
"""
Extract B-field from COMSOL grid files with FIXED receiver orientation.

Receiver has same orientation at ALL positions (confirmed by user):
  x_r = (+1,  0,  0)  global +X (left)
  y_r = ( 0, -1,  0)  global -Y (toward TX at (0,6,0))
  z_r = ( 0,  0, +1)  global +Z (up)

Combined transform M = scale * P_hw * R_fixed:
  predicted_Bx = +1.04 * Bz_global   (up component)
  predicted_By = -1.04 * By_global    (toward TX, flipped)
  predicted_Bz = +1.04 * Bx_global   (left component)

Usage:
    python3.11 extract_fields.py --point-m 1.0 4.0 0.5
"""
import numpy as np
import argparse
import os
import math

WORK_DIR = os.path.expanduser("~/coil_sim")

GRID_FILES = {
    "X": os.path.join(WORK_DIR, "grid_x.txt"),
    "Z": os.path.join(WORK_DIR, "grid_z.txt"),
    "Y": os.path.join(WORK_DIR, "grid_y.txt"),
}

MU0 = 4 * math.pi * 1e-7
CURRENT_A = 15.0

MOMENTS = {
    "X": 10 * CURRENT_A * math.pi * (0.163)**2,
    "Z": 10 * CURRENT_A * math.pi * (0.1575)**2,
    "Y":  6 * CURRENT_A * math.pi * (0.1685)**2,
}

COIL_AXIS = {"X": 0, "Z": 1, "Y": 2}

SCALE = 1.04

# Combined transform: M = scale * P_hw * R_fixed
# P_hw = [[0,0,1],[0,1,0],[1,0,0]]
# R_fixed = [[1,0,0],[0,-1,0],[0,0,1]]
# M/scale = [[0,0,1],[0,-1,0],[1,0,0]]
M_UNIT = np.array([[0, 0, 1],
                    [0, -1, 0],
                    [1, 0, 0]], dtype=float)

MEASURED = {
    (1.0, 4.0, 0.5): {
        "X": np.array([1.703e-10, -6.898e-10, -2.009e-10]),
        "Z": np.array([2.071e-10, -7.536e-10, 6.741e-10]),
        "Y": np.array([-5.186e-10, -2.173e-10, 1.353e-10]),
    },
    (3.0, 8.0, 0.5): {
        "X": np.array([6.889e-11, -2.384e-10, -3.948e-10]),
        "Z": np.array([5.343e-11, -8.378e-10, 2.905e-10]),
        "Y": np.array([-4.469e-10, 3.368e-11, 3.281e-11]),
    },
    (0.0, 6.0, 0.0): {
        "X": np.array([7.106e-11, -6.442e-11, -4.850e-10]),
        "Z": np.array([9.361e-11, -9.528e-10, 9.324e-11]),
        "Y": np.array([-4.829e-10, -5.166e-11, 3.583e-11]),
    },
}


def parse_complex(s):
    s = s.strip()
    if s == "NaN" or s == "nan":
        return float('nan'), float('nan')
    if s.endswith('i') or s.endswith('j'):
        s = s[:-1]
        temp = s.replace('E-', 'E~').replace('e-', 'e~').replace('E+', 'E^').replace('e+', 'e^')
        last_plus = temp.rfind('+')
        last_minus = temp.rfind('-')
        split_pos = max(last_plus, last_minus)
        if split_pos <= 0:
            imag_str = s.replace('E~', 'E-').replace('e~', 'e-').replace('E^', 'E+').replace('e^', 'e+')
            return 0.0, float(imag_str)
        real_str = s[:split_pos]
        imag_str = s[split_pos:]
        return float(real_str), float(imag_str)
    else:
        return float(s), 0.0


def load_grid(filepath):
    rows = []
    with open(filepath, "r") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("%"):
                continue
            parts = line.split()
            if len(parts) < 6:
                continue
            try:
                x, y, z = float(parts[0]), float(parts[1]), float(parts[2])
            except ValueError:
                continue
            bx_re, bx_im = parse_complex(parts[3])
            by_re, by_im = parse_complex(parts[4])
            bz_re, bz_im = parse_complex(parts[5])
            if np.isnan(bx_re):
                continue
            rows.append([x, y, z, bx_re, by_re, bz_re, bx_im, by_im, bz_im])
    return np.array(rows) if rows else np.array([]).reshape(0, 9)


def find_point(data, x, y, z):
    if len(data) == 0:
        return None
    d = np.sqrt((data[:, 0]-x)**2 + (data[:, 1]-y)**2 + (data[:, 2]-z)**2)
    idx = np.argmin(d)
    row = data[idx]
    return {
        "dist_mm": d[idx],
        "B_re": np.array([row[3], row[4], row[5]]),
        "B_im": np.array([row[6], row[7], row[8]]),
    }


def analytical_unit_dipole(pos_m, coil):
    r_vec = np.array(pos_m)
    r = np.linalg.norm(r_vec)
    rhat = r_vec / r
    r3 = r**3
    m = np.zeros(3)
    m[COIL_AXIS[coil]] = 1.0
    return (MU0 / (4 * math.pi)) * (3 * np.dot(m, rhat) * rhat - m) / r3


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--point-m", nargs=3, type=float, required=True)
    args = parser.parse_args()

    pos_m = args.point_m
    x_mm, y_mm, z_mm = [v * 1000 for v in pos_m]
    dist_m = np.linalg.norm(pos_m)

    coils = ["X", "Z", "Y"]
    axis_names = {0: "X", 1: "Y", 2: "Z"}

    # Load COMSOL grids
    print("Loading COMSOL grid files...")
    grids = {}
    for coil, filepath in GRID_FILES.items():
        if not os.path.exists(filepath):
            continue
        grids[coil] = load_grid(filepath)
        print("  %s: %d valid points" % (coil, len(grids[coil])))

    print("\nPosition: (%.2f, %.2f, %.2f) m, distance %.2fm" % (pos_m[0], pos_m[1], pos_m[2], dist_m))
    print("Receiver: FIXED orientation (same as (0,6,0) calibration)")
    print("Transform: predicted = %.2f * [[0,0,1],[0,-1,0],[1,0,0]] * B_unit" % SCALE)
    print("  predicted_Bx = +%.2f * Bz_global" % SCALE)
    print("  predicted_By = -%.2f * By_global" % SCALE)
    print("  predicted_Bz = +%.2f * Bx_global" % SCALE)

    # Process each coil
    print("\n" + "=" * 90)
    print("  COMSOL -> /moment -> fixed transform")
    print("=" * 90)

    predictions = {}

    for coil in coils:
        m = MOMENTS[coil]

        # Get B_global from COMSOL or analytical
        source = "ANALYTICAL"
        if coil in grids:
            result = find_point(grids[coil], x_mm, y_mm, z_mm)
            if result is not None and result["dist_mm"] < 100:
                B_global_re = result["B_re"]
                dd = result["dist_mm"]
                source = "COMSOL (EXACT)" if dd < 1 else ("COMSOL (%dmm off)" % int(dd))
            else:
                B_global_re = analytical_unit_dipole(pos_m, coil) * m
                if result is not None:
                    source = "ANALYTICAL (grid %dmm away)" % int(result["dist_mm"])
        else:
            B_global_re = analytical_unit_dipole(pos_m, coil) * m

        # Divide by moment
        B_unit = B_global_re / m

        # Analytical for comparison
        B_ana = analytical_unit_dipole(pos_m, coil)

        # Apply fixed transform
        B_pred = SCALE * (M_UNIT @ B_unit)

        predictions[coil] = B_pred

        # Sim/Ana ratios
        sa = []
        for i in range(3):
            if abs(B_ana[i]) > 1e-30:
                sa.append(abs(B_unit[i]) / abs(B_ana[i]))
            else:
                sa.append(float('inf'))

        print("\n  %s-coil (dipole along %s) [%s]:" % (coil, axis_names[COIL_AXIS[coil]], source))
        print("  %-18s %-14s %-14s %-14s" % ("", "Bx_global", "By_global", "Bz_global"))
        print("  %-18s %+.4e  %+.4e  %+.4e" % ("B_unit (sim)", B_unit[0], B_unit[1], B_unit[2]))
        print("  %-18s %+.4e  %+.4e  %+.4e" % ("B_unit (ana)", B_ana[0], B_ana[1], B_ana[2]))
        print("  %-18s %-14.2f %-14.2f %-14.2f" % ("Sim/Ana", sa[0], sa[1], sa[2]))
        print("  %-18s %-14s %-14s %-14s" % ("", "meas_Bx", "meas_By", "meas_Bz"))
        print("  %-18s %+.4e  %+.4e  %+.4e" % ("Predicted", B_pred[0], B_pred[1], B_pred[2]))

    # Compare to measured
    pos_key = (round(pos_m[0], 1), round(pos_m[1], 1), round(pos_m[2], 1))
    if pos_key in MEASURED:
        meas_data = MEASURED[pos_key]

        print("\n" + "=" * 90)
        print("  PREDICTED vs TYPE 67 MEASURED at (%.1f, %.1f, %.1f)" % pos_key)
        print("=" * 90)
        print("\n  %-6s %-6s %-16s %-16s %-10s %-6s" % ("Coil", "Comp", "Predicted", "Measured", "Ratio", "Sign"))
        print("  " + "-" * 60)

        n_good = 0
        n_total = 0
        for coil in coils:
            pred = predictions[coil]
            meas = meas_data[coil]
            for i, comp in enumerate(["Bx", "By", "Bz"]):
                p, mv = pred[i], meas[i]
                ratio = abs(p) / abs(mv) if abs(mv) > 1e-20 else float('inf')
                sign = "ok" if p * mv > 0 else "FLIP"
                good = " <<" if 0.8 < ratio < 1.2 and p * mv > 0 else ""
                n_total += 1
                if good:
                    n_good += 1
                print("  %-6s %-6s %-16.4e %-16.4e %-10.2f %-6s%s" % (coil, comp, p, mv, ratio, sign, good))

        print("\n  Per-coil vector comparison:")
        for coil in coils:
            pred = predictions[coil]
            meas = meas_data[coil]
            pn, mn = np.linalg.norm(pred), np.linalg.norm(meas)
            if pn > 0 and mn > 0:
                cos_sim = np.dot(pred, meas) / (pn * mn)
                mag_ratio = pn / mn
            else:
                cos_sim, mag_ratio = 0, float('inf')
            print("    %s: cos_sim = %+.4f, |pred|/|meas| = %.3f" % (coil, cos_sim, mag_ratio))

        print("\n  Overall: %d/%d components within 20%% with correct sign" % (n_good, n_total))
    else:
        print("\n  No measured data for %s" % str(pos_key))


if __name__ == "__main__":
    main()

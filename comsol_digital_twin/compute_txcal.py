#!/usr/bin/env python3
"""
MQS.ts computeCal pipeline with per-coil magnitude validation.

Usage:
    python3.11 compute_txcal.py
"""
import numpy as np
import cmath
import math

MU0 = 4 * math.pi * 1e-7
PI = math.pi
GROUND_RESISTIVITY = 1000.0
FREQUENCY = 20000.0
SKIN_DEPTH = math.sqrt(GROUND_RESISTIVITY / (PI * FREQUENCY * MU0))

ROTM = np.array([[0, 0, 1], [0, -1, 0], [1, 0, 0]], dtype=float)
HHPHASE = 0.25 * PI - 0.15


def compute_scB(rrx):
    rtx = [0.0, 0.0, rrx[2]]
    rr = [rrx[0] - rtx[0], rrx[1] - rtx[1], rrx[2] - rtx[2]]
    rrmag = math.sqrt(sum(r**2 for r in rr))
    rrdir = [r / rrmag for r in rr]
    ro = [rr[0], rr[1], 0.0]
    romag = math.sqrt(ro[0]**2 + ro[1]**2)
    rodir = [ro[0]/romag, ro[1]/romag, 0.0] if romag > 1e-15 else [0,0,0]
    zzmag = abs(rr[2])
    zzdir = [0, 0, rr[2]/zzmag] if zzmag > 0 else [0, 0, 1]
    h = rtx[2]
    sd = SKIN_DEPTH
    alpha = complex(sd, -sd)
    H = complex(2*h, 0) + alpha
    rr3plusH = rr[2] + H
    rimag = cmath.sqrt(romag**2 + abs(rr3plusH)**2)
    romagOverRimag = romag / rimag
    zz3plusH = rr[2] + H
    zz3plusHOverRimag = zz3plusH / rimag
    ridir = [
        romagOverRimag * rodir[k] + zz3plusHOverRimag * zzdir[k]
        for k in range(3)
    ]
    scB = [[complex(0,0)]*3 for _ in range(3)]
    for i in range(3):
        txdir = [0.0, 0.0, 0.0]
        txdir[i] = 1.0
        mm = txdir[:]
        mmDotRrdir = sum(mm[k]*rrdir[k] for k in range(3))
        firstTermVec = [3 * mmDotRrdir * rrdir[k] for k in range(3)]
        r3 = rrmag**3
        firstTerm = [(firstTermVec[k] - mm[k]) / r3 for k in range(3)]
        mmDotRidir = sum(complex(mm[k]) * ridir[k] for k in range(3))
        ridirTermVec = [3 * mmDotRidir * ridir[k] for k in range(3)]
        ri3 = abs(rimag)**3
        secondTerm = [(ridirTermVec[k] - complex(mm[k])) / ri3 for k in range(3)]
        txdirDot = txdir[0]*1 + txdir[1]*1 + txdir[2]*(-1)
        mu_scale = MU0 / (4 * PI)
        B = [mu_scale * (complex(firstTerm[k]) + txdirDot * secondTerm[k]) for k in range(3)]
        for j in range(3):
            scB[j][i] = B[j]
    return scB


def build_field_matrix(type67_data):
    fm = [[complex(0,0)]*3 for _ in range(3)]
    col_order = ["X", "Z", "Y"]
    for col, coil in enumerate(col_order):
        d = type67_data[coil]
        for row in range(3):
            amp = d["amp"][row]
            phase_rad = d["phase_deg"][row] * PI / 180.0
            fm[row][col] = amp * cmath.exp(1j * phase_rad)
    return fm


def compute_txcal_pass(rrx, fieldMatrix, sscc_override=None, phase_override=None):
    scB = compute_scB(rrx)
    mag_factors = sscc_override if sscc_override else [1.0, 1.0, 1.0]
    phase_factors = phase_override if phase_override else [PI, PI, PI]
    txcal = [[complex(0,0)]*3 for _ in range(3)]
    for row in range(3):
        val = mag_factors[row] * cmath.exp(1j * (phase_factors[row] + HHPHASE))
        for col in range(3):
            txcal[row][col] = val
    txcalT = [[txcal[j][i] for j in range(3)] for i in range(3)]
    rotB = [[complex(0,0)]*3 for _ in range(3)]
    for i in range(3):
        for j in range(3):
            s = complex(0,0)
            for k in range(3):
                s += ROTM[i][k] * fieldMatrix[k][j]
            rotB[i][j] = s
    bb = [[rotB[i][j] * txcalT[i][j] for j in range(3)] for i in range(3)]
    scB_diag_abs = [abs(scB[i][i]) for i in range(3)]
    bb_norms = []
    for j in range(3):
        s = complex(0,0)
        for k in range(3):
            s += bb[k][j] * bb[k][j]
        bb_norms.append(math.sqrt(abs(s)))
    sscc = [scB_diag_abs[j] / bb_norms[j] if bb_norms[j] > 0 else 0 for j in range(3)]
    phases = [[cmath.phase(bb[i][j]) for j in range(3)] for i in range(3)]
    return scB, txcal, bb, sscc, phases


def run_calibration(rrx, fieldMatrix):
    scB, txcal, bb, sscc, phases = compute_txcal_pass(rrx, fieldMatrix)
    sscc_nums = [float(s) for s in sscc]
    phase_nums = [PI - phases[0][0], PI - phases[1][1], PI - phases[2][2]]
    done = False
    max_iter = 5
    it = 0
    while not done and it < max_iter:
        scB, txcal, bb, sscc_new, phases = compute_txcal_pass(
            rrx, fieldMatrix, sscc_nums, phase_nums)
        done = True
        for i in range(3):
            s1 = 1 if scB[i][i].real > 0 else (-1 if scB[i][i].real < 0 else 0)
            s2 = 1 if bb[i][i].real > 0 else (-1 if bb[i][i].real < 0 else 0)
            if s1 != s2 and s1 != 0 and s2 != 0:
                phase_nums[i] -= PI
                done = False
        it += 1
    scB, txcal, bb, sscc_final, phases = compute_txcal_pass(
        rrx, fieldMatrix, sscc_nums, phase_nums)
    return scB, txcal, bb, sscc_final, phases


# ============================================================
# TYPE 67 DATA
# ============================================================

MEASUREMENTS = [
    {
        "label": "(0,6,0) calibration",
        "pos": [0.0, 6.0, 0.0],
        "X": {"amp": [7.057867e-11, -6.499070e-11, -4.855507e-10],
              "phase_deg": [41.980018, -315.353319, -28.994531]},
        "Z": {"amp": [9.404663e-11, -9.527853e-10, 9.326572e-11],
              "phase_deg": [-4.321267, -351.717950, -35.993853]},
        "Y": {"amp": [-4.836414e-10, -5.146329e-11, 3.624247e-11],
              "phase_deg": [-352.773025, -302.861366, 26.781701]},
    },
    {
        "label": "(3,5,1) sample A",
        "pos": [3.0, 5.0, 1.0],
        "X": {"amp": [1.702612e-10, -6.895108e-10, -2.009284e-10],
              "phase_deg": [-8.295239, -23.422498, -24.481015]},
        "Z": {"amp": [2.088166e-10, -7.539872e-10, 6.734689e-10],
              "phase_deg": [-29.114418, -5.245614, -10.316563]},
        "Y": {"amp": [-5.189444e-10, -2.172770e-10, 1.348722e-10],
              "phase_deg": [-342.120568, -338.679409, 27.949576]},
    },
    {
        "label": "(3,5,1) sample B",
        "pos": [3.0, 5.0, 1.0],
        "X": {"amp": [1.712582e-10, -6.898374e-10, -2.008616e-10],
              "phase_deg": [12.536203, -2.819506, -3.903077]},
        "Z": {"amp": [2.068218e-10, -7.534061e-10, 6.746328e-10],
              "phase_deg": [-24.163431, -0.303646, -5.343527]},
        "Y": {"amp": [-5.190387e-10, -2.170823e-10, 1.348340e-10],
              "phase_deg": [-10.633461, -7.167239, -0.614816]},
    },
    {
        "label": "(2,8,1)",
        "pos": [2.0, 8.0, 1.0],
        "X": {"amp": [4.731928e-11, -1.427511e-10, -1.487961e-10],
              "phase_deg": [27.577112, -356.983148, -5.765223]},
        "Z": {"amp": [8.871085e-11, -3.375464e-10, 1.739395e-10],
              "phase_deg": [-13.800056, -358.649518, -7.292926]},
        "Y": {"amp": [-1.804984e-10, -7.249897e-11, 3.275204e-11],
              "phase_deg": [-353.281167, -343.738208, 21.257350]},
    },
    {
        "label": "(3,8,0.5) - suspect",
        "pos": [3.0, 8.0, 0.5],
        "X": {"amp": [6.921639e-11, -2.385012e-10, -3.948274e-10],
              "phase_deg": [86.658735, -315.454021, -329.927612]},
        "Z": {"amp": [5.300689e-11, -8.378493e-10, 2.907118e-10],
              "phase_deg": [-27.747359, -334.377217, 13.787595]},
        "Y": {"amp": [-4.469503e-10, -3.335467e-11, 3.233976e-11],
              "phase_deg": [-20.115338, -305.325910, 21.745988]},
    },
]


def main():
    # --- Calibrate at (0,6,0) ---
    cal = MEASUREMENTS[0]
    cal_pos = cal["pos"]
    fm_cal = build_field_matrix({"X": cal["X"], "Z": cal["Z"], "Y": cal["Y"]})
    scB_ref, txcal, bb_ref, sscc, phases = run_calibration(cal_pos, fm_cal)

    print("=" * 85)
    print("  CALIBRATION at (0,6,0)")
    print("=" * 85)
    print("  sscc:       [%.4f, %.4f, %.4f]" % (sscc[0], sscc[1], sscc[2]))
    print("  txcal mag:  [%.4f, %.4f, %.4f]" %
          (abs(txcal[0][0]), abs(txcal[1][0]), abs(txcal[2][0])))
    print("  txcal phase:[%.1f, %.1f, %.1f] deg" %
          (math.degrees(cmath.phase(txcal[0][0])),
           math.degrees(cmath.phase(txcal[1][0])),
           math.degrees(cmath.phase(txcal[2][0]))))
    print("  bb/scB diag: [%.3f, %.3f, %.3f]" %
          (abs(bb_ref[0][0])/abs(scB_ref[0][0]),
           abs(bb_ref[1][1])/abs(scB_ref[1][1]),
           abs(bb_ref[2][2])/abs(scB_ref[2][2])))

    txcalT = [[txcal[j][i] for j in range(3)] for i in range(3)]

    coil_labels = ["X-coil", "Z-coil", "Y-coil"]  # column order in fieldMatrix
    comp_labels = ["Bx", "By", "Bz"]

    # --- Process each measurement ---
    for meas in MEASUREMENTS:
        pos = meas["pos"]
        label = meas["label"]
        dist = math.sqrt(sum(p**2 for p in pos))
        rr_eff = math.sqrt(pos[0]**2 + pos[1]**2)

        fm = build_field_matrix({"X": meas["X"], "Z": meas["Z"], "Y": meas["Y"]})
        scB_pos = compute_scB(pos)

        # bb = rotm * fieldMatrix .* txcalT
        rotB = [[complex(0,0)]*3 for _ in range(3)]
        for i in range(3):
            for j in range(3):
                s = complex(0,0)
                for k in range(3):
                    s += ROTM[i][k] * fm[k][j]
                rotB[i][j] = s
        bb_pos = [[rotB[i][j] * txcalT[i][j] for j in range(3)] for i in range(3)]

        print("\n" + "=" * 85)
        print("  %s  (r=%.2fm, rr_eff=%.2fm)" % (label, dist, rr_eff))
        print("=" * 85)

        # --- Per-coil magnitudes ---
        print("\n  PER-COIL MAGNITUDES:")
        print("  %-8s %-14s %-14s %-14s %-10s" %
              ("Coil", "|type67_col|", "|bb_col|", "|scB_col|", "bb/scB"))
        print("  " + "-" * 60)
        for j in range(3):
            # |type67| column norm
            t67_norm = math.sqrt(sum(abs(fm[i][j])**2 for i in range(3)))
            # |bb| column norm
            bb_norm = math.sqrt(sum(abs(bb_pos[i][j])**2 for i in range(3)))
            # |scB| column norm
            scB_norm = math.sqrt(sum(abs(scB_pos[i][j])**2 for i in range(3)))
            ratio = bb_norm / scB_norm if scB_norm > 1e-20 else float('inf')
            good = " <<" if 0.8 < ratio < 1.2 else ""
            print("  %-8s %-14.4e %-14.4e %-14.4e %-10.3f%s" %
                  (coil_labels[j], t67_norm, bb_norm, scB_norm, ratio, good))

        # --- Component-by-component ---
        print("\n  COMPONENT DETAIL:")
        print("  %-8s %-6s %-14s %-14s %-10s %-6s" %
              ("Coil", "Comp", "|bb|", "|scB|", "Ratio", "Sign"))
        print("  " + "-" * 58)
        n_good = 0
        n_sig = 0
        for j in range(3):
            for i in range(3):
                bb_val = bb_pos[i][j]
                scB_val = scB_pos[i][j]
                ba, sa = abs(bb_val), abs(scB_val)
                if sa > 1e-18 and ba > 1e-18:
                    ratio = ba / sa
                    sign_ok = "ok" if bb_val.real * scB_val.real > 0 else "FLIP"
                    good = " <<" if 0.8 < ratio < 1.2 and sign_ok == "ok" else ""
                    n_sig += 1
                    if good:
                        n_good += 1
                else:
                    ratio = 0
                    sign_ok = "-"
                    good = " (noise)"
                cl = coil_labels[j] if i == 0 else ""
                if ratio > 0 and ratio < 100:
                    print("  %-8s %-6s %-14.4e %-14.4e %-10.3f %-6s%s" %
                          (cl, comp_labels[i], ba, sa, ratio, sign_ok, good))
                else:
                    print("  %-8s %-6s %-14.4e %-14.4e %-10s %-6s%s" %
                          (cl, comp_labels[i], ba, sa, "~0/~0", sign_ok, good))

        # --- Per-coil cos_sim ---
        print("\n  PER-COIL DIRECTION:")
        for j in range(3):
            bb_vec = np.array([bb_pos[i][j].real for i in range(3)])
            scB_vec = np.array([scB_pos[i][j].real for i in range(3)])
            bn, sn = np.linalg.norm(bb_vec), np.linalg.norm(scB_vec)
            if bn > 0 and sn > 0:
                cs = np.dot(bb_vec, scB_vec) / (bn * sn)
                mr = bn / sn
            else:
                cs, mr = 0, 0
            print("    %s: cos_sim=%+.4f  |bb|/|scB|=%.3f" % (coil_labels[j], cs, mr))

        print("\n  MATCH: %d/%d significant components within 20%%" % (n_good, n_sig))


if __name__ == "__main__":
    main()

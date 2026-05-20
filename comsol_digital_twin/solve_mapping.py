#!/usr/bin/env python3
"""
Solve for receiver axis mapping.

Receiver physical orientation:
  - Y coil points toward transmitter
  - Z coil points up
  - X coil points to the left

We solve for the exact transformation matrix at the on-axis point
(0, 6, 0) where the answer is unambiguous, then validate at other points.

Also directly solves M = measured × analytical^(-1) at each point
to see the full transformation without assumptions.
"""
import numpy as np
import math

MU0 = 4 * math.pi * 1e-7
COIL_AXIS = {"X": 0, "Z": 1, "Y": 2}
coils = ["X", "Z", "Y"]

def dipole_B(pos_m, coil):
    r_vec = np.array(pos_m)
    r = np.linalg.norm(r_vec)
    rhat = r_vec / r
    r3 = r**3
    m = np.zeros(3)
    m[COIL_AXIS[coil]] = 1.0
    return (MU0 / (4 * math.pi)) * (3 * np.dot(m, rhat) * rhat - m) / r3

measurements = [
    {
        "pos": [1.0, 4.0, 0.5],
        "label": "Point 1 (1, 4, 0.5)",
        "data": {
            "X": np.array([1.703e-10, -6.898e-10, -2.009e-10]),
            "Z": np.array([2.071e-10, -7.536e-10, 6.741e-10]),
            "Y": np.array([-5.186e-10, -2.173e-10, 1.353e-10]),
        }
    },
    {
        "pos": [3.0, 8.0, 0.5],
        "label": "Point 2 (3, 8, 0.5)",
        "data": {
            "X": np.array([6.889e-11, -2.384e-10, -3.948e-10]),
            "Z": np.array([5.343e-11, -8.378e-10, 2.905e-10]),
            "Y": np.array([-4.469e-10, 3.368e-11, 3.281e-11]),
        }
    },
    {
        "pos": [0.0, 6.0, 0.0],
        "label": "Point 3 (0, 6, 0) — ON Y-AXIS",
        "data": {
            "X": np.array([7.106e-11, -6.442e-11, -4.850e-10]),
            "Z": np.array([9.361e-11, -9.528e-10, 9.324e-11]),
            "Y": np.array([-4.829e-10, -5.166e-11, 3.583e-11]),
        }
    },
]

# ============================================================
# STEP 1: Solve M directly at each point (no rotation assumed)
# M maps: measured = M × B_analytical_global
# ============================================================
print("=" * 80)
print("  STEP 1: Solve M = measured × analytical^(-1) at each point")
print("  measured = M × B_global (unit dipole)")
print("=" * 80)

M_matrices = []

for mpt in measurements:
    pos = mpt["pos"]
    B_mat = np.column_stack([dipole_B(pos, c) for c in coils])
    m_mat = np.column_stack([mpt["data"][c] for c in coils])

    try:
        M = m_mat @ np.linalg.inv(B_mat)
    except np.linalg.LinAlgError:
        print(f"\n  {mpt['label']}: SINGULAR")
        continue

    M_matrices.append(M)

    print(f"\n  {mpt['label']}:")
    print(f"  M = measured × B_analytical^(-1):")
    for i in range(3):
        print(f"    [{M[i,0]:+.4f}, {M[i,1]:+.4f}, {M[i,2]:+.4f}]")

    # SVD analysis
    U, S, Vt = np.linalg.svd(M)
    print(f"  Singular values: {S[0]:.4f}, {S[1]:.4f}, {S[2]:.4f}")
    print(f"  det(M): {np.linalg.det(M):.4f}")

    # Verify
    print(f"  Verification (M × B vs measured):")
    max_err = 0
    for c in coils:
        B = dipole_B(pos, c)
        pred = M @ B
        meas = mpt["data"][c]
        for i in range(3):
            if abs(meas[i]) > 1e-20:
                err = abs(pred[i] - meas[i]) / abs(meas[i])
                max_err = max(max_err, err)
    print(f"  Max relative error: {max_err:.2e}")

# ============================================================
# STEP 2: Check if M is consistent across points
# If receiver orientation changes, M should change correspondingly
# But the permutation P (hardware axis labeling) should be constant
# ============================================================
print("\n" + "=" * 80)
print("  STEP 2: Check M consistency")
print("  If M1 predicts measurements at Point 2 and 3, receiver model is correct")
print("=" * 80)

if len(M_matrices) >= 3:
    M_ref = M_matrices[2]  # Use Point 3 (on-axis, cleanest)
    print(f"\n  Using Point 3 (on-axis) M as reference:")
    for i in range(3):
        print(f"    [{M_ref[i,0]:+.4f}, {M_ref[i,1]:+.4f}, {M_ref[i,2]:+.4f}]")

    for idx, mpt in enumerate(measurements):
        if idx == 2:
            continue
        pos = mpt["pos"]
        print(f"\n  Predicting {mpt['label']} using Point 3 M:")
        print(f"  {'Coil':<6} {'Comp':<6} {'Predicted':<16} {'Measured':<16} {'Ratio':<10}")
        print(f"  {'-'*54}")
        for c in coils:
            B = dipole_B(pos, c)
            pred = M_ref @ B
            meas = mpt["data"][c]
            for i, comp in enumerate(["Bx", "By", "Bz"]):
                ratio = pred[i] / meas[i] if abs(meas[i]) > 1e-20 else float('inf')
                print(f"  {c:<6} {comp:<6} {pred[i]:<16.6e} {meas[i]:<16.6e} {ratio:<10.3f}")

# ============================================================
# STEP 3: Interpret the on-axis M matrix
# At (0, 6, 0) the B matrix is diagonal, so M is directly readable
# ============================================================
print("\n" + "=" * 80)
print("  STEP 3: Interpret on-axis M matrix")
print("=" * 80)

if len(M_matrices) >= 3:
    M3 = M_matrices[2]
    print(f"\n  M at (0, 6, 0):")
    for i in range(3):
        print(f"    measured_B{['x','y','z'][i]} = "
              f"{M3[i,0]:+.4f}×Bx_global "
              f"{M3[i,1]:+.4f}×By_global "
              f"{M3[i,2]:+.4f}×Bz_global")

    print(f"\n  Dominant terms (receiver axis → global axis):")
    labels_g = ["Bx_global", "By_global", "Bz_global"]
    for i in range(3):
        j = np.argmax(np.abs(M3[i]))
        print(f"    measured_B{['x','y','z'][i]} ≈ {M3[i,j]:+.4f} × {labels_g[j]}")

    # Decompose into permutation × scale
    print(f"\n  Clean permutation (ignoring off-diagonal noise):")
    P_clean = np.zeros((3, 3))
    for i in range(3):
        j = np.argmax(np.abs(M3[i]))
        P_clean[i, j] = np.sign(M3[i, j])

    scales = []
    for i in range(3):
        j = np.argmax(np.abs(M3[i]))
        scales.append(abs(M3[i, j]))

    print(f"  P = ")
    for i in range(3):
        print(f"    [{P_clean[i,0]:+.0f}, {P_clean[i,1]:+.0f}, {P_clean[i,2]:+.0f}]")
    print(f"  Scale factors: {scales}")
    print(f"  Mean scale: {np.mean(scales):.4f}")

    # What this means physically
    print(f"\n  Physical interpretation:")
    axis_labels = {0: "X (horizontal)", 1: "Y (horizontal)", 2: "Z (up)"}
    meas_labels = {0: "receiver Bx (left)", 1: "receiver By (toward TX)", 2: "receiver Bz (up)"}
    for i in range(3):
        j = np.argmax(np.abs(M3[i]))
        sign = "+" if M3[i, j] > 0 else "-"
        print(f"    {meas_labels[i]} ← {sign}{axis_labels[j]}")

# ============================================================
# STEP 4: Use M3 to predict all points and compute overall error
# ============================================================
print("\n" + "=" * 80)
print("  STEP 4: Full prediction using on-axis M")
print("=" * 80)

if len(M_matrices) >= 3:
    total_points = 0
    good_points = 0
    for mpt in measurements:
        pos = mpt["pos"]
        print(f"\n  {mpt['label']}:")
        for c in coils:
            B = dipole_B(pos, c)
            pred = M_ref @ B
            meas = mpt["data"][c]
            pred_mag = np.linalg.norm(pred)
            meas_mag = np.linalg.norm(meas)
            mag_ratio = pred_mag / meas_mag if meas_mag > 0 else float('inf')
            # Direction similarity
            if pred_mag > 0 and meas_mag > 0:
                cos_sim = np.dot(pred, meas) / (pred_mag * meas_mag)
            else:
                cos_sim = 0
            total_points += 1
            if abs(cos_sim) > 0.9 and 0.5 < mag_ratio < 2.0:
                good_points += 1
            print(f"    {c}: |pred|/|meas| = {mag_ratio:.3f}, "
                  f"cos_sim = {cos_sim:.4f}, "
                  f"pred = ({pred[0]:+.3e}, {pred[1]:+.3e}, {pred[2]:+.3e}), "
                  f"meas = ({meas[0]:+.3e}, {meas[1]:+.3e}, {meas[2]:+.3e})")

    print(f"\n  Overall: {good_points}/{total_points} good matches "
          f"(|cos_sim| > 0.9 and 0.5 < mag_ratio < 2.0)")

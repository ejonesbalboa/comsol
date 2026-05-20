#!/usr/bin/env python3
"""
Combine dumpster grids with mesh-artifact cancellation:
  ΔB_d1 = B_d1_ibc - B_d1_ref  (same mesh → artifacts cancel exactly)
  ΔB_d2 = B_d2_ibc - B_d2_ref
  B_total = B_free + ΔB_d1 + ΔB_d2

Usage: python3.11 combine_grids.py
"""
import os, math, cmath

WORK_DIR = os.path.expanduser("~/coil_sim")
COILS = ["x", "z", "y"]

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
    rows = []
    header = []
    with open(fp) as f:
        for line in f:
            if line.startswith('%'):
                header.append(line)
                continue
            p = line.split()
            if len(p) < 6: continue
            try: x, y, z = float(p[0]), float(p[1]), float(p[2])
            except: continue
            bx = parse_complex_comsol(p[3])
            by = parse_complex_comsol(p[4])
            bz = parse_complex_comsol(p[5])
            rows.append((x, y, z, bx, by, bz))
    return header, rows

for coil in COILS:
    free_f  = os.path.join(WORK_DIR, "grid_%s.txt" % coil)
    d1_ibc  = os.path.join(WORK_DIR, "grid_%s_d1_ibc.txt" % coil)
    d1_ref  = os.path.join(WORK_DIR, "grid_%s_d1_ref.txt" % coil)
    d2_ibc  = os.path.join(WORK_DIR, "grid_%s_d2_ibc.txt" % coil)
    d2_ref  = os.path.join(WORK_DIR, "grid_%s_d2_ref.txt" % coil)
    out_f   = os.path.join(WORK_DIR, "grid_%s_dump.txt" % coil)

    for f in [free_f, d1_ibc, d1_ref, d2_ibc, d2_ref]:
        if not os.path.exists(f):
            print("MISSING: %s" % f)
            exit(1)

    print("Combining %s-coil..." % coil.upper())
    hdr, free   = load_grid(free_f)
    _,   d1i    = load_grid(d1_ibc)
    _,   d1r    = load_grid(d1_ref)
    _,   d2i    = load_grid(d2_ibc)
    _,   d2r    = load_grid(d2_ref)

    print("  Points: free=%d, d1_ibc=%d, d1_ref=%d, d2_ibc=%d, d2_ref=%d" %
          (len(free), len(d1i), len(d1r), len(d2i), len(d2r)))

    # d1_ibc and d1_ref must match (same mesh)
    # d2_ibc and d2_ref must match (same mesh)
    # free grid must also match
    if len(d1i) != len(d1r) or len(d2i) != len(d2r):
        print("  ERROR: IBC/ref grid sizes differ!")
        continue
    if len(free) != len(d1i) or len(free) != len(d2i):
        print("  ERROR: free-space grid size differs from dumpster grids!")
        continue

    with open(out_f, 'w') as f:
        for h in hdr:
            f.write(h)

        n_nonzero_pert = 0
        max_pert = 0
        for i in range(len(free)):
            x, y, z = free[i][0], free[i][1], free[i][2]

            # ΔB = (B_ibc - B_ref) for each dumpster — mesh artifacts cancel
            db_d1 = [d1i[i][3+j] - d1r[i][3+j] for j in range(3)]
            db_d2 = [d2i[i][3+j] - d2r[i][3+j] for j in range(3)]

            # B_total = B_free + ΔB_d1 + ΔB_d2
            bt = [free[i][3+j] + db_d1[j] + db_d2[j] for j in range(3)]

            vals = [bt[0].real, bt[1].real, bt[2].real,
                    bt[0].imag, bt[1].imag, bt[2].imag]

            for j in range(3):
                p = abs(db_d1[j]) + abs(db_d2[j])
                if p > 0:
                    n_nonzero_pert += 1
                    max_pert = max(max_pert, p)

            f.write("%-22s%-25s%-25s%-25.15e%-25.15e%-25.15e%-25.15e%-25.15e%-25.15e\n" %
                    (x, y, z, vals[0], vals[1], vals[2], vals[3], vals[4], vals[5]))

    print("  Non-zero perturbations: %d, max: %.3e → %s" % (n_nonzero_pert, max_pert, out_f))

print("\nDone. Run: python3.11 validate_dumpsters.py")

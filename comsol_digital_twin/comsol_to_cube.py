#!/usr/bin/env python3
"""
Convert COMSOL grid data to positioning cube xlsx format.

Reads COMSOL Grid3D exports, divides by moment, computes amplitude+phase,
writes xlsx matching the format used by the positioning system.

Output format per row: x, y, z, coil, xAmp, yAmp, zAmp, xPhase, yPhase, zPhase
  - coil: 1 (X-coil/1022.1), 2 (Z-coil/1022.2), 4 (Y-coil/1022.4)
  - Amplitudes: |B| in T/Am^2 (always positive)
  - Phases: angle(B) in degrees

Grid positions are specified below. Edit POSITIONS to match your needs.

Run on Earth: python3.11 comsol_to_cube.py
"""
import numpy as np, cmath, math, os
from openpyxl import Workbook

WD = os.path.expanduser("~/coil_sim")
GF = {c: os.path.join(WD, "grid_%s_dump.txt" % c.lower()) for c in ["X","Z","Y"]}
MOM = {"X": 10*15*math.pi*.163**2, "Z": 10*15*math.pi*.1575**2, "Y": 6*15*math.pi*.1685**2}
# coil label -> file column number matching positioning system
COIL_NUM = {"X": 1, "Z": 2, "Y": 4}

# Positions to export (x, y, z in meters)
# 0.5m spacing matching COMSOL grid points exactly
X_VALS = [x * 0.5 for x in range(-18, 19)]    # -9 to 9, step 0.5m (37 values)
Y_VALS = [y * 0.5 for y in range(0, 17)]      # 0 to 8, step 0.5m (17 values)
Z_VALS = [0, 0.5, 1.0, 1.5, 2.0]             # 5 layers
# TX at origin
TX_X = 0.0
MIN_DIST = 0.5
POSITIONS = [(x, y, z) for x in X_VALS for y in Y_VALS for z in Z_VALS
             if MIN_DIST < math.sqrt((x-TX_X)**2 + y**2 + z**2)]

OUTPUT = os.path.join(WD, "comsol_cube_dumpsters.xlsx")

def parse_complex_comsol(s):
    s = s.strip()
    if s in ("NaN","nan"): return complex(float('nan'), 0)
    if s.endswith('i') or s.endswith('j'):
        s = s[:-1]
        t = s.replace('E-','E~').replace('e-','e~').replace('E+','E^').replace('e+','e^')
        lp, lm = t.rfind('+'), t.rfind('-')
        sp = max(lp, lm)
        if sp <= 0:
            imag_str = s.replace('E~','E-').replace('e~','e-').replace('E^','E+').replace('e^','e+')
            return complex(0, float(imag_str))
        return complex(float(s[:sp]), float(s[sp:]))
    return complex(float(s), 0)

def load_grid(fp):
    coords = []; fields = []
    with open(fp) as f:
        for l in f:
            l = l.strip()
            if not l or l[0] == '%': continue
            p = l.split()
            if len(p) < 6: continue
            try: x, y, z = float(p[0]), float(p[1]), float(p[2])
            except: continue
            bx = parse_complex_comsol(p[3])
            by = parse_complex_comsol(p[4])
            bz = parse_complex_comsol(p[5])
            # If separate imag columns exist (combined grid format), add them
            if len(p) >= 9 and bx.imag == 0 and by.imag == 0 and bz.imag == 0:
                try:
                    bx = complex(bx.real, float(p[6]))
                    by = complex(by.real, float(p[7]))
                    bz = complex(bz.real, float(p[8]))
                except:
                    pass
            if not math.isnan(bx.real):
                coords.append([x, y, z])
                fields.append([bx, by, bz])
    return np.array(coords), fields

def find_nearest(coords, fields, x_mm, y_mm, z_mm):
    d = np.sqrt((coords[:,0]-x_mm)**2 + (coords[:,1]-y_mm)**2 + (coords[:,2]-z_mm)**2)
    idx = np.argmin(d)
    return fields[idx], d[idx]

print("Loading COMSOL grids...")
grids = {}
for coil, fp in GF.items():
    if os.path.exists(fp):
        coords, fields = load_grid(fp)
        grids[coil] = (coords, fields)
        print("  %s: %d points" % (coil, len(coords)))

print("Generating cube for %d positions..." % len(POSITIONS))

wb = Workbook()
ws = wb.active
ws.append(["//x", "y", "z", "coil", "xAmp", "yAmp", "zAmp", "xPhase", "yPhase", "zPhase"])

n_written = 0
for x, y, z in sorted(POSITIONS):
    x_mm, y_mm, z_mm = x*1000, y*1000, z*1000

    for coil in ["X", "Z", "Y"]:
        coords, fields = grids[coil]
        B_complex, dist = find_nearest(coords, fields, x_mm, y_mm, z_mm)

        if dist > 300:  # more than 300mm from nearest grid point
            print("  WARNING: (%s,%s,%s) %s-coil nearest %.0fmm away" % (x,y,z,coil,dist))

        # Divide by moment -> unit dipole
        B_unit = [B_complex[i] / MOM[coil] for i in range(3)]

        # Amplitude and phase
        amps = [abs(b) for b in B_unit]
        phases = [math.degrees(cmath.phase(b)) for b in B_unit]

        # Wrap phases to [0, 360)
        phases = [p % 360 for p in phases]

        ws.append([x, y, z, COIL_NUM[coil],
                   amps[0], amps[1], amps[2],
                   phases[0], phases[1], phases[2]])
        n_written += 1

wb.save(OUTPUT)
print("Wrote %d rows (%d positions x 3 coils) to %s" % (n_written, len(POSITIONS), OUTPUT))

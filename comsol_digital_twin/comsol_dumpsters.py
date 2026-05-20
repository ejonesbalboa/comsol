#!/usr/bin/env python3
"""
COMSOL 3-axis TX + two dumpsters via superposition.
For each dumpster, solves WITH and WITHOUT IBC on identical geometry/mesh.
Mesh artifacts cancel exactly in the perturbation ΔB = B_ibc - B_noIBC.

Output files per dumpster per coil:
  grid_{coil}_{d}_ibc.txt  — with eddy currents
  grid_{coil}_{d}_ref.txt  — same mesh, no eddy currents (reference)

Combine: B_total = B_free + (B_d1_ibc - B_d1_ref) + (B_d2_ibc - B_d2_ref)

Usage: python3.11 comsol_dumpsters.py
"""
import mph, os, time, subprocess, math

WIRE_DIAMETER_MM = 1.75
COIL_WALL_MM     = 25.0
CURRENT_A        = 15.0
FREQUENCY_HZ     = 20000.0
CUBE_HALF_MM     = 50000.0
FIELD_RES_MM     = 5000.0
COIL_RES_MM      = 25.0

STEEL_SIGMA = 2e6
STEEL_MUR   = 200
DUMP_L, DUMP_W, DUMP_H = 1880.0, 990.0, 1120.0
DUMP_GAP  = 1000.0
DUMP_DIST = 5000.0
d_y_min   = DUMP_DIST - DUMP_W / 2
d1_x_min  = DUMP_GAP / 2                        # D1: x=[0.50, 2.38]
d2_x_min  = DUMP_GAP / 2 + DUMP_L + DUMP_GAP    # D2: x=[3.38, 5.26]

DUMPSTERS = [
    {"tag": "d1", "x_min": d1_x_min, "label": "D1 x=[%.2f,%.2f]" % (d1_x_min/1000, (d1_x_min+DUMP_L)/1000)},
    {"tag": "d2", "x_min": d2_x_min, "label": "D2 x=[%.2f,%.2f]" % (d2_x_min/1000, (d2_x_min+DUMP_L)/1000)},
]

COILS = [
    {"name": "X", "N": 10, "R_mean": 163.0, "axis": "x"},
    {"name": "Z", "N": 10, "R_mean": 157.5, "axis": "y"},
    {"name": "Y", "N":  6, "R_mean": 168.5, "axis": "z"},
]

WORK_DIR = os.path.expanduser("~/coil_sim")
os.makedirs(WORK_DIR, exist_ok=True)
J_MAG = CURRENT_A / ((COIL_WALL_MM / 1000.0) * (WIRE_DIAMETER_MM / 1000.0))

for c in COILS:
    c["coil_h"] = c["N"] * WIRE_DIAMETER_MM
    c["r_inner"] = c["R_mean"] - COIL_WALL_MM / 2
    c["r_outer"] = c["R_mean"] + COIL_WALL_MM / 2

grid_x = "range(-9000, 500, 9000)"
grid_y = "range(-9000, 500, 13000)"
grid_z = "range(0, 500, 2000)"

print("=== TX 3-Coil + Dumpsters (paired IBC/ref solves) ===")
for d in DUMPSTERS:
    print("  %s, y=[%.2f,%.2f]m" % (d["label"], d_y_min/1000, (d_y_min+DUMP_W)/1000))

port = 2036
os.system("kill $(lsof -t -i:%d) 2>/dev/null" % port)
time.sleep(2)
subprocess.Popen([
    '/usr/local/comsol62/multiphysics/bin/comsol',
    'mphserver', '-silent', '-np', '10',
    '-port', str(port), '-Xmx20g'
], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
print("Waiting 30s for server...")
time.sleep(30)
client = mph.Client(port=port)
print("COMSOL %s ready\n" % client.version)

results = {}

for d in DUMPSTERS:
    dtag = d["tag"]
    print("========== %s ==========" % d["label"])

    for c in COILS:
        name = c["name"]
        axis = c["axis"]

        # Two solves per coil: with IBC and without (same geometry/mesh)
        for ibc_mode in ["ibc", "ref"]:
            suffix = "%s_%s" % (dtag, ibc_mode)
            output_txt = os.path.join(WORK_DIR, "grid_%s_%s.txt" % (name.lower(), suffix))

            print("\n  --- %s-coil %s ---" % (name, ibc_mode.upper()))
            model = client.create("Coil_%s_%s" % (name, suffix))
            java = model.java

            java.param().set("J_mag", "%s[A/m^2]" % J_MAG)
            java.param().set("R_inner", "%s[mm]" % c["r_inner"])
            java.param().set("R_outer", "%s[mm]" % c["r_outer"])
            java.param().set("coil_h", "%s[mm]" % c["coil_h"])

            java.component().create("comp1", True)
            geom = java.component("comp1").geom().create("geom1", 3)
            geom.lengthUnit("mm")

            # Air domain
            geom.create("blk1", "Block")
            geom.feature("blk1").set("size", [
                str(2*CUBE_HALF_MM), str(2*CUBE_HALF_MM), str(2*CUBE_HALF_MM)])
            geom.feature("blk1").set("pos", [
                str(-CUBE_HALF_MM), str(-CUBE_HALF_MM), str(-CUBE_HALF_MM)])

            # Coil FIRST (consistent domain numbering)
            if axis == "x":
                pos = ["-coil_h/2", "0", "0"]; av = ["1", "0", "0"]
            elif axis == "y":
                pos = ["0", "-coil_h/2", "0"]; av = ["0", "1", "0"]
            elif axis == "z":
                pos = ["0", "0", "-coil_h/2"]; av = ["0", "0", "1"]

            geom.create("cyl_o", "Cylinder")
            geom.feature("cyl_o").set("r", "R_outer")
            geom.feature("cyl_o").set("h", "coil_h")
            geom.feature("cyl_o").set("pos", pos)
            geom.feature("cyl_o").set("axis", av)
            geom.create("cyl_i", "Cylinder")
            geom.feature("cyl_i").set("r", "R_inner")
            geom.feature("cyl_i").set("h", "coil_h")
            geom.feature("cyl_i").set("pos", pos)
            geom.feature("cyl_i").set("axis", av)
            geom.create("dif1", "Difference")
            geom.feature("dif1").selection("input").set("cyl_o")
            geom.feature("dif1").selection("input2").set("cyl_i")

            # Dumpster block
            geom.create("dump", "Block")
            geom.feature("dump").set("size", [str(DUMP_L), str(DUMP_W), str(DUMP_H)])
            geom.feature("dump").set("pos", [str(d["x_min"]), str(d_y_min), "0"])

            geom.run()
            nd = java.geom("geom1").getNDomains()

            # Auto-detect coil domain
            coil_sel = java.component("comp1").selection().create("coil_sel", "Box")
            coil_sel.set("entitydim", "3")
            coil_sel.set("xmin", "-200"); coil_sel.set("xmax", "200")
            coil_sel.set("ymin", "-200"); coil_sel.set("ymax", "200")
            coil_sel.set("zmin", "-200"); coil_sel.set("zmax", "200")
            coil_sel.set("condition", "inside")
            coil_dom = int(list(coil_sel.entities(3))[0])

            # Material (air on all domains)
            mat = java.component("comp1").material().create("mat1", "Common")
            mat.propertyGroup("def").set("relpermeability",
                ["1","0","0","0","1","0","0","0","1"])
            mat.propertyGroup("def").set("relpermittivity",
                ["1","0","0","0","1","0","0","0","1"])
            mat.propertyGroup("def").set("electricconductivity",
                ["0","0","0","0","0","0","0","0","0"])
            mat.selection().all()

            # Physics
            java.component("comp1").physics().create("mf", "InductionCurrents", "geom1")
            ecd = java.component("comp1").physics("mf").create("ecd1", "ExternalCurrentDensity", 3)
            ecd.selection().set([coil_dom])

            if axis == "x":
                ecd.set("Je", ["0",
                    "-J_mag * z / sqrt(y^2 + z^2 + 1e-15)",
                    " J_mag * y / sqrt(y^2 + z^2 + 1e-15)"])
            elif axis == "y":
                ecd.set("Je", [
                    " J_mag * z / sqrt(x^2 + z^2 + 1e-15)", "0",
                    "-J_mag * x / sqrt(x^2 + z^2 + 1e-15)"])
            elif axis == "z":
                ecd.set("Je", [
                    "-J_mag * y / sqrt(x^2 + y^2 + 1e-15)",
                    " J_mag * x / sqrt(x^2 + y^2 + 1e-15)", "0"])

            # TBC (Transition Boundary Condition) for "ibc" mode
            # TBC works on INTERIOR boundaries (unlike Impedance which needs exterior)
            if ibc_mode == "ibc":
                try:
                    sel = java.component("comp1").selection().create("dump_bnd", "Box")
                    sel.set("entitydim", "2")
                    sel.set("xmin", str(d["x_min"] - 10))
                    sel.set("xmax", str(d["x_min"] + DUMP_L + 10))
                    sel.set("ymin", str(d_y_min - 10))
                    sel.set("ymax", str(d_y_min + DUMP_W + 10))
                    sel.set("zmin", "-10")
                    sel.set("zmax", str(DUMP_H + 10))
                    sel.set("condition", "inside")
                    dump_bnds = [int(b) for b in sel.entities(2)]
                    tbc = java.component("comp1").physics("mf").create("tbc1", "TransitionBoundaryCondition", 2)
                    tbc.selection().set(dump_bnds)
                    tbc.set("d", "3[mm]")  # steel wall thickness
                    tbc.set("sigmabnd_mat", "userdef")
                    tbc.set("sigmabnd", str(STEEL_SIGMA))
                    tbc.set("murbnd_mat", "userdef")
                    tbc.set("murbnd", str(STEEL_MUR))
                    tbc.set("epsilonrbnd_mat", "userdef")
                    tbc.set("epsilonrbnd", "1")
                    print("    Coil=dom%d, TBC on %d boundaries (d=3mm)" % (coil_dom, len(dump_bnds)))
                except Exception as e:
                    print("    TBC failed: %s" % str(e)[:100])
                except Exception as e:
                    print("    IBC failed: %s" % str(e)[:100])
            else:
                print("    Coil=dom%d, no IBC (reference)" % coil_dom)

            # Mesh
            mesh = java.component("comp1").mesh().create("mesh1")
            mesh.create("s1", "Size")
            mesh.feature("s1").set("custom", "on")
            mesh.feature("s1").set("hmax", "%s[mm]" % FIELD_RES_MM)
            mesh.feature("s1").set("hmaxactive", True)
            mesh.feature("s1").set("hgrad", "1.5")
            mesh.feature("s1").set("hgradactive", True)
            mesh.create("s2", "Size")
            mesh.feature("s2").selection().geom("geom1", 3)
            mesh.feature("s2").selection().set([coil_dom])
            mesh.feature("s2").set("custom", "on")
            mesh.feature("s2").set("hmax", "%s[mm]" % COIL_RES_MM)
            mesh.feature("s2").set("hmaxactive", True)
            mesh.create("ft1", "FreeTet")
            mesh.run()

            # Solve
            java.study().create("std1")
            java.study("std1").create("freq", "Frequency")
            java.study("std1").feature("freq").set("plist", str(FREQUENCY_HZ))
            t0 = time.time()
            java.study("std1").run()
            t_solve = time.time() - t0
            print("    Solved in %.1fs" % t_solve)

            # Export
            ge = java.result().export().create("grid1", "Data")
            ge.set("data", "dset1")
            ge.setIndex("expr", "mf.Bx", 0); ge.setIndex("unit", "T", 0)
            ge.setIndex("expr", "mf.By", 1); ge.setIndex("unit", "T", 1)
            ge.setIndex("expr", "mf.Bz", 2); ge.setIndex("unit", "T", 2)
            ge.setIndex("expr", "imag(mf.Bx)", 3); ge.setIndex("unit", "T", 3)
            ge.setIndex("expr", "imag(mf.By)", 4); ge.setIndex("unit", "T", 4)
            ge.setIndex("expr", "imag(mf.Bz)", 5); ge.setIndex("unit", "T", 5)
            ge.set("location", "grid")
            ge.set("gridx3", grid_x)
            ge.set("gridy3", grid_y)
            ge.set("gridz3", grid_z)
            ge.set("filename", output_txt)
            ge.run()
            print("    Exported: %s" % output_txt)

            results["%s_%s" % (name, suffix)] = t_solve
            client.remove(model)

print("\n" + "=" * 60)
print("  COMPLETE — 12 solves (2 dumpsters × 3 coils × IBC/ref)")
print("=" * 60)
for k, t in results.items():
    print("  %s: %.1fs" % (k, t))
print("\nNext: python3.11 combine_grids.py")

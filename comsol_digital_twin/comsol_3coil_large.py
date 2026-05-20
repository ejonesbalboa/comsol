#!/usr/bin/env python3
"""
COMSOL 3-axis TX coil — 100m cube, graduated mesh.
Grid export: +-10m in x/y (0.5m step), z = 0,0.5,1,1.5,2m.
41 x 41 x 5 = 8405 points per coil.

Usage: python3.11 comsol_3coil_large.py
"""
import mph, os, time, subprocess, math

WIRE_DIAMETER_MM = 1.75
COIL_WALL_MM     = 25.0
CURRENT_A        = 15.0
FREQUENCY_HZ     = 20000.0
CUBE_HALF_MM     = 50000.0
FIELD_RES_MM     = 5000.0
COIL_RES_MM      = 25.0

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

# Grid: x=+-9m, y=-9m to 13m (matches dumpster grid), z=0-2m
grid_x = "range(-9000, 500, 9000)"    # 37 points
grid_y = "range(-9000, 500, 13000)"   # 45 points
grid_z = "range(0, 500, 2000)"        # 5 points
n_total = 37 * 45 * 5

print("=== TX 3-Coil — 100m cube ===")
print("J = %.1f A/m^2, f = %.0f Hz" % (J_MAG, FREQUENCY_HZ))
print("Grid: %d points per coil" % n_total)
print("  x: -9 to 9m, step 0.5m")
print("  y: -9 to 13m, step 0.5m")
print("  z: 0, 0.5, 1.0, 1.5, 2.0m")

print("\nStarting COMSOL...")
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
print("COMSOL %s ready" % client.version)

results = {}

for c in COILS:
    name = c["name"]
    axis = c["axis"]
    output_vtu = os.path.join(WORK_DIR, "results_%s.vtu" % name.lower())
    output_txt = os.path.join(WORK_DIR, "grid_%s.txt" % name.lower())

    print("\n--- %s-coil (axis=%s) ---" % (name, axis.upper()))
    model = client.create("Coil_%s" % name)
    java = model.java

    java.param().set("J_mag", "%s[A/m^2]" % J_MAG)
    java.param().set("R_inner", "%s[mm]" % c["r_inner"])
    java.param().set("R_outer", "%s[mm]" % c["r_outer"])
    java.param().set("coil_h", "%s[mm]" % c["coil_h"])

    java.component().create("comp1", True)
    geom = java.component("comp1").geom().create("geom1", 3)
    geom.lengthUnit("mm")

    geom.create("blk1", "Block")
    geom.feature("blk1").set("size", [
        str(2*CUBE_HALF_MM), str(2*CUBE_HALF_MM), str(2*CUBE_HALF_MM)])
    geom.feature("blk1").set("pos", [
        str(-CUBE_HALF_MM), str(-CUBE_HALF_MM), str(-CUBE_HALF_MM)])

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
    geom.run()
    print("  Geometry: %d domains" % java.geom("geom1").getNDomains())

    mat = java.component("comp1").material().create("mat1", "Common")
    mat.propertyGroup("def").set("relpermeability",
        ["1","0","0","0","1","0","0","0","1"])
    mat.propertyGroup("def").set("relpermittivity",
        ["1","0","0","0","1","0","0","0","1"])
    mat.propertyGroup("def").set("electricconductivity",
        ["0","0","0","0","0","0","0","0","0"])
    mat.selection().all()

    java.component("comp1").physics().create("mf", "InductionCurrents", "geom1")
    ecd = java.component("comp1").physics("mf").create("ecd1", "ExternalCurrentDensity", 3)
    ecd.selection().set([2])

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

    print("  Meshing...")
    t0 = time.time()
    mesh = java.component("comp1").mesh().create("mesh1")
    mesh.create("s1", "Size")
    mesh.feature("s1").set("custom", "on")
    mesh.feature("s1").set("hmax", "%s[mm]" % FIELD_RES_MM)
    mesh.feature("s1").set("hmaxactive", True)
    mesh.feature("s1").set("hgrad", "1.5")
    mesh.feature("s1").set("hgradactive", True)
    mesh.create("s2", "Size")
    mesh.feature("s2").selection().geom("geom1", 3)
    mesh.feature("s2").selection().set([2])
    mesh.feature("s2").set("custom", "on")
    mesh.feature("s2").set("hmax", "%s[mm]" % COIL_RES_MM)
    mesh.feature("s2").set("hmaxactive", True)
    mesh.create("ft1", "FreeTet")
    mesh.run()
    print("  Meshed in %.1fs" % (time.time()-t0))

    print("  Solving...")
    java.study().create("std1")
    java.study("std1").create("freq", "Frequency")
    java.study("std1").feature("freq").set("plist", str(FREQUENCY_HZ))
    t0 = time.time()
    java.study("std1").run()
    t_solve = time.time() - t0
    print("  Solved in %.1fs" % t_solve)

    vtu_export = java.result().export().create("vtu1", "Data")
    vtu_export.set("data", "dset1")
    vtu_export.setIndex("expr", "mf.Bx", 0)
    vtu_export.setIndex("unit", "T", 0)
    vtu_export.setIndex("expr", "mf.By", 1)
    vtu_export.setIndex("unit", "T", 1)
    vtu_export.setIndex("expr", "mf.Bz", 2)
    vtu_export.setIndex("unit", "T", 2)
    vtu_export.set("filename", output_vtu)
    vtu_export.run()

    print("  Exporting grid (%d points)..." % n_total)
    t0 = time.time()
    grid_export = java.result().export().create("grid1", "Data")
    grid_export.set("data", "dset1")
    grid_export.setIndex("expr", "mf.Bx", 0)
    grid_export.setIndex("unit", "T", 0)
    grid_export.setIndex("expr", "mf.By", 1)
    grid_export.setIndex("unit", "T", 1)
    grid_export.setIndex("expr", "mf.Bz", 2)
    grid_export.setIndex("unit", "T", 2)
    grid_export.setIndex("expr", "imag(mf.Bx)", 3)
    grid_export.setIndex("unit", "T", 3)
    grid_export.setIndex("expr", "imag(mf.By)", 4)
    grid_export.setIndex("unit", "T", 4)
    grid_export.setIndex("expr", "imag(mf.Bz)", 5)
    grid_export.setIndex("unit", "T", 5)
    grid_export.set("location", "grid")
    grid_export.set("gridx3", grid_x)
    grid_export.set("gridy3", grid_y)
    grid_export.set("gridz3", grid_z)
    grid_export.set("filename", output_txt)
    grid_export.run()
    print("  Grid exported in %.1fs" % (time.time()-t0))

    results[name] = {"grid": output_txt, "time": t_solve}
    client.remove(model)

print("\n" + "=" * 55)
print("  COMPLETE")
print("=" * 55)
for name, r in results.items():
    print("  %s: %s (%.1fs)" % (name, r["grid"], r["time"]))
print("\n  python3.11 comsol_to_cube.py")

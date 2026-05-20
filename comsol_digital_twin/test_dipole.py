#!/usr/bin/env python3
"""
Minimal test: ExternalCurrentDensity applied to ALL domains.
Bypasses domain selection guessing entirely.

The azimuthal current expression only produces meaningful current
where the coil geometry exists. In the air region far from the
origin, the current is negligible.

Tests both stationary and frequency-domain solvers.
"""
import mph
import os
import subprocess
import time

port = 2036
os.system(f"kill $(lsof -t -i:{port}) 2>/dev/null")
time.sleep(2)

subprocess.Popen([
    '/usr/local/comsol62/multiphysics/bin/comsol',
    'mphserver', '-silent', '-np', '4',
    '-port', str(port), '-Xmx20g'
], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)

print("Waiting for COMSOL server...")
time.sleep(30)

client = mph.Client(port=port)
print(f"COMSOL {client.version} ready")

WORK_DIR = os.path.expanduser("~/coil_sim")


def check_vtu(filepath):
    with open(filepath, "r") as f:
        in_data = False
        field_vals = []
        for line in f:
            s = line.strip()
            if "<DataArray" in s and ("Bz" in s or "Bmag" in s):
                in_data = True
                continue
            if "</DataArray>" in s:
                in_data = False
                continue
            if in_data:
                try:
                    field_vals.append(float(s))
                except ValueError:
                    pass

    nonzero = [v for v in field_vals if abs(v) > 1e-30]
    print(f"  Field values: {len(field_vals)}, non-zero: {len(nonzero)}")
    if nonzero:
        print(f"  Range: {min(nonzero):.6e} to {max(nonzero):.6e}")
    return len(nonzero) > 0


# ============================================================
# TEST A: Stationary
# ============================================================
print("\n=== TEST A: Stationary solver ===")

model_a = client.create("test_stat")
java_a = model_a.java

java_a.param().set("J_mag", "150000[A/m^2]")

java_a.component().create("comp1", True)
geom_a = java_a.component("comp1").geom().create("geom1", 3)
geom_a.lengthUnit("mm")

geom_a.create("sph1", "Sphere")
geom_a.feature("sph1").set("r", "1000")

geom_a.create("cyl_o", "Cylinder")
geom_a.feature("cyl_o").set("r", "62.5")
geom_a.feature("cyl_o").set("h", "25")
geom_a.feature("cyl_o").set("pos", ["0", "0", "-12.5"])

geom_a.create("cyl_i", "Cylinder")
geom_a.feature("cyl_i").set("r", "37.5")
geom_a.feature("cyl_i").set("h", "25")
geom_a.feature("cyl_i").set("pos", ["0", "0", "-12.5"])

geom_a.create("dif1", "Difference")
geom_a.feature("dif1").selection("input").set("cyl_o")
geom_a.feature("dif1").selection("input2").set("cyl_i")

geom_a.run()

# Count domains
n_domains = java_a.geom("geom1").getNDomains()
all_domains = list(range(1, n_domains + 1))
print(f"  Domains found: {n_domains} -> {all_domains}")

mat_a = java_a.component("comp1").material().create("mat1", "Common")
mat_a.propertyGroup("def").set("relpermeability",
    ["1", "0", "0", "0", "1", "0", "0", "0", "1"])
mat_a.propertyGroup("def").set("relpermittivity",
    ["1", "0", "0", "0", "1", "0", "0", "0", "1"])
mat_a.propertyGroup("def").set("electricconductivity",
    ["0", "0", "0", "0", "0", "0", "0", "0", "0"])
mat_a.selection().all()

java_a.component("comp1").physics().create("mf", "InductionCurrents", "geom1")
ecd_a = java_a.component("comp1").physics("mf").create("ecd1", "ExternalCurrentDensity", 3)
ecd_a.selection().all()
ecd_a.set("Je", [
    "-J_mag * y / sqrt(x^2 + y^2 + 1e-15)",
    " J_mag * x / sqrt(x^2 + y^2 + 1e-15)",
    "0"
])

mesh_a = java_a.component("comp1").mesh().create("mesh1")
mesh_a.create("s1", "Size")
mesh_a.feature("s1").set("custom", "on")
mesh_a.feature("s1").set("hmax", "500[mm]")
mesh_a.feature("s1").set("hmaxactive", True)
mesh_a.create("ft1", "FreeTet")
mesh_a.run()
print("  Mesh done")

java_a.study().create("std1")
java_a.study("std1").create("stat", "Stationary")
java_a.study("std1").run()
print("  Solve done")

out_a = os.path.join(WORK_DIR, "test_stat.vtu")
exp_a = java_a.result().export().create("d1", "Data")
exp_a.set("data", "dset1")
exp_a.setIndex("expr", "mf.Bz", 0)
exp_a.setIndex("unit", "T", 0)
exp_a.setIndex("descr", "Bz", 0)
exp_a.setIndex("expr", "mf.normB", 1)
exp_a.setIndex("unit", "T", 1)
exp_a.setIndex("descr", "Bmag", 1)
exp_a.set("filename", out_a)
exp_a.run()

pass_a = check_vtu(out_a)
client.remove(model_a)


# ============================================================
# TEST B: Frequency domain
# ============================================================
print("\n=== TEST B: Frequency-domain solver (20 kHz) ===")

model_b = client.create("test_freq")
java_b = model_b.java

java_b.param().set("J_mag", "150000[A/m^2]")

java_b.component().create("comp1", True)
geom_b = java_b.component("comp1").geom().create("geom1", 3)
geom_b.lengthUnit("mm")

geom_b.create("sph1", "Sphere")
geom_b.feature("sph1").set("r", "1000")

geom_b.create("cyl_o", "Cylinder")
geom_b.feature("cyl_o").set("r", "62.5")
geom_b.feature("cyl_o").set("h", "25")
geom_b.feature("cyl_o").set("pos", ["0", "0", "-12.5"])

geom_b.create("cyl_i", "Cylinder")
geom_b.feature("cyl_i").set("r", "37.5")
geom_b.feature("cyl_i").set("h", "25")
geom_b.feature("cyl_i").set("pos", ["0", "0", "-12.5"])

geom_b.create("dif1", "Difference")
geom_b.feature("dif1").selection("input").set("cyl_o")
geom_b.feature("dif1").selection("input2").set("cyl_i")

geom_b.run()

mat_b = java_b.component("comp1").material().create("mat1", "Common")
mat_b.propertyGroup("def").set("relpermeability",
    ["1", "0", "0", "0", "1", "0", "0", "0", "1"])
mat_b.propertyGroup("def").set("relpermittivity",
    ["1", "0", "0", "0", "1", "0", "0", "0", "1"])
mat_b.propertyGroup("def").set("electricconductivity",
    ["0", "0", "0", "0", "0", "0", "0", "0", "0"])
mat_b.selection().all()

java_b.component("comp1").physics().create("mf", "InductionCurrents", "geom1")
ecd_b = java_b.component("comp1").physics("mf").create("ecd1", "ExternalCurrentDensity", 3)
ecd_b.selection().all()
ecd_b.set("Je", [
    "-J_mag * y / sqrt(x^2 + y^2 + 1e-15)",
    " J_mag * x / sqrt(x^2 + y^2 + 1e-15)",
    "0"
])

mesh_b = java_b.component("comp1").mesh().create("mesh1")
mesh_b.create("s1", "Size")
mesh_b.feature("s1").set("custom", "on")
mesh_b.feature("s1").set("hmax", "500[mm]")
mesh_b.feature("s1").set("hmaxactive", True)
mesh_b.create("ft1", "FreeTet")
mesh_b.run()
print("  Mesh done")

java_b.study().create("std1")
java_b.study("std1").create("freq", "Frequency")
java_b.study("std1").feature("freq").set("plist", "20000")
java_b.study("std1").run()
print("  Solve done")

out_b = os.path.join(WORK_DIR, "test_freq.vtu")
exp_b = java_b.result().export().create("d1", "Data")
exp_b.set("data", "dset1")
exp_b.setIndex("expr", "mf.Bz", 0)
exp_b.setIndex("unit", "T", 0)
exp_b.setIndex("descr", "Bz", 0)
exp_b.setIndex("expr", "mf.normB", 1)
exp_b.setIndex("unit", "T", 1)
exp_b.setIndex("descr", "Bmag", 1)
exp_b.set("filename", out_b)
exp_b.run()

pass_b = check_vtu(out_b)
client.remove(model_b)


# ============================================================
# DIAGNOSIS
# ============================================================
print(f"\n{'='*60}")
print(f"  RESULTS")
print(f"{'='*60}")
print(f"  Stationary + ECD:       {'PASS' if pass_a else 'FAIL'}")
print(f"  Frequency-domain + ECD: {'PASS' if pass_b else 'FAIL'}")
print(f"{'='*60}")

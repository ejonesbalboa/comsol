#!/usr/bin/env python3
"""
Generate 3 orthogonal coils + air domain mesh for Elmer FEM.

Based on real hardware extracted from TX-Coils.step:
  - Wire diameter: 2.5146 mm
  - Coil mean diameter: ~320 mm
  - X-coil (White): 10 turns
  - Z-coil (Blue):  10 turns
  - Y-coil (Black):  6 turns
  - Current: 30A peak-to-peak → 15A peak (amplitude)

IMPORTANT: Mesh size on the coil MUST be smaller than the wire
diameter (2.5mm) to resolve the coil cross-section. Air sphere
reduced to 800mm to keep total element count manageable.

Usage:
    python coil_geometry.py          # headless
    python coil_geometry.py --gui    # inspect in Gmsh GUI
"""
import gmsh
import sys
import math

# ============================================================
# MODIFIABLE PARAMETERS (from TX-Coils.step)
# ============================================================
WIRE_DIAMETER_MM    = 2.5146
CURRENT_A           = 15.0
AIR_RADIUS_MM       = 800.0     # reduced from 1500 (still ~2.5x coil radius)
MESH_SIZE_COIL      = 2.0       # MUST be < wire diameter (2.5mm)
MESH_SIZE_AIR_FAR   = 80.0

N_X = 10;  R_MEAN_X_MM = 163.0
N_Z = 10;  R_MEAN_Z_MM = 157.5
N_Y = 6;   R_MEAN_Y_MM = 168.5

wire_r = WIRE_DIAMETER_MM / 2.0
air_radius = AIR_RADIUS_MM

coil_h_x = N_X * WIRE_DIAMETER_MM
coil_h_z = N_Z * WIRE_DIAMETER_MM
coil_h_y = N_Y * WIRE_DIAMETER_MM

J_MAG = CURRENT_A / (WIRE_DIAMETER_MM / 1000.0)**2
print(f"Wire diameter:  {WIRE_DIAMETER_MM:.4f} mm")
print(f"Mesh size coil: {MESH_SIZE_COIL} mm (must be < {WIRE_DIAMETER_MM:.1f} mm)")
print(f"Current:        {CURRENT_A} A peak (30A pk-pk)")
print(f"J magnitude:    {J_MAG:.1f} A/m^2")
print(f"Air sphere:     {AIR_RADIUS_MM} mm")
print(f"X-coil: N={N_X}, R={R_MEAN_X_MM}mm, h={coil_h_x:.1f}mm")
print(f"Z-coil: N={N_Z}, R={R_MEAN_Z_MM}mm, h={coil_h_z:.1f}mm")
print(f"Y-coil: N={N_Y}, R={R_MEAN_Y_MM}mm, h={coil_h_y:.1f}mm")

def check_overlap(label_inner, R_inner, h_inner, label_outer, R_outer):
    outer_r = R_inner + wire_r
    half_h = h_inner / 2.0
    diag = math.sqrt(outer_r**2 + half_h**2)
    inner_r_next = R_outer - wire_r
    gap = inner_r_next - diag
    print(f"  {label_inner}->{label_outer}: diagonal={diag:.2f}mm, "
          f"next inner R={inner_r_next:.2f}mm, gap={gap:.2f}mm")
    if gap < 0:
        print(f"  ERROR: {label_inner} and {label_outer} OVERLAP!")
        sys.exit(1)

print("\nOverlap checks:")
check_overlap("Z", R_MEAN_Z_MM, coil_h_z, "X", R_MEAN_X_MM)
check_overlap("X", R_MEAN_X_MM, coil_h_x, "Y", R_MEAN_Y_MM)

def create_coil(r_mean, coil_h, axis="Z"):
    r_inner = r_mean - wire_r
    r_outer = r_mean + wire_r
    h_half = coil_h / 2.0

    if axis == "Z":
        p1 = gmsh.model.occ.addPoint(r_inner, 0, -h_half)
        p2 = gmsh.model.occ.addPoint(r_outer, 0, -h_half)
        p3 = gmsh.model.occ.addPoint(r_outer, 0,  h_half)
        p4 = gmsh.model.occ.addPoint(r_inner, 0,  h_half)
        rev_axis = (0, 0, 1)
    elif axis == "X":
        p1 = gmsh.model.occ.addPoint(-h_half, r_inner, 0)
        p2 = gmsh.model.occ.addPoint(-h_half, r_outer, 0)
        p3 = gmsh.model.occ.addPoint( h_half, r_outer, 0)
        p4 = gmsh.model.occ.addPoint( h_half, r_inner, 0)
        rev_axis = (1, 0, 0)
    elif axis == "Y":
        p1 = gmsh.model.occ.addPoint(0, -h_half, r_inner)
        p2 = gmsh.model.occ.addPoint(0, -h_half, r_outer)
        p3 = gmsh.model.occ.addPoint(0,  h_half, r_outer)
        p4 = gmsh.model.occ.addPoint(0,  h_half, r_inner)
        rev_axis = (0, 1, 0)

    l1 = gmsh.model.occ.addLine(p1, p2)
    l2 = gmsh.model.occ.addLine(p2, p3)
    l3 = gmsh.model.occ.addLine(p3, p4)
    l4 = gmsh.model.occ.addLine(p4, p1)

    loop = gmsh.model.occ.addCurveLoop([l1, l2, l3, l4])
    face = gmsh.model.occ.addPlaneSurface([loop])

    revolved = gmsh.model.occ.revolve(
        [(2, face)], 0, 0, 0,
        rev_axis[0], rev_axis[1], rev_axis[2],
        2 * math.pi
    )
    vol_tags = [tag for (dim, tag) in revolved if dim == 3]
    return vol_tags[0]

gmsh.initialize()
gmsh.option.setNumber("General.Terminal", 1)
gmsh.model.add("three_coils_in_air")

print("\nBuilding coil geometries...")
z_coil = create_coil(R_MEAN_Z_MM, coil_h_z, "Z")
x_coil = create_coil(R_MEAN_X_MM, coil_h_x, "X")
y_coil = create_coil(R_MEAN_Y_MM, coil_h_y, "Y")

air_sphere = gmsh.model.occ.addSphere(0, 0, 0, air_radius)

all_objects = [(3, air_sphere)]
all_tools = [(3, z_coil), (3, x_coil), (3, y_coil)]
result, result_map = gmsh.model.occ.fragment(all_objects, all_tools)

gmsh.model.occ.synchronize()

all_volumes = gmsh.model.getEntities(3)
print(f"\nVolumes after boolean: {len(all_volumes)} volumes")

vol_info = []
for dim, tag in all_volumes:
    bbox = gmsh.model.getBoundingBox(dim, tag)
    xmin, ymin, zmin, xmax, ymax, zmax = bbox
    sx, sy, sz = xmax-xmin, ymax-ymin, zmax-zmin
    max_ext = max(sx, sy, sz)
    vol_info.append({"tag": tag, "sx": sx, "sy": sy, "sz": sz, "max_extent": max_ext})

vol_info.sort(key=lambda v: v["max_extent"], reverse=True)
air_tag = vol_info[0]["tag"]
print(f"Air volume tag: {air_tag}")

coil_candidates = vol_info[1:]
z_coil_tag = x_coil_tag = y_coil_tag = None

for v in coil_candidates:
    exp_z = 2 * (R_MEAN_Z_MM + wire_r)
    exp_x = 2 * (R_MEAN_X_MM + wire_r)
    exp_y = 2 * (R_MEAN_Y_MM + wire_r)
    diffs = {
        "Z": abs(v["max_extent"] - exp_z),
        "X": abs(v["max_extent"] - exp_x),
        "Y": abs(v["max_extent"] - exp_y),
    }
    best = min(diffs, key=diffs.get)
    if best == "Z" and z_coil_tag is None:
        z_coil_tag = v["tag"]
    elif best == "X" and x_coil_tag is None:
        x_coil_tag = v["tag"]
    elif best == "Y" and y_coil_tag is None:
        y_coil_tag = v["tag"]

print(f"Z-coil tag: {z_coil_tag}")
print(f"X-coil tag: {x_coil_tag}")
print(f"Y-coil tag: {y_coil_tag}")

gmsh.model.addPhysicalGroup(3, [z_coil_tag], tag=1, name="Coil_Z")
gmsh.model.addPhysicalGroup(3, [x_coil_tag], tag=2, name="Coil_X")
gmsh.model.addPhysicalGroup(3, [y_coil_tag], tag=3, name="Coil_Y")
gmsh.model.addPhysicalGroup(3, [air_tag],    tag=4, name="Air")

all_surfaces = gmsh.model.getEntities(2)
outer_surfaces = []
tol = air_radius * 0.01
for dim, tag in all_surfaces:
    bbox = gmsh.model.getBoundingBox(dim, tag)
    max_coord = max(abs(bbox[0]), abs(bbox[1]), abs(bbox[2]),
                    abs(bbox[3]), abs(bbox[4]), abs(bbox[5]))
    if max_coord > air_radius - tol:
        outer_surfaces.append(tag)

if outer_surfaces:
    gmsh.model.addPhysicalGroup(2, outer_surfaces, tag=5, name="OuterBoundary")
    print(f"Outer boundary surfaces: {outer_surfaces}")
else:
    print("WARNING: Could not identify outer boundary surfaces!")

print("\nMeshing...")
gmsh.model.mesh.setSize(gmsh.model.getEntities(0), MESH_SIZE_AIR_FAR)

coil_faces = []
for ct in [z_coil_tag, x_coil_tag, y_coil_tag]:
    if ct is not None:
        coil_faces.extend([s for (_, s) in gmsh.model.getBoundary([(3, ct)])])

f_dist = gmsh.model.mesh.field.add("Distance")
gmsh.model.mesh.field.setNumbers(f_dist, "FacesList", coil_faces)

f_thresh = gmsh.model.mesh.field.add("Threshold")
gmsh.model.mesh.field.setNumber(f_thresh, "InField", f_dist)
gmsh.model.mesh.field.setNumber(f_thresh, "SizeMin", MESH_SIZE_COIL)
gmsh.model.mesh.field.setNumber(f_thresh, "SizeMax", MESH_SIZE_AIR_FAR)
gmsh.model.mesh.field.setNumber(f_thresh, "DistMin", 0)
gmsh.model.mesh.field.setNumber(f_thresh, "DistMax", air_radius * 0.3)

gmsh.model.mesh.field.setAsBackgroundMesh(f_thresh)
gmsh.option.setNumber("Mesh.MeshSizeExtendFromBoundary", 0)
gmsh.option.setNumber("Mesh.MeshSizeFromPoints", 0)
gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 0)

gmsh.model.mesh.generate(3)
gmsh.model.mesh.optimize("Netgen")

gmsh.write("coil_in_air.msh")

# Count elements
n_nodes = len(gmsh.model.mesh.getNodes()[0])
print(f"\n{'='*60}")
print(f"  3-axis TX coil mesh (from TX-Coils.step specs)")
print(f"  Total mesh nodes: {n_nodes}")
print(f"  Wire diameter:    {WIRE_DIAMETER_MM:.4f} mm")
print(f"  Mesh size coil:   {MESH_SIZE_COIL} mm")
print(f"  Current:          {CURRENT_A} A peak (30A pk-pk)")
print(f"  J magnitude:      {J_MAG:.1f} A/m^2")
print(f"  Z-coil: N={N_Z}, R_mean={R_MEAN_Z_MM}mm, h={coil_h_z:.1f}mm (Body 1)")
print(f"  X-coil: N={N_X}, R_mean={R_MEAN_X_MM}mm, h={coil_h_x:.1f}mm (Body 2)")
print(f"  Y-coil: N={N_Y}, R_mean={R_MEAN_Y_MM}mm, h={coil_h_y:.1f}mm (Body 3)")
print(f"  Air sphere: {AIR_RADIUS_MM}mm (Body 4)")
print(f"  Outer boundary: Physical surface 5")
print(f"{'='*60}")

if "--gui" in sys.argv:
    gmsh.fltk.run()

gmsh.finalize()

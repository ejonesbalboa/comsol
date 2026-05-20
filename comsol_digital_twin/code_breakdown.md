# Code Product Breakdown — Pseudocode & Purpose

---

## 1. `comsol_3coil_large.py` — Free-Space Baseline

**Purpose:** Simulate the magnetic field from each TX coil in free space (no environmental objects). Produces the baseline B-field grid that all perturbation calculations reference.

**Runtime:** ~75s per coil × 3 coils = ~4 minutes

```
CONSTANTS:
    wire_d = 1.75 mm, wall = 25 mm, I = 15 A, f = 20 kHz
    J = I / (wall × wire_d) = 342,857 A/m²
    domain = 100m cube (±50m)

COILS = [
    X-coil: N=10, R=163.0mm, dipole along X
    Z-coil: N=10, R=157.5mm, dipole along Y
    Y-coil: N=6,  R=168.5mm, dipole along Z
]

START COMSOL server (10 cores, 20GB heap)

FOR each coil IN [X, Z, Y]:

    CREATE model with component "comp1"

    GEOMETRY:
        Block: 100m cube centered at origin
        Cylinder_outer: radius = R + wall/2, height = N × wire_d
        Cylinder_inner: radius = R - wall/2, same height
        Coil = Cylinder_outer − Cylinder_inner  (annular ring)
        → 2 domains: air (1), coil (2)

    MATERIAL:
        Air on all domains (μᵣ=1, εᵣ=1, σ=0)

    PHYSICS (InductionCurrents, frequency domain):
        External Current Density on coil domain:
            For X-coil: Je = J × (−z ŷ + y ẑ) / √(y² + z²)
            For Z-coil: Je = J × (+z x̂ − x ẑ) / √(x² + z²)
            For Y-coil: Je = J × (−y x̂ + x ŷ) / √(x² + y²)
        (azimuthal current around coil axis)

    MESH:
        Global hmax = 5000 mm, hgrad = 1.5
        Coil domain hmax = 25 mm
        → graduated mesh: fine at coil, coarse at boundary

    SOLVE frequency domain at 20 kHz

    EXPORT Grid3D:
        x: −9 to 9m, step 0.5m (37 points)
        y: −9 to 13m, step 0.5m (45 points)
        z: 0 to 2m, step 0.5m (5 points)
        Expressions: Bx, By, Bz, imag(Bx), imag(By), imag(Bz)
        → grid_{coil}.txt (8,325 rows)

    REMOVE model

OUTPUT: grid_x.txt, grid_z.txt, grid_y.txt
```

---

## 2. `comsol_dumpsters.py` — Environmental Object Simulation

**Purpose:** For each dumpster, solve the 3-coil problem WITH and WITHOUT the Transition Boundary Condition on the same geometry/mesh. The paired solve ensures the perturbation ΔB = B_tbc − B_ref contains only the eddy current effect, with mesh artifacts canceling exactly.

**Runtime:** ~75s per solve × 12 solves = ~15 minutes

```
DUMPSTER PARAMETERS:
    σ_steel = 2×10⁶ S/m, μᵣ = 200, wall = 3 mm
    Dimensions: 1.88 × 0.99 × 1.12 m
    D1: x=[0.50, 2.38], y=[4.51, 5.50]
    D2: x=[3.38, 5.26], y=[4.51, 5.50]
    Skin depth at 20 kHz: δ = √(2/ωμσ) = 0.178 mm

START COMSOL server

FOR each dumpster IN [D1, D2]:
    FOR each coil IN [X, Z, Y]:
        FOR each mode IN ["tbc", "ref"]:

            CREATE model

            GEOMETRY:
                Block: 100m cube
                Coil: annular ring at origin (CREATED FIRST for stable numbering)
                Dumpster: rectangular block at dumpster position
                → 3 domains: air, coil, dumpster

            AUTO-DETECT coil domain:
                Box selection: find domain entirely within 200mm of origin
                (handles COMSOL's position-dependent domain numbering)

            MATERIAL:
                Air on all 3 domains

            PHYSICS (InductionCurrents):
                ECD on auto-detected coil domain

            IF mode == "tbc":
                Find dumpster boundaries via Box selection (6 faces)
                Apply TransitionBoundaryCondition:
                    thickness d = 3 mm
                    σ = 2×10⁶ S/m (userdef)
                    μᵣ = 200 (userdef)
                    εᵣ = 1 (userdef)
                (TBC works on interior boundaries between two physics domains)
            ELSE:
                No boundary condition (same geometry, same mesh, no TBC)

            MESH: same as free-space (5000mm hmax, 25mm coil, hgrad 1.5)

            SOLVE at 20 kHz

            EXPORT same grid as free-space
                → grid_{coil}_{dumpster}_{mode}.txt

            REMOVE model

OUTPUT (per coil, per dumpster):
    grid_{coil}_{d1,d2}_ibc.txt  — field WITH eddy currents
    grid_{coil}_{d1,d2}_ref.txt  — field WITHOUT eddy currents (same mesh)
    Total: 12 files
```

**Key insight — why paired solves?** Different geometries produce different meshes. Even at grid points far from any object, two different meshes give slightly different field values (5–10% mesh-dependent variation). If we naively compute B_total = B_d1 + B_d2 − B_free, the mesh differences don't cancel and corrupt the far-field. By computing ΔB on the same mesh, the perturbation is purely from the eddy currents.

**Key insight — domain auto-detection:** COMSOL 6.2 assigns domain numbers based on both geometry creation order and spatial position. The same model with a dumpster at x = −2m gets coil = domain 3, but at x = +2m gets coil = domain 2. A Box selection at the origin reliably identifies the coil regardless.

---

## 3. `combine_grids.py` — Superposition with Mesh Cancellation

**Purpose:** Combine the paired dumpster solves with the free-space baseline using superposition. The mesh artifacts cancel exactly in each ΔB pair.

**Runtime:** < 1 second

```
FOR each coil IN [x, z, y]:

    LOAD grids:
        B_free      ← grid_{coil}.txt          (free-space, 2-domain mesh)
        B_d1_tbc    ← grid_{coil}_d1_ibc.txt   (D1 with TBC, 3-domain mesh A)
        B_d1_ref    ← grid_{coil}_d1_ref.txt   (D1 without TBC, 3-domain mesh A)
        B_d2_tbc    ← grid_{coil}_d2_ibc.txt   (D2 with TBC, 3-domain mesh B)
        B_d2_ref    ← grid_{coil}_d2_ref.txt   (D2 without TBC, 3-domain mesh B)

    VERIFY all grids have same number of points (8,325)

    FOR each grid point i:

        # Perturbation from D1 (mesh A artifacts cancel)
        ΔB_d1[i] = B_d1_tbc[i] − B_d1_ref[i]

        # Perturbation from D2 (mesh B artifacts cancel)
        ΔB_d2[i] = B_d2_tbc[i] − B_d2_ref[i]

        # Total field = clean free-space + clean perturbations
        B_total[i] = B_free[i] + ΔB_d1[i] + ΔB_d2[i]

    WRITE grid_{coil}_dump.txt
        Format: x, y, z, Bx_re, By_re, Bz_re, Bx_im, By_im, Bz_im

OUTPUT: grid_x_dump.txt, grid_z_dump.txt, grid_y_dump.txt
```

**Superposition validity:** The error from ignoring object-to-object coupling (eddy currents on D1 induced by D2's secondary field) is proportional to ΔB_D2 × (d_12/d_TX)³. For two dumpsters separated by 1m at 5m from the TX, this is < 1% of the primary perturbation.

---

## 4. `validate_dumpsters.py` — Physics Consistency Checks

**Purpose:** Verify the simulation passes five physics tests before committing to a field test. No measurements required — purely self-consistency and expected physical behavior.

**Runtime:** < 1 second

```
LOAD: free-space grids + combined dumpster grids

TEST 1 — Far-field consistency:
    FOR each grid point with |y| < 2m:
        FOR each dominant B component (>10% of max at that point):
            error = |B_dump − B_free| / |B_free|
    PASS if max error < 5%
    (perturbation should be negligible far from dumpsters)

TEST 2 — Shielding behind dumpsters:
    FOR each grid point with y > 5.5m and 0 < x < 6m:
        count if |B_dump| < |B_free|
    PASS if >50% of points show reduced field
    (eddy currents screen the primary field)

TEST 3 — Phase shifts near dumpsters:
    FOR each grid point within 5m of a dumpster surface:
        phase_free = arg(B_free dominant component)
        phase_dump = arg(B_dump dominant component)
        shift = |phase_dump − phase_free|
    Report by distance bins [0-1m, 1-2m, 2-3m, 3-5m]
    PASS if any shift > 1°
    (eddy currents produce quadrature fields)

TEST 4 — Perturbation decay:
    FOR grid points along y-axis near x=0:
        perturbation = |B_dump − B_free| / |B_free|
    Compute average near (<3m from dumpster) vs far (>5m)
    PASS if near > far
    (secondary field decays as 1/r³)

TEST 5 — Validated free-space points:
    FOR each test position [(0,6,0), (3,5,1), (2,8,1)]:
        Compute distance to nearest dumpster surface
        IF distance > 3m: flag differences > 1% as UNEXPECTED
        IF distance < 3m: label as "expected perturbation"
    PASS if no UNEXPECTED differences
```

---

## 5. `comsol_to_cube.py` — Grid-to-Positioning-Cube Converter

**Purpose:** Convert the combined COMSOL grid data into the xlsx format consumed by the positioning system. Normalizes by magnetic moment and computes amplitude/phase for each B-field component.

**Runtime:** < 5 seconds

```
GRID FILES:
    grid_x_dump.txt → X-coil (product label 1022.1, coil number 1)
    grid_z_dump.txt → Z-coil (product label 1022.2, coil number 2)
    grid_y_dump.txt → Y-coil (product label 1022.4, coil number 4)

MOMENTS:
    m_X = N × I × π × R² = 12.53 A·m²
    m_Z = 11.70 A·m²
    m_Y = 8.03 A·m²

OUTPUT POSITIONS:
    x: −9 to 9m, step 0.5m
    y: 0 to 8m, step 0.5m
    z: 0, 0.5, 1.0, 1.5, 2.0m
    Exclude points within 0.5m of TX at origin

PARSE complex COMSOL format:
    "2.98E-10-2.37E-15i" → complex(2.98e-10, -2.37e-15)
    Also handles separate real/imag columns from combine_grids.py

FOR each output position (x, y, z):
    Find nearest COMSOL grid point (should be exact match at 0.5m grid)
    Warn if nearest point > 500mm away

    FOR each coil:
        B_raw = [Bx, By, Bz] complex         (T)
        B_normalized = B_raw / moment          (T/A·m²)

        FOR each component [x, y, z]:
            amplitude = |B_normalized|         (always positive)
            phase = arg(B_normalized) in degrees

    WRITE row: x, y, z, coil_number, xAmp, yAmp, zAmp, xPhase, yPhase, zPhase

OUTPUT: comsol_cube_dumpsters.xlsx
    Format matches positioning system input specification
```

---

## 6. `compute_txcal.py` — TX Calibration Chain (Reference)

**Purpose:** Port of the MQS.ts `computeCal` function. Computes the transmitter calibration matrix (txcal) that transforms raw B-field measurements into the TX-centered coordinate frame. Used to verify the COMSOL output matches the physical measurement calibration pipeline.

**Runtime:** < 1 second

```
INPUT: B-field at calibration position (typically (0, 6, 0) m)

CALIBRATION CHAIN:
    1. Compute analytical dipole field B_dipole at calibration position
    2. Compute COMSOL simulated field B_comsol at same position
    3. Calibration matrix = B_dipole / B_comsol (per-component ratio)
    4. Apply to all subsequent measurements: B_corrected = txcal × B_measured

RESULT: 3×3 diagonal calibration matrix (bb/scB)
    Validated values at (0,6,0): diag = [1.016, 0.995, 0.999]
    (within 2% of unity → COMSOL matches dipole model closely)
```

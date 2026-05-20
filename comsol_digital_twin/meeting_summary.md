# Magnetic Positioning Digital Twin — FEM Simulation Pipeline

## Objective

Build a physics-based digital twin of a commercial 3-axis magnetic positioning transmitter (TX) using finite element simulation. The digital twin generates synthetic magnetic field "cubes" — gridded B-field data that the positioning system uses to estimate receiver location. By introducing conducting objects (steel dumpsters) into the simulation, we produce cubes that account for environmental field perturbation, enabling the positioning system to correct for real-world metallic clutter.

## Physical System

The TX contains three orthogonal coils driven at 20 kHz:

| Coil (product label) | Physical dipole axis | Turns | Mean radius (mm) | Moment m = NIA (A·m²) |
|---|---|---|---|---|
| X-coil (1022.1) | X | 10 | 163.0 | 10 × 15 × π × 0.163² = 12.53 |
| Z-coil (1022.2) | Y | 10 | 157.5 | 10 × 15 × π × 0.1575² = 11.70 |
| Y-coil (1022.4) | Z (up) | 6 | 168.5 | 6 × 15 × π × 0.1685² = 8.03 |

Wire diameter: 1.75 mm, coil wall: 25 mm, peak current: 15 A, giving J = I / (wall × wire_d) = 342,857 A/m².

## Simulation Approach

### Free-Space Baseline

Each coil is modeled as an annular current-carrying region (External Current Density) inside a 100m air cube, solved as a magnetoquasistatic frequency-domain problem at 20 kHz using COMSOL 6.2. The 100m domain provides boundary effects below 1% at measurement distances. A graduated mesh transitions from 25 mm at the coil to 5,000 mm at the boundary (hgrad = 1.5).

**Validation against physical measurements:** 1–7% error on dominant B-field components at three test positions (0,6,0), (3,5,1), (2,8,1) meters.

### Environmental Objects via Superposition + TBC

Conducting objects (steel dumpsters, σ = 2×10⁶ S/m, μᵣ = 200) are modeled using Transition Boundary Conditions (TBC) on the object surfaces. TBC models a finite-thickness conducting shell (3 mm steel wall) at interior boundaries between air domains — correctly handling eddy current screening and phase shifts without volumetric meshing of the conductor.

At 20 kHz in this steel, skin depth δ = √(2/ωμσ) = 0.178 mm. Since δ ≪ wall thickness (3 mm), the TBC is the exact analytical solution on each face.

**Superposition architecture:** Each object is solved independently (3 COMSOL domains: air + object + coil) with paired TBC-on/TBC-off solves on identical geometry. The perturbation ΔB = B_tbc − B_ref cancels mesh artifacts exactly, since both solves share the same mesh. The total field is:

    B_total = B_free + Σᵢ (B_object_i_tbc − B_object_i_ref)

This scales to N objects with N pairs of ~75-second solves. The superposition error (object-to-object mutual coupling) scales as (perturbation) × (d_object/d_TX)³, which is < 1% when objects are separated by ≥ 1m at 5+ meters from the TX.

### COMSOL API Constraints Discovered

The COMSOL 6.2 Java API (via mph Python library) has an undocumented NullPointerException when `study().run()` is called with 4+ geometry domains. This forced the single-object-per-solve superposition approach. Additionally, domain numbering is position-dependent — the same geometry at different x-coordinates produces different domain assignments. This is handled by auto-detecting the coil domain via a Box selection at the origin.

## Current Test Configuration

TX at origin, two steel dumpsters at y = 5m:

    D1: x = [0.50, 2.38] m,  y = [4.51, 5.50] m,  z = [0, 1.12] m
    D2: x = [3.38, 5.26] m,  y = [4.51, 5.50] m,  z = [0, 1.12] m
    Gap: 1.0 m between D1 and D2

Dumpster dimensions: 1.88 × 0.99 × 1.12 m (74" × 39" × 44").

## Validation Results (Pre-Field-Test)

| Test | Result | Detail |
|---|---|---|
| Far-field consistency | PASS (1.0%) | Combined field matches free-space at y < 2m |
| Shielding | PASS (83%) | Field reduced behind dumpsters |
| Phase shifts | PASS | 14° avg within 1m, decaying to 0° at 5m |
| Perturbation decay | PASS | 5% near → 0.01% far, consistent with 1/r³ |
| Validated points | PASS | All far-field points match free-space within 1% |

## Output

The pipeline produces `comsol_cube_dumpsters.xlsx` containing B-field amplitude and phase for each coil at each grid position, normalized by magnetic moment. This file is loaded directly into the positioning system as the environmental calibration cube.

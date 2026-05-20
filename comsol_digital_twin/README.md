# COMSOL Magnetic Positioning Digital Twin

## Pipeline

Run on Earth (COMSOL server):

```bash
# 1. Free-space baseline (~4 min)
python3.11 comsol_3coil_large.py

# 2. Dumpster paired solves — 12 solves (~15 min)
python3.11 comsol_dumpsters.py

# 3. Superposition combination
python3.11 combine_grids.py

# 4. Physics validation
python3.11 validate_dumpsters.py

# 5. Convert to positioning cube
python3.11 comsol_to_cube.py
```

## Files

| File | Purpose |
|------|---------|
| `comsol_3coil_large.py` | Free-space 3-coil FEM simulation |
| `comsol_dumpsters.py` | Paired TBC/ref solves per object |
| `combine_grids.py` | Superposition: B_total = B_free + ΣΔB |
| `validate_dumpsters.py` | 5 pre-field-test physics checks |
| `comsol_to_cube.py` | Grid → xlsx converter |
| `compute_txcal.py` | TX calibration chain (MQS.ts port) |
| `meeting_summary.md` | Technical overview for meetings |
| `code_breakdown.md` | Pseudocode for each script |

## Requirements

- COMSOL 6.2 with mphserver
- Python 3.11 with `mph`, `numpy`, `openpyxl`
- 12-core / 31 GB server (Earth)

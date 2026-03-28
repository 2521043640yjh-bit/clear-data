# Structure Tool Install Status

Installed on 2026-03-27.

Available commands:
- `apbs`
- `msms`
- `hbplus`
- `pdb2pqr`

Resolved paths:
- `apbs`: `D:\codeworkplace\others\tools\apbs\APBS-3.4.1.Windows\bin\apbs.exe`
- `msms`: `D:\codeworkplace\others\tools\msms\msms_win32_6.2.1\msms.exe`
- `hbplus`: `D:\codeworkplace\others\tools\hbplus\hbplus\hbplus.exe`
- `pdb2pqr`: `C:\Users\sz\scoop\apps\python\current\Scripts\pdb2pqr.exe`

Validation:
- `MSMS`: ran on `1crn.xyzr` and produced `.vert/.face/.area` outputs
- `PDB2PQR`: ran on `1crn.pdb` and produced `1crn.pqr`
- `HBPlus`: ran on `1crn.pdb` and produced `1crn.hb2`
- `APBS`: now runs in this project after adding the required 32-bit `python39.dll`

APBS helper scaffolding:
- [structure_tool_runners.py](D:/codeworkplace/others/src/structure_tool_runners.py)
- [test_apbs_helpers.py](D:/codeworkplace/others/tests/test_apbs_helpers.py)
- intended path: `PDB2PQR -> APBS DX -> multivalue -> atom/residue aggregation`

Current APBS integration status:
- A 32-bit `python39.dll` runtime was added so that `apbs.exe` can start correctly on this Windows machine.
- `feature_electrostatic_potential_mean` is now available in best-effort mode for most structure/interface combinations.
- Some structures can still fail during APBS execution, so the current pipeline treats APBS as partial-coverage rather than guaranteed-coverage.

Current shape-complementarity status:
- `FADE` is still not installed on this Windows machine.
- `feature_shape_complementarity` is now populated in best-effort mode from `MSMS` surface vertices with method tag `msms_surface_best_effort`.
- Current coverage on the baseline complex subset is `43 / 49` structure/interface combinations.
- Historical recovery notes for native `FADE` are tracked in [fade_recovery_notes.md](D:/codeworkplace/others/docs/fade_recovery_notes.md).

Not installed:
- `FADE`
  Reason: no reliable official Windows download/install path confirmed in this environment

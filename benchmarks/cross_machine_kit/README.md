# Section 3.5 Cross-Machine Benchmark Kit (Mac / Linux / Windows)

Reproduces the exact 10-algorithm, 3-tier (`Small / Medium / Large`) cross-machine benchmark from `manuscript/data/ed_table4_cross_machine.xlsx` (`规模` & `截断` sheets) with:

1. **Strict JIT & function warmup** before every tier (fixes the previous Numba JIT cold-start contamination on `AUCell Small` on macOS).
2. **Complete `task_dims` & `cap_reason` logging** in JSON (fixes the missing dimension logs on the previous `arm64 Mac` records).
3. **Pure-CPU `pcnet_backend="secular"`** for `scTenifoldKnk` and `scTenifoldNet` (avoids accidental slow MPS/GPU fallback on Apple Silicon).
4. **Automatic extraction of the 6 archived legacy packages** (`Arboreto-Fast`, `CellChat-Fast`, `CellOracle-Fast`, `NMF-Fast`, `NicheNet-Fast`, `WGCNA-Fast`) from git commit `b9d3c0c` into `.legacy_pkgs/` so `main` stays clean.

## Quick Start on Mac

```bash
git pull origin main
python3 benchmarks/cross_machine_kit/run_mac_bench.py
```

### Selective runs
- Only the 4 core `scLazy` algorithms:
  ```bash
  python3 benchmarks/cross_machine_kit/run_mac_bench.py --algos AUCell,GSVA,scTenifoldKnk,scTenifoldNet
  ```
- Fast-arm sanity check (skip R official arm):
  ```bash
  python3 benchmarks/cross_machine_kit/run_mac_bench.py --skip-official --tiers small
  ```

### Output
The script writes incremental JSON results to:
```
benchmarks/cross_machine_kit/results_<hostname>_<arch>.json
```
Return this JSON file to update `manuscript/data/ed_table4_cross_machine.xlsx` and Fig. 5.

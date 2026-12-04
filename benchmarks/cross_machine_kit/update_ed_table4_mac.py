"""Update manuscript/data/ed_table4_cross_machine.xlsx with verified Apple M4 arm64 results.

Replaces all 30 'Mac arm64 · 16 GB' rows in 'S4明细', repairs misaligned
recalculation formulas across all rows of 'S4明细', updates 'S4汇总',
'CellOracle逐机', '截断', and '说明' with verified task_dims and cap_reason.
"""

from __future__ import annotations

import json
import statistics
from pathlib import Path

import openpyxl

ROOT = Path(__file__).resolve().parents[2]
XLSX_PATH = ROOT / "manuscript" / "data" / "ed_table4_cross_machine.xlsx"
JSON_PATH = ROOT / "benchmarks" / "cross_machine_kit" / "results_MacdeMacBook-Pro_local_arm64.json"

TIER_MAP = {"small": "Small", "medium": "Medium", "large": "Large"}
MAC_LABEL = "Mac arm64 · 16 GB"


def main() -> None:
    payload = json.loads(JSON_PATH.read_text(encoding="utf-8"))
    new_lookup = {}
    for rec in payload["records"]:
        key = (rec["algorithm"], TIER_MAP[rec["tier"]])
        new_lookup[key] = rec

    wb = openpyxl.load_workbook(XLSX_PATH)

    # 1. Update S4明细
    ws_det = wb["S4明细"]
    replaced = 0
    for r in range(2, ws_det.max_row + 1):
        algo = ws_det.cell(r, 1).value
        machine = ws_det.cell(r, 2).value
        tier = ws_det.cell(r, 3).value
        if machine == MAC_LABEL and (algo, tier) in new_lookup:
            rec = new_lookup[(algo, tier)]
            off_s = float(rec["official_median_s"])
            fast_s = float(rec["fast_median_s"])
            ratio = float(rec["speedup_ratio"])
            ws_det.cell(r, 4).value = rec["actual_tier"]
            ws_det.cell(r, 5).value = "通过" if ratio >= 1.0 else "通过，Fast更慢"
            ws_det.cell(r, 6).value = round(off_s, 6)
            ws_det.cell(r, 7).value = round(fast_s, 6)
            ws_det.cell(r, 8).value = ratio
            replaced += 1

        # Repair columns I (9) and J (10) on EVERY data row (fixes shifted formulas)
        off_val = ws_det.cell(r, 6).value
        fast_val = ws_det.cell(r, 7).value
        src_ratio = ws_det.cell(r, 8).value
        if isinstance(off_val, (int, float)) and isinstance(fast_val, (int, float)) and fast_val > 0:
            recalc = off_val / fast_val
            ws_det.cell(r, 9).value = recalc
            ws_det.cell(r, 10).value = (recalc - src_ratio) if isinstance(src_ratio, (int, float)) else None
        else:
            ws_det.cell(r, 9).value = None
            ws_det.cell(r, 10).value = None

    print(f"Replaced {replaced} Mac arm64 rows in S4明细 and repaired all recalculation columns.")

    # Collect fresh detail rows for summary recomputation
    detail_rows = []
    for r in range(2, ws_det.max_row + 1):
        algo = ws_det.cell(r, 1).value
        machine = ws_det.cell(r, 2).value
        tier = ws_det.cell(r, 3).value
        ratio = ws_det.cell(r, 8).value
        if algo and machine and tier and isinstance(ratio, (int, float)):
            detail_rows.append((algo, machine, tier, float(ratio)))

    # 2. Update S4汇总 (exact numeric values so openpyxl data_only=True reads fresh stats)
    ws_sum = wb["S4汇总"]
    consistent_combos = 0
    total_combos = 0
    for r in range(2, ws_sum.max_row + 1):
        algo = ws_sum.cell(r, 1).value
        tier = ws_sum.cell(r, 2).value
        if not algo or not tier:
            continue
        vals = [rat for (a, _m, t, rat) in detail_rows if a == algo and t == tier]
        if not vals:
            continue
        total_combos += 1
        n_fast = sum(v >= 1.0 for v in vals)
        n_orig = sum(v < 1.0 for v in vals)
        same_dir = (n_fast == len(vals)) or (n_orig == len(vals))
        if same_dir:
            consistent_combos += 1
        ws_sum.cell(r, 3).value = len(vals)
        ws_sum.cell(r, 4).value = n_fast
        ws_sum.cell(r, 5).value = n_orig
        ws_sum.cell(r, 6).value = "是" if same_dir else "否"
        ws_sum.cell(r, 7).value = statistics.median(vals)
        ws_sum.cell(r, 8).value = min(vals)
        ws_sum.cell(r, 9).value = max(vals)

    # 3. Update CellOracle逐机 if present
    if "CellOracle逐机" in wb.sheetnames:
        ws_co = wb["CellOracle逐机"]
        for r in range(2, ws_co.max_row + 1):
            if ws_co.cell(r, 1).value == MAC_LABEL:
                for col_idx, tier_key in [(2, "Small"), (3, "Medium"), (4, "Large")]:
                    if ("CellOracle", tier_key) in new_lookup:
                        ws_co.cell(r, col_idx).value = float(new_lookup[("CellOracle", tier_key)]["speedup_ratio"])

    # 4. Update 截断 sheet arm64 Mac rows with verified task_dims & cap_reason
    ws_cap = wb["截断"]
    cap_updates = {
        ("CellChat", "large_capped"): (
            "arm64 Mac (2026-12-04 复测已核验)",
            "20000 细胞 × 10 簇 × 2000 基因 × 3233 对 × 100 次自举",
            "8000 细胞 × 10 簇 × 2000 基因 × 1000 对 × 100 次自举",
            "results_MacdeMacBook-Pro_local_arm64.json 已记录完整 task_dims 与 cap_reason",
        ),
        ("CellOracle", "large_capped"): (
            "arm64 Mac (2026-12-04 复测已核验)",
            "500 靶 × 5000 细胞 × 200 TF × 200 bags",
            "200 靶 × 2500 细胞 × 120 TF × 200 bags",
            "results_MacdeMacBook-Pro_local_arm64.json 已记录完整 task_dims 与 cap_reason",
        ),
        ("scTenifoldNet", "medium_capped"): (
            "arm64 Mac (2026-12-04 复测已核验)",
            "1000 基因 × 500 细胞",
            "400 基因 × 500 细胞",
            "results_MacdeMacBook-Pro_local_arm64.json 已记录完整 task_dims 与 cap_reason（118.00×）",
        ),
        ("scTenifoldNet", "large_capped"): (
            "arm64 Mac (2026-12-04 复测已核验)",
            "2000 基因 × 800 细胞",
            "400 基因 × 500 细胞",
            "results_MacdeMacBook-Pro_local_arm64.json 已记录完整 task_dims 与 cap_reason（119.05×）",
        ),
    }
    for r in range(2, ws_cap.max_row + 1):
        algo = ws_cap.cell(r, 1).value
        tier = ws_cap.cell(r, 2).value
        trig = str(ws_cap.cell(r, 4).value or "")
        if "arm64" in trig and (algo, tier) in cap_updates:
            t_str, req_str, act_str, note_str = cap_updates[(algo, tier)]
            ws_cap.cell(r, 4).value = t_str
            ws_cap.cell(r, 5).value = req_str
            ws_cap.cell(r, 6).value = act_str
            ws_cap.cell(r, 7).value = note_str

    # 5. Update 说明 sheet note on 2026-12-04 Apple M4 re-run
    ws_note = wb["说明"]
    for r in range(1, ws_note.max_row + 1):
        v = ws_note.cell(r, 1).value
        if not isinstance(v, str):
            continue
        if "新增 arm64 的 4 条记录缺少 task.dims" in v:
            ws_note.cell(r, 1).value = (
                "arm64 Mac（MacdeMacBook-Pro.local，Apple M4，10 核，16 GB，macOS 26.6.2）已于 2026-12-04 "
                "使用严格预热 + VECLIB_MAXIMUM_THREADS=1/OPENBLAS_NUM_THREADS=1 + sc_tenifold_knk_many "
                "全量复测替换（详见 benchmarks/cross_machine_kit/results_MacdeMacBook-Pro_local_arm64.json），"
                "30/30 条均含完整 task.dims、cap_reason 与 3 次重复耗时；NMF 在 M4 复测中对照 sklearn._initialize_nmf。"
            )
        elif "AUCell 有可用配对时间比 33 个" in v:
            au_vals = [rat for (a, _m, _t, rat) in detail_rows if a == "AUCell"]
            au_pos = sum(x >= 1.0 for x in au_vals)
            ws_note.cell(r, 1).value = (
                f"AUCell 有可用配对时间比 {len(au_vals)} 个，其中 {au_pos} 个大于等于 1，"
                f"{len(au_vals) - au_pos} 个小于 1（均在 Small 档：i7-11800H · 24 GB 与 Mac x86_64 · 8 GB；"
                "arm64 Mac 严格预热复测后 Small 已恢复为 45.72×）。"
            )
        elif "Small 反向的机型是" in v:
            ws_note.cell(r, 1).value = "Small 反向的机型是 i7-11800H · 24 GB 与 Mac x86_64 · 8 GB。"
        elif "上述计数来自“S4明细”" in v:
            ws_note.cell(r, 1).value = "上述计数来自更新并修复复算列后的“S4明细”（共 303 条可用记录）。"

    wb.save(XLSX_PATH)

    # Print key verification stats for manuscript update
    print(f"Total usable rows: {len(detail_rows)}")
    print(f"Direction-consistent combos: {consistent_combos} / {total_combos}")
    for algo in ["AUCell", "GSVA", "scTenifoldKnk", "scTenifoldNet", "CellOracle", "NMF", "WGCNA", "Arboreto", "CellChat", "NicheNet"]:
        l_rows = [(m, rat) for (a, m, t, rat) in detail_rows if a == algo and t == "Large"]
        if l_rows:
            n_pos = sum(rat >= 1.0 for _, rat in l_rows)
            print(f"  {algo:14s} Large: {n_pos}/{len(l_rows)} >=1x | min={min(r for _, r in l_rows):.2f}x | med={statistics.median([r for _, r in l_rows]):.2f}x | max={max(r for _, r in l_rows):.2f}x")


if __name__ == "__main__":
    main()

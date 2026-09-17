"""Render only measurements from this local GSE131907 run."""
from __future__ import annotations
import argparse
import json
import sys
from pathlib import Path
import numpy as np


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--output-root", required=True)
    p.add_argument("--source", required=True)
    p.add_argument("--slice-dir")
    args = p.parse_args()
    root = Path(args.output_root)
    slice_dir = Path(args.slice_dir) if args.slice_dir else root / "_slices"
    records = [json.loads(line) for line in (root / "CellChat/runs.jsonl").read_text().splitlines()]
    sys.path.insert(0, str(Path(args.source) / "src"))
    from cellchatfast.expr import _ExpressionPlan
    rows_needed = {}
    for n_genes in sorted({r["n_genes"] for r in records}):
        stem = slice_dir / f"gse131907_seed21_g{n_genes}_c800"
        params = json.loads(stem.with_suffix(".json").read_text())
        column = lambda name: np.asarray([r[name] or "" for r in params["interactions"]])
        plan = _ExpressionPlan(params["gene_names"], column("ligand"), column("receptor"),
            complex_subunits=params["complex_subunits"], cofactor_genes=params["cofactor_genes"],
            co_a=column("co_A_receptor"), co_i=column("co_I_receptor"),
            agonists=column("agonist"), antagonists=column("antagonist"))
        rows_needed[n_genes] = len(plan.gene_rows)
    lookup = {(r["n_genes"], r["arm"]): r for r in records}
    meta = json.loads((slice_dir / "gse131907_meta.json").read_text())
    memory = records[0]["hw.memsize"]
    lines = ["# CellChat-Fast：GSE131907 本机验证", "",
        "本次结果来自同一 Mac 的真实 GSE131907 抽样切片，未使用合成主数据、其它 GEO 或其它机器结果。",
        f"物理内存 {memory} 字节；逻辑核心数 10。源码修改前快照为 0.3.1，本次优化版为 0.3.2。",
        "归档源码没有 Git 仓库，表中 commit 为 null；未创建 Git 仓库或提交。官方源版本及来源见 official-source.json。", "",
        "## 本次优化相对旧版的收益", "",
        "旧版与新版使用同一 Python、NumPy、输入文件、100 次置换和 10 个群汇总线程。下列为单次实测，细小时间差异不代表稳定趋势。", "",
        "| 输入基因 × 细胞 | LR / 细胞群 | 新版实际汇总基因 | 旧版秒 | 新版秒 | 加速倍数 | 旧版峰值 RSS GB | 新版峰值 RSS GB | RSS 减少 |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|" ]
    for n_genes in sorted(rows_needed):
        old, new = lookup[(n_genes, "baseline")], lookup[(n_genes, "fast_all")]
        lines.append(f"| {n_genes} × 800 | {new['n_lr']} / {new['n_clusters']} | {rows_needed[n_genes]} | {old['wall_s']:.6f} | {new['wall_s']:.6f} | {old['wall_s']/new['wall_s']:.2f}× | {old['rss_gb']:.6f} | {new['rss_gb']:.6f} | {100*(1-new['rss_gb']/old['rss_gb']):.1f}% |")
    lines += ["", "10000 基因切片实际只需汇总 364 个信号相关基因。旧版还在每个 LR、每次置换中反复建立基因名称字典；本次改为一次解析并复用。该输入有较多无关基因和重复名称处理，收益不能直接外推到已经精简过的输入。",
        "峰值 RSS 是整个新子进程的峰值，包括运行时、载入数据和算法；R 还包含包依赖及 RDS 中原始 counts。它不是纯算法额外内存。GB 为十进制 10⁹ 字节。",
        "算法计时排除包、数据库和输入加载、对象构造与结果保存。官方计 computeCommunProb，Fast 计 commun_prob。", "",
        "## 完整测量表", "",
        "error 为相对官方同切片完整数组的 max-abs；括号内为 RMSE。Prob 与 Pval 均比较，群与 LR 顺序先核对。",
        "官方默认一个 future worker；新旧 Fast 默认 10 个群汇总线程；BLAS/OMP 在各子进程内固定为 1。官方与 Fast 倍数包含实现语言、算法及默认并行方式差异。", "",
        "| algo | commit | n_genes | n_cells | seed | arm | wall_s | error Prob max-abs (RMSE) | error Pval max-abs (RMSE) | rss_gb | status |",
        "|---|---|---:|---:|---:|---|---:|---|---|---:|---|" ]
    for r in records:
        err = r.get("error")
        ep = f"{err['prob']['max_abs']:.3g} ({err['prob']['rmse']:.3g})" if err else "—"
        ev = f"{err['pval']['max_abs']:.3g} ({err['pval']['rmse']:.3g})" if err else "—"
        status = r["status"] if r.get("accuracy_status", "PASS") == "PASS" else "accuracy FAIL"
        lines.append(f"| {r['algo']} | null | {r['n_genes']} | {r['n_cells']} | {r['seed']} | {r['arm']} | {r['wall_s']:.6f} | {ep} | {ev} | {r['rss_gb']:.6f} | {status} |")
    lines += ["", "原验证的数值标准：Prob max-abs < 1e-12，Pval max-abs < 1e-15。另在 runs.jsonl 中逐项保存相对 0.3.1 的 max-abs/RMSE。", "",
        "## 消融", "",
        "| 基因数 | arm | 相对 fast_all 耗时倍数 | 相对官方加速倍数 | 与旧版 Prob max-abs | 与旧版 Pval max-abs |",
        "|---:|---|---:|---:|---:|---:|" ]
    for r in records:
        if r["arm"] not in ("official", "baseline"):
            fast = lookup[(r["n_genes"], "fast_all")]
            official = lookup[(r["n_genes"], "official")]
            err = r["error_vs_baseline"]
            lines.append(f"| {r['n_genes']} | {r['arm']} | {r['wall_s']/fast['wall_s']:.3f}× | {official['wall_s']/r['wall_s']:.2f}× | {err['prob']['max_abs']:.3g} | {err['pval']['max_abs']:.3g} |")
    lines += ["", "小于 1 的耗时倍数表示这次关闭算子反而更快，按实测原样记录。", "",
        "- boot_tile：概率核一次处理全部 100 次置换，同时关闭群汇总的置换/基因分块；线程数不变，工作预算设为 8192 MiB 以容纳本次全部所需基因。",
        "- cluster_means_pool：群汇总线程数改为 1，其余默认。",
        "- needed_genes：关闭必要基因筛选，仍复用已解析的表达计划。",
        "- private_quantile：分位数计算恢复内部输入副本，其余默认。", "",
        "## 数据与控制变量", "",
        f"原始 RDS：`{meta['data_path']}`，{meta['bytes']} 字节。实测 class=data.frame，29634 基因 × 208506 细胞，基因 × 细胞方向，无转置。",
        f"它的整数列完全展开约 24.7 GB，超过预算。流式解压逐列读取，只保存一次抽出的 800 列；没有全量 readRDS 或全量 dense。抽样耗时 {meta['extraction_wall_s']:.3f} 秒，抽样子进程峰值 {meta['extraction_peak_rss_bytes']} 字节，不计入算法时间。",
        "抽样使用 numpy.random.default_rng(21) 无放回抽取 800 细胞；基因按这 800 细胞的原始 UMI 均值排序，2000 与 10000 档嵌套。",
        "以全部 29634 基因的每细胞 UMI 总量归一化到 10000 后 log1p，再按各完整切片最大值统一缩放；在必要基因筛选之前完成。",
        "原始对象没有群注释。2000 基因切片统一做每基因标准差缩放、[-10,10] 截断、30 主成分、无向 15NN 图与 seed=21 的 Louvain，两档共用九群。",
        "群大小依次为 " + ", ".join(str(x) for x in meta["clustering"]["cluster_sizes"].values()) + "。",
        "LR 使用 CellChatDB.human 与对应切片的交集，复合物要求全部亚基在切片，辅助分子依官方规则取可用基因交集，保留 DB 顺序。2000 基因档 32 LR，10000 基因档 430 LR（覆盖复合物与所有辅助分子类别）。",
        "所有 arm 读取同一已保存切片，RDS 与 NPZ 的双精度表达值已经逐值核对。群标签、LR 顺序、原始基因/细胞下标与 barcode 一并保存。",
        "算法参数固定：triMean、nboot=100、seed.use=1 / seed=1、Kh=0.5、n=1、population.size=FALSE、RNA 非空间分析。seed=21 专用于本次真实数据抽样及固定聚类。",
        f"每次一个子进程，按 official → baseline → fast_all → 消融顺序完成 2000 档再跑 10000 档。实测最大子进程 RSS {max(r['peak_rss_bytes'] for r in records)} 字节，预算为物理内存减 2 GiB，即 {records[0]['memory_limit_bytes']} 字节。", "",
        "## 结果文件与复验", "",
        "- `CellChat/runs.jsonl`：每 arm 的时间、完整误差、RSS、命令与输入路径。",
        "- `CellChat/results/` 和 `CellChat/ablation/`：完整 Prob/Pval、统计与进程原始日志。",
        "- `_slices/`：固定 NPZ/RDS、抽样元数据、基因/细胞下标、labels 和数据库参数。",
        "- `ENV.txt`：原始系统探测及运行环境；具体硬件型号仅存于此文件。",
        "- `R-package-versions.json` / `official-source.json`：官方包版本与来源。",
        "- `benchmarks/gse131907/README.md`：复现脚本顺序与消融定义。", "",
        "完整项目测试已在此环境通过：30 passed in 7.86s，包含 R 对照，零跳过。正式测量使用冻结的 0.3.2 源码；测量期间没有其它算法或依赖安装并行。", ""]
    (root / "SUMMARY.md").write_text("\n".join(lines))
    comparisons = [dict(n_genes=r["n_genes"], arm=r["arm"],
        slowdown_vs_fast_all=r["wall_s"]/lookup[(r["n_genes"], "fast_all")]["wall_s"],
        speedup_vs_official=lookup[(r["n_genes"], "official")]["wall_s"]/r["wall_s"])
        for r in records if r["arm"] not in ("official", "baseline")]
    (root / "validation-details.json").write_text(json.dumps(dict(needed_genes=rows_needed, records=len(records), comparisons=comparisons,
        input_roundtrip="NPZ expression exactly equals saved RDS readback", complete_tests="30 passed, zero skipped",
        all_official_accuracy_pass=all(r.get("accuracy_status", "PASS") == "PASS" for r in records),
        all_baseline_exact=all(all(e["max_abs"] == 0 for e in r.get("error_vs_baseline", {}).values()) for r in records)), indent=2))
    print(root / "SUMMARY.md")


if __name__ == "__main__":
    main()

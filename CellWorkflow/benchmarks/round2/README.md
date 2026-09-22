# 第二轮：固定 800 细胞，旧 Fast 对照新 Fast

结论、完整范围和已知检查失败见[第二轮优化验证](../../../第二轮优化验证.md)。
旧代码为仓库 `adb0d82` 的独立导出目录，不通过安装不同版本污染同一 Python
进程。各脚本在新子进程内选取对应源码或独立 R library，输入沿用原文件。

| 脚本 | 工作负载 | 输出 |
|---|---|---|
| `benchmark_programs.py` | AMS + 已共享的 AUCell/ssGSEA/aREA | `results/programs.json` |
| `benchmark_celloracle.py` | 274 个真实先验目标 × 200 次抽样 | `results/celloracle.json` |
| `benchmark_tenifold.py` | 2000 基因 PCR；128 基因 CP、3KO、共享完整链 | `results/tenifold.json` |
| `benchmark_nichenet.py` | 800 细胞、四个细胞组、49 个观测响应集合 | `results/nichenet.json` |
| `benchmark_csomap.py` + `.R` | 800 细胞亲和矩阵及短程默认嵌入 | `results/csomap.json` |

每个脚本可用 `--help` 查看参数，JSON 保存实际参数、版本、路径和单次结果。
固定输入为 `gse131907_seed21_g2000_c800.npz`；使用其全部 800 细胞，网络小检查
只缩小基因范围。正式测量时不要并发运行其他基准或编译任务。三次新进程，
单线程，交替旧/新次序；当前机器上的亚秒/毫秒级差别需要结合范围阅读。

NicheNet/CSOmap 的额外准备：下载以下作者公开文件到仓库外的 resources 目录，
保留原文件名。程序不会替换缺失的真实先验为随机矩阵。

- [ligand_target_matrix_nsga2r_final.rds](https://zenodo.org/records/7074291/files/ligand_target_matrix_nsga2r_final.rds)
- [lr_network_human_21122021.rds](https://zenodo.org/records/7074291/files/lr_network_human_21122021.rds)

```sh
python CellWorkflow/benchmarks/round2/prepare_priors.py \
  --slice /path/to/gse131907_seed21_g2000_c800.npz \
  --resources /path/to/resources --output /path/to/prepared \
  --rscript /path/to/Rscript
python CellWorkflow/benchmarks/round2/benchmark_nichenet.py \
  --baseline /path/to/exported-adb0d82 --input /path/to/prepared/nichenet.npz \
  --arrays-dir /path/to/nichenet-arrays --output /path/to/nichenet.json
```

准备使用 Python NumPy 和 R jsonlite；评分使用 NumPy/SciPy/threadpoolctl。
CSOmap 要分别编译冻结基线和新源码，安装至两个独立 library；新源码先运行
`Rcpp::compileAttributes("CSOmap-Fast")`，随后 `R CMD INSTALL -l ...`。
需要 Rcpp/RcppEigen 和支持 OpenMP 的 C++ 工具链，不启用 fast-math。
本机编译额外使用 `-include exception -Wno-error=missing-template-arg-list-after-template-kw`，
构建日志在仓库外 `work/shared-optimization-round2/csomap-*-build.log`。

```sh
python CellWorkflow/benchmarks/round2/benchmark_csomap.py \
  --old-lib /path/to/Rlib-old --new-lib /path/to/Rlib-new \
  --rscript /path/to/Rscript --input /path/to/prepared/csomap.rds \
  --arrays-dir /path/to/csomap-arrays --output /path/to/csomap.json
```

CSOmap 工作者用 `Rprofmem` 记录亲和矩阵阶段的 R 分配量；驱动用 Unix `wait4`
记录整个子进程的峰值 RSS，包含嵌入和序列化。它与 Python 在序列化前采集的
RSS 范围不同。该驱动针对 Unix/macOS，未验证 Windows。

最初 CellOracle 版本实际慢约 4%，原记录保留于 `results/celloracle_attempt1.json`。
它用于记录失败尝试，不是最终可复现版本；最终代码的重复命令与数组路径见
`results/celloracle.json`。本轮没有增加文件哈希或新的门禁。

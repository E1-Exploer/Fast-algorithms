10 October 2026

Dear Editors,

Please consider our manuscript, “scLazy: computing only what is read — batching, blocking and reuse of intermediate results in single-cell analysis,” for Nature Biotechnology. It presents a framework that leaves each published estimator unchanged. The comparisons cover the scale ladders of 22 published algorithms.

In single-cell studies, one expression matrix is usually passed in turn through gene-set scoring, regulatory-activity estimation and network analysis. These methods were published and implemented separately. Each time the gene set is changed, or another method is called, a preparation that has a single definition is recomputed, and intermediate arrays that the estimator never reads are still materialised in full. Both costs grow with the size of the matrix. Adding memory only pays the cost in another place. It does not remove the repetition. The unit that can be reused is not the code, and it is not the array. It is the intermediate result that the formula actually reads. scLazy takes the quantity the formula actually reads as the unit of computation, and it leaves each published estimator unchanged.

The framework organises computation with four operations: batched evaluation, retention of only the summary statistics a formula requires, streaming and blocking, and reuse of intermediate results. All four are used on the condition that the estimator is not changed, and each has an explicit compatibility bound. A regression whose predictors or sampling indices differ does not enter the same batch. When the order of summation would change a sum of squares, the original summation is kept. When the formula must return a matrix in full, blocking does not shrink that matrix. Once the cell set, the gene order, the expression layer or the parameters change, the shared object ceases to be valid and is prepared again. Several methods may share one ranking, one standardisation or one network preparation, and each keeps its own tie handling and aggregation. The same compatibility rule applies to a method written later by a researcher or by an AI agent.

The speed-up is largest when one preparation is read many times. At 320 genes, scTenifoldNet is 71.61-fold and scTenifoldKnk is 59.93-fold. At 7,500 cells by 5,000 genes, those times fall from 36,960 s to 122.1 s and from 36,927 s to 18.65 s. In the other comparisons that keep the estimator unchanged and on which the rewrite is faster, the speed-up ranges from 1.27-fold to 226-fold. Sharing also lowers peak memory: after the expression ranking is shared, full sorts fall from 2,400 to 800. The manuscript states where this conclusion does not hold. In Figure 3, the PAGODA2 irlba path has a ratio of 0.26, so the original implementation is faster. On 6 of the 22 scale ladders the original implementation is faster, and in one of those six the early-stopping criterion itself changed. Outputs were checked against criteria fixed before the comparison. Kernel time and process wall-clock time are two separate measures, and the manuscript reports them separately. The wall clock is counted from the saved data snapshot. The framework does not claim that a reusable computational path can be discovered automatically, and the reported speed-up is not the time of a complete analysis that starts from raw sequencing data.

The timeliness of the work follows from the use of AI agents to write and run bioinformatics analyses. Agents are already used to write and run single-cell analysis code, but what they can produce is limited by the execution cost of the tools they call. An estimator that cannot be run to completion at atlas scale cannot be used by an agent as the basis for a judgment. Where the estimator is unchanged and the rewrite is faster, the cost of running these published methods falls by 1.27-fold to 226-fold. On five requests, with a list of the shared steps supplied, the agent executed the shared entry, and the output agreed with the per-method calls. More generally, writing into analysis tools the principle of organising computation by what the formula actually reads moves that computational constraint from the person running the method to the implementation.

The manuscript file is `manuscript/draft_zh.md`. It contains the methods, the results, the figures and legends, and the reference list. The English text follows each Chinese paragraph. Supplementary materials that are not core display items of the main text are listed in `manuscript/submission/SUPPLEMENTARY_INFORMATION.md`. Code and example documents are at https://github.com/E1-Exploer/Fast-algorithms.

Related manuscripts. The authors have no other related manuscript under consideration or accepted. The in-house lung adenocarcinoma expression matrix used for the performance tests has no GEO accession. It has not been used in another submission.

Prior discussion with a Nature Biotechnology editor. The authors have not previously discussed this manuscript with an editor at the journal.

Peer review. We are not requesting double-anonymized review. The corresponding authors and their primary affiliations are given on the first page of the manuscript. We are not suggesting reviewers, and we are not asking for any reviewer to be excluded.

This research was conducted independently by our team and is not part of a consortium project.

The manuscript has been prepared according to the journal’s guidelines, including a complete Declaration of Interests. We sincerely hope you find it suitable for peer review. We confirm that this manuscript has not been previously submitted to, published in, or accepted by any other journal. All authors have reviewed and approved the final version for submission. The authors declare no competing interests.

Thank you for your time and consideration. We look forward to hearing from you soon.

Sincerely,

Yongli Hou
Department of Immunology, School of Basic Medical Sciences
Air Force Medical University (The Fourth Military Medical University)
169 Changle West Road, Xincheng District, Xi'an, Shaanxi 710032, P.R. China
hylyt222qb@fmmu.edu.cn

Lihua Chen
Department of Immunology, School of Basic Medical Sciences
Air Force Medical University (The Fourth Military Medical University)
169 Changle West Road, Xincheng District, Xi'an, Shaanxi 710032, P.R. China
chenlh@fmmu.edu.cn

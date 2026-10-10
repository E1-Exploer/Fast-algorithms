10 October 2026

Dear Editors,

Please consider our manuscript, “scLazy: on-demand computation — batching, blocking and reuse of intermediate results in single-cell analysis,” for Nature Biotechnology.

In single-cell studies, the same expression matrix is used in turn for gene-set scoring, regulatory-activity estimation and network analysis. Published tools repeat the same data preparation each time the gene set is changed or another method is called, and they store many arrays that the estimator never reads. As the matrix grows, this cost increases sharply. Adding memory does not remove the repeated computation. scLazy does not alter the code of the original estimator. It takes the quantity the formula actually reads as the unit of computation.

The framework organises computation with four operations: batched evaluation, retention of only the summary statistics a formula requires, streaming and blocking, and reuse of intermediate results. These four operations apply only when the computation, the inputs and the statistical definition remain compatible. When they are not, the tasks are not merged. A regression whose predictors or sampling indices differ does not enter the same batch. When the order of summation would change a sum of squares, the original summation is kept. If the formula must return a matrix in full, blocking does not shrink that matrix. When the cell set, the gene order or the parameters change, the shared object is prepared again. Several methods may share one ranking, one standardisation or one network preparation. Later methods read that result and keep their own tie handling and aggregation. A method written later, by a researcher or by an AI agent, is checked by the same compatibility rule.

The gain is largest when one preparation is read many times. At 320 genes, scTenifoldNet is 71.61-fold and scTenifoldKnk is 59.93-fold. For 7,500 cells by 5,000 genes, the running time falls from 36,960 s to 122.1 s and from 36,927 s to 18.65 s. In the other tests that keep the original estimator and on which the rewrite is faster, the speed-up ranges from 1.27-fold to 226-fold. The same rule does not always shorten the time. In Figure 3, the PAGODA2 irlba path has a median ratio of only 0.26, so the official implementation is faster. At the largest shared test group, the official version is faster in 6 of 22 comparisons, and in one of those six the early-stopping criterion changed. Sharing the expression ranking reduces full sorts from 2,400 to 800. On five analysis requests the same preparation is reused and the repeated computation is merged. Kernel time and process wall-clock time are two separate layers. The wall clock is counted from the saved data snapshot. The manuscript records this execution. It does not claim that a plan can automatically identify a reusable path, and the time is not that of a complete analysis that starts from raw sequencing data.

The work should be of use to researchers who run these single-cell tools, to those who maintain the tools, and to researchers who now write analysis code with an AI agent. The contribution is faster evaluation of published methods, not a new biological assay.

The manuscript file is `manuscript/draft_zh.md`. It contains the methods, the results, the figures and legends, and the reference list. The English text follows each Chinese paragraph. Supplementary materials that are not core display items of the main text are listed in `manuscript/submission/SUPPLEMENTARY_INFORMATION.md`. Code and example documents are at https://github.com/E1-Exploer/Fast-algorithms.

Related manuscripts. The authors have no other related manuscript under consideration or accepted. The in-house lung adenocarcinoma expression matrix used for timing has no GEO accession. It has not been used in another submission.

Prior discussion with a Nature Biotechnology editor. The authors have not previously discussed this manuscript with an editor at the journal.

Peer review. We are not requesting double-anonymized review. The corresponding authors and their primary affiliations are given on the first page of the manuscript. We are not suggesting reviewers, and we are not asking for any reviewer to be excluded.

This research was conducted independently by our team and is not part of a consortium project.

The manuscript has been prepared according to the journal’s guidelines, including a complete Declaration of Interests. We sincerely hope you find it suitable for peer review. We confirm that this manuscript has not been previously submitted to, published in, or accepted by any other journal. All authors have reviewed and approved the final version for submission. All relevant ethics approvals and consent procedures were followed. The authors declare no competing interests.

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

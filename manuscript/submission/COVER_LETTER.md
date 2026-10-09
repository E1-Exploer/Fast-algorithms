9 October 2026

Dear Editors,

Please consider our manuscript, “scLazy: computing only what is read — batching, blocking and reuse of intermediate results in single-cell analysis,” for Nature Biotechnology.

Single-cell studies now run several published methods on one expression matrix: gene-set scores, regulatory activity and network or knockout analysis. Much of the time is spent repeating a preparation the formula will read again, or building an intermediate the published estimator never reads. scLazy keeps those published estimators and applies four operations: batched computation, retaining only the summary quantities a formula reads, blocked execution, and reuse of an intermediate result. The same preparation can then be shared across methods. On the comparisons in the manuscript, time ratios against the official implementations span 1.27 to 226, including 59.93-fold for scTenifoldKnk and 71.61-fold for scTenifoldNet at 320 genes. On the package README ladder at 7,500 cells by 5,000 genes, the scTenifoldKnk time falls from 36,927 s to 18.65 s. When an analysis plan is written from a natural-language request, the plan can select that shared preparation itself. We think this is appropriate for Nature Biotechnology because the journal’s readers already depend on these single-cell methods, and the change is in how those methods are evaluated rather than in a new biological assay.

The manuscript file is `manuscript/draft_zh.md`. It contains the methods, the results, the figures and legends, and the reference list. The English text follows each Chinese paragraph. Supplementary items that are not main display items are listed in `manuscript/submission/SUPPLEMENTARY_INFORMATION.md`. Code and workbooks are at https://github.com/E1-Exploer/Fast-algorithms.

Related manuscripts. The repository does not record another manuscript by the authors that is under consideration or in press. The in-house lung adenocarcinoma matrix used for timing has no GEO accession and is reserved for a later article, as stated in the manuscript. Please replace this paragraph if that statement is incomplete.

Prior discussion with a Nature Biotechnology editor. None is recorded.

Peer review. We are not requesting double-anonymized review. Names and affiliations are not yet on the manuscript; they are listed below for the editors and should be added to the manuscript file before submission. We are not suggesting or excluding reviewers.

Authors and affiliations. To be supplied by the authors. For each author give the name, the primary institution where most of the work was done, and, if needed, a current address. Mark the corresponding author and give an email address.

Corresponding author: [name, institution, email]

Sincerely,

[corresponding author]

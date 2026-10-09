9 October 2026

Dear Editors,

Please consider our manuscript, “scLazy: computing only what is read — batching, blocking and reuse of intermediate results in single-cell analysis,” for Nature Biotechnology.

Single-cell studies pass one expression matrix through gene-set scoring, regulatory-activity estimation and network analysis. Inside the published functions, the same preparation is recomputed for every gene set or every method, and arrays are stored that the estimator never reads. Those costs grow with the matrix. Adding memory does not remove the repetition. scLazy leaves each published estimator unchanged and makes the quantity the formula reads the unit of computation.

Four operations organise that computation: batched evaluation, retention of only the summaries a formula reads, streaming and blocking, and reuse of an intermediate result. Each is valid only while the operation, the inputs and the statistical definition stay compatible. When they do not, the objects are not merged: a regression with different predictors or sampling indices stays out of the batch, a sum of squares that would change with order keeps the original summation, a matrix the formula returns in full is not made smaller by blocking, and a shared object is prepared again once the cells, the gene order or the parameters change. Across methods, one ranking, one standardisation or one network preparation is computed once. Later methods read it and keep their own tie handling and aggregation. A method written afterwards, by a researcher or by an agent, is checked by the same rule.

The gain is largest where one preparation is read many times. At 320 genes, scTenifoldNet is 71.61-fold and scTenifoldKnk is 59.93-fold. At 7,500 cells by 5,000 genes, those times fall from 36,960 s to 122.1 s and from 36,927 s to 18.65 s. Other comparisons that keep the estimator and on which the rewrite is faster span 1.27- to 226-fold. The rule does not always shorten time. In Figure 3 the PAGODA2 irlba path has a median ratio of 0.26, so the official implementation is faster, and at the largest shared rung 6 of 22 ladders are official-faster, one because the early-stopping quantity changed. Sharing one expression ranking reduces full sorts from 2,400 to 800. On five requests the shared entry ran and the repeated preparation was merged. Kernel time and process wall clock are separate layers, and the wall clock starts from a saved slice. The manuscript records that execution. It does not show that a plan found the sharing by itself, and it is not the time of an analysis that starts from raw data.

The result should interest readers who run these methods, readers who maintain the implementations, and readers whose analysis code is now written by an agent. The contribution is how published methods are evaluated, not a new biological assay.

The manuscript file is `manuscript/draft_zh.md`. It contains the methods, the results, the figures and legends, and the reference list. The English text follows each Chinese paragraph. Supplementary items that are not main display items are listed in `manuscript/submission/SUPPLEMENTARY_INFORMATION.md`. Code and workbooks are at https://github.com/E1-Exploer/Fast-algorithms.

Related manuscripts. The authors have no related manuscript under consideration or in press. The in-house lung adenocarcinoma matrix used for timing has no GEO accession. It is not part of another submission.

Prior discussion with a Nature Biotechnology editor. The authors have not discussed this manuscript with an editor at the journal.

Peer review. We are not requesting double-anonymized review. The corresponding authors and their primary affiliation are given on the first page of the manuscript. We are not suggesting reviewers, and we are not asking for anyone to be excluded.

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

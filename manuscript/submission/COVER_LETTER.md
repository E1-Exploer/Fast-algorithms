9 October 2026

Dear Editors,

Please consider our manuscript, “scLazy: computing only what is read — batching, blocking and reuse of intermediate results in single-cell analysis,” for Nature Biotechnology.

Language agents that write and run analysis code are now part of bioinformatics practice. Maintaining the published tools is part of the same problem: a faster implementation still has to compute the published estimator. Single-cell studies run several of those methods on one expression matrix, and much of the time is spent repeating a preparation the formula will read again, or building an intermediate the estimator never reads. scLazy keeps the published estimators and applies four operations: batched computation, retaining only the summary quantities a formula reads, blocked execution, and reuse of an intermediate result. A skill states which intermediate steps in a plan share a definition. The shared plan calls that preparation once, before the later methods run, and those methods read it. On five requests the shared entry was executed, and instrumented counts show that the repeated preparation was merged. Four requests have shorter scoring-kernel times, by 1.16–9.36 times; the light moment subset is 0.88 times. Process wall clock measured from the saved slice, excluding model inference and tool dispatch, is shorter for the shared plan than for separate calls (A/B 1.06–3.50) and shorter than the sequential official process. That is less time spent waiting on repeated preparation in these requests. It is not the wall time of an analysis that starts from raw data. The manuscript does not include the model version, the request text, the skill text or the generated plans, so it does not show that a plan found the sharing by itself. In Figure 3, the kernel-time ratios on which the rewrite is faster run from 1.27 to 226. The PAGODA2 irlba path is included in that figure. Its median ratio is 0.26 (0.24–0.28), so the official implementation is faster. At the largest rung completed on both sides, the rewrite is faster on 16 of 22 scale ladders, with ratios 1.03–156. The other 6 are official-faster, and GRNBoost2 among them uses a different early-stopping quantity. At 320 genes, scTenifoldKnk is 59.93-fold and scTenifoldNet is 71.61-fold. On the package README ladder at 7,500 cells by 5,000 genes, the scTenifoldKnk time falls from 36,927 s to 18.65 s. We think the work suits the journal’s readership. That readership includes groups who run these published single-cell methods and groups who maintain the implementations. The change is in how those methods are evaluated, not in a new biological assay.

The manuscript file is `manuscript/draft_zh.md`. It contains the methods, the results, the figures and legends, and the reference list. The English text follows each Chinese paragraph. Supplementary items that are not main display items are listed in `manuscript/submission/SUPPLEMENTARY_INFORMATION.md`. Code and workbooks are at https://github.com/E1-Exploer/Fast-algorithms.

Related manuscripts. The authors have no related manuscript under consideration or in press. The in-house lung adenocarcinoma matrix used for timing has no GEO accession. It is not part of another submission.

Prior discussion with a Nature Biotechnology editor. The authors have not discussed this manuscript with an editor at the journal.

Peer review. We are not requesting double-anonymized review. Author names and primary affiliations therefore belong in the manuscript file. They have not yet been supplied, and this letter does not take their place. We are not suggesting reviewers, and we are not asking for anyone to be excluded.

Sincerely,

[corresponding author]

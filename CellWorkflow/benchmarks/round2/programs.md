# Gene-set preparation on the fixed 800-cell slice

The comparison uses the exported old Fast implementation at `adb0d82` and
the current implementation. Both run AddModuleScore and the already shared
AUCell/ssGSEA/VIPER bundle on the same 2,000 genes and 800 cells, seed 21.
This is an additional improvement over the previous shared-ranking work;
it is not another claim of eliminating three independent sorts.

Three fresh processes per arm, alternating arm order, one CPU thread,
49 matched Hallmark sets, 21 DoRothEA regulators, and 64-cell rank blocks:

| Measurement | Old Fast | Prepared Fast |
|---|---:|---:|
| Median combined calculation | 0.16617 s | 0.11498 s |
| Median AddModuleScore stage | 0.05088 s | 0.01855 s |
| Median shared ranking/scoring stage | 0.11530 s | 0.09646 s |
| Median whole-process peak RSS | 194.52 MiB | 126.39 MiB |

The combined calculation is 1.45 times faster in this experiment. Stage
medians need not sum to the combined median. RSS is sampled after scoring
and before serialization; it includes the runtime, imports, input and output
arrays, and is not an isolated algorithm workspace measurement. Timing
includes each arm's preparation and the lightweight work counters, and
excludes imports, common data/AreaPlan preparation and output serialization.

Measured work per run:

| Work | Old Fast | Prepared Fast |
|---|---:|---:|
| AUCell member preparation | 13 | 1 |
| ssGSEA set preparation | 13 | 1 |
| AddModuleScore bin-pool scans | 1,809 | 24 |
| ssGSEA values passed into the rank-weight transform | 1,447,200 | 721,600 |
| Complete gene vectors sorted | 800 | 800 |

AUCell stores 1,809 actual members instead of 5,978 padded positions.
ssGSEA transforms the 902-gene union before reducing individual sets. AMS
keeps the same per-feature random-draw sequence and samples 49 final control
sets, then evaluates fixed feature/control memberships together. Both arms
produced exactly the same saved controls and all five score arrays in this
dataset. The general APIs permit tiny floating-point summation differences;
new unit tests also cover duplicate members, unequal set lengths, empty
controls and unchanged overlap rules.

The ordinary NumPy paths were exercised here; Numba is absent from this
runtime. The optional Numba AUCell implementation uses the same actual-length
offsets, but its compilation was not tested in this environment.

Run `benchmark_programs.py` using the Python executable recorded in
`results/programs.json`; the full argument list is stored in its `reproduce`
field. Arrays are stored outside the repository under
`outputs/shared-optimization-round2/programs`.

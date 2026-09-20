# Third-party notices

`vendor/Geary.cpp` is copied without modification from:

- Project: YosefLab/VISION
- Commit: `0de1c08ec06100a6831684ba62ec4202772e7b90`
- Source: <https://github.com/YosefLab/VISION/blob/0de1c08ec06100a6831684ba62ec4202772e7b90/src/Geary.cpp>
- License: MIT; complete upstream text in `vendor/VISION-LICENSE`.
- Copyright: (c) 2018, Matt Jones.

The source is included solely to run the actual upstream baseline and check the
prototype's numerical output. The Python implementation is a separate expression
of the same statistic through a shared sparse graph; it is not the complete
VISION package. Statistical semantics and average-rank preprocessing were checked
against the same revision's `R/methods-Signature.R` and `R/Projections.R`.

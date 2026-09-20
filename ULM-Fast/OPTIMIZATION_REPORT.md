# ULM-Fast optimization report

## 0.1.0

### Reference defect

decoupler already vectorises ULM. This package freezes that Φ as a
standalone kernel (no AnnData / OmniPath) so it can sit next to the
other Fast packages.

### Algorithm change

Same `_cov` / `_cor` / `_tval` identities (A+B). Shared `adj` (D).

### Validation

Matches `scipy.stats.linregress` t of the slope on a single source;
internal algebra copied from decoupler `_ulm.py`.

### Limitations

Not PROGENy (plain `mat @ W`). Not mlm. Network download is out of scope.

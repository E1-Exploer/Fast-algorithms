from __future__ import annotations

import numpy as np

from cistargetfast import cistarget_auc_nes, derive_rank_cutoff, recovery_auc


def test_cutoff_matches_ctxcore():
    assert derive_rank_cutoff(0.05, 1000) == int(round(0.05 * 1000)) - 1
    assert derive_rank_cutoff(0.05, 20000) == 999


def test_auc_closed_form_matches_recovery_curve():
    rng = np.random.default_rng(0)
    n_feat, n_hit, total = 12, 8, 500
    rankings = rng.integers(0, total, size=(n_feat, n_hit))
    weights = rng.random(n_hit) + 0.1
    cutoff = derive_rank_cutoff(0.05, total)
    auc = recovery_auc(rankings, weights, total_genes=total, auc_threshold=0.05)

    max_auc = float(cutoff + 1) * weights.sum()
    naive = np.empty(n_feat)
    for i in range(n_feat):
        rccs = np.zeros(cutoff)
        for g in range(n_hit):
            r = int(rankings[i, g])
            if r < cutoff:
                rccs[r:] += weights[g]
        naive[i] = rccs.sum() / max_auc
    np.testing.assert_allclose(auc, naive, rtol=0, atol=1e-12)


def test_nes_is_zscore_of_auc():
    rng = np.random.default_rng(1)
    rankings = rng.integers(0, 200, size=(30, 5))
    weights = np.ones(5)
    out = cistarget_auc_nes(rankings, weights, total_genes=400, auc_threshold=0.05)
    z = (out.auc - out.auc.mean()) / out.auc.std()
    np.testing.assert_allclose(out.nes, z)
    np.testing.assert_allclose(out.nes.mean(), 0.0, atol=1e-12)

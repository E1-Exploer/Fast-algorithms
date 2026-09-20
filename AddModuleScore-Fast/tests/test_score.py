from __future__ import annotations

import numpy as np
import pytest

from addmodulescorefast import (
    add_module_score,
    cut_number,
    module_score_from_indices,
    sample_control_genes,
)


def test_cut_number_matches_r_when_available():
    import shutil
    import subprocess

    rscript = shutil.which("Rscript")
    if rscript is None:
        pytest.skip("Rscript not on PATH")
    x = np.linspace(0.1, 5.0, 48)
    proc = subprocess.run(
        [
            rscript,
            "--vanilla",
            "-e",
            "x <- seq(0.1, 5, length.out=48); "
            "b <- quantile(x, seq(0, 1, length.out=9), names=FALSE); "
            "cat(as.integer(cut(x, b, include.lowest=TRUE, right=FALSE, labels=FALSE)), sep='\\n')",
        ],
        capture_output=True,
        text=True,
        check=False,
    )
    if proc.returncode != 0:
        pytest.skip(proc.stderr[:400])
    r_bins = np.array(
        [int(v) for v in proc.stdout.strip().splitlines() if v.strip()],
        dtype=np.intp,
    )
    py_bins = cut_number(x, 8) + 1  # R cut labels are 1-based
    np.testing.assert_array_equal(py_bins, r_bins)


def test_score_is_mean_difference():
    rng = np.random.default_rng(0)
    x = rng.random((30, 12))
    feat = np.array([0, 1, 2])
    ctrl = np.array([3, 4, 5, 6])
    got = module_score_from_indices(x, feat, ctrl)
    want = x[:, feat].mean(axis=1) - x[:, ctrl].mean(axis=1)
    np.testing.assert_allclose(got, want)


def test_unique_controls_are_the_sufficient_set():
    rng = np.random.default_rng(2)
    bins = np.repeat(np.arange(4), 8)  # 32 genes, 4 bins of 8
    feat = np.array([0, 1])
    gen = np.random.default_rng(9)
    ctrl = sample_control_genes(feat, bins, ctrl=3, rng=gen)
    assert ctrl.size == np.unique(ctrl).size
    assert np.all(bins[ctrl] == bins[0])  # both features in bin 0


def test_add_module_score_shape_and_repro():
    rng = np.random.default_rng(4)
    x = rng.normal(size=(50, 240))  # 24 bins × 10 genes; ctrl=5
    sets = [np.array([0, 1, 2]), np.array([10, 11])]
    a = add_module_score(x, sets, nbin=24, ctrl=5, seed=1)
    b = add_module_score(x, sets, nbin=24, ctrl=5, seed=1)
    np.testing.assert_allclose(a, b)
    assert a.shape == (50, 2)


def test_fixed_controls_skip_sampling():
    rng = np.random.default_rng(0)
    x = rng.random((20, 30))
    feat = [np.array([0, 1]), np.array([2])]
    ctrl = [np.array([5, 6, 7]), np.array([8, 9])]
    got = add_module_score(x, feat, control_indices=ctrl, nbin=6, ctrl=2, seed=0)
    want0 = module_score_from_indices(x, feat[0], ctrl[0])
    want1 = module_score_from_indices(x, feat[1], ctrl[1])
    np.testing.assert_allclose(got[:, 0], want0)
    np.testing.assert_allclose(got[:, 1], want1)

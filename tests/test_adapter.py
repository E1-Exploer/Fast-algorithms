from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

from celloraclefast import cuda_available, fit_genes_fast


def make_mock_net():
    rng = np.random.RandomState(3)
    genes = ["A", "B", "C", "D", "E"]
    gem = pd.DataFrame(
        rng.normal(size=(80, len(genes))).astype(np.float32), columns=genes
    )
    scaled = gem / gem.std(axis=0, ddof=0)
    return SimpleNamespace(
        gem=gem,
        gem_standerdized=scaled.astype(np.float32),
        TFdict={
            "A": ["A", "B", "C", "D"],
            "B": ["A", "B", "C", "E"],
        },
        cellstate=None,
        all_genes=np.asarray(genes),
        fitted_genes=[],
        failed_genes=[],
        stats_dict={},
        coefs_dict={},
    )


def test_adapter_mutates_celloracle_attributes_cpu():
    net = make_mock_net()
    report = fit_genes_fast(
        net,
        target_genes=["A", "B"],
        bagging_number=9,
        backend="cpu",
        n_jobs=1,
        save_coefs=True,
        verbose=False,
    )
    assert report.fitted_genes == 2
    assert report.cpu_genes == 2
    assert set(net.stats_dict) == {"A", "B"}
    assert set(net.coefs_dict) == {"A", "B"}
    assert list(net.stats_dict["A"].columns) == ["coef_mean", "coef_abs", "p", "-logp"]
    assert "A" not in net.stats_dict["A"].index


@pytest.mark.skipif(not cuda_available(), reason="CUDA unavailable")
def test_adapter_gpu_matches_cpu():
    cpu = make_mock_net()
    gpu = make_mock_net()
    fit_genes_fast(
        cpu,
        target_genes=["A", "B"],
        bagging_number=21,
        backend="cpu",
        n_jobs=1,
        save_coefs=True,
        verbose=False,
    )
    report = fit_genes_fast(
        gpu,
        target_genes=["A", "B"],
        bagging_number=21,
        backend="gpu",
        bag_batch_size=7,
        target_batch_size=2,
        save_coefs=True,
        verbose=False,
    )
    assert report.gpu_genes == 2
    for gene in ("A", "B"):
        pd.testing.assert_frame_equal(
            gpu.coefs_dict[gene],
            cpu.coefs_dict[gene],
            check_exact=False,
            atol=2e-6,
            rtol=2e-6,
        )
        pd.testing.assert_frame_equal(
            gpu.stats_dict[gene],
            cpu.stats_dict[gene],
            check_exact=False,
            atol=2e-5,
            rtol=2e-5,
        )

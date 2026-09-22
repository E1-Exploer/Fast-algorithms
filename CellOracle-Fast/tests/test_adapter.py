from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

from celloraclefast import cuda_available, fit_genes_fast
from celloraclefast import bagging_ridge_cpu, stats_from_coefficients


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


@pytest.mark.parametrize("scaling", [False, True])
@pytest.mark.parametrize("batch_size", [1, 2, 8])
def test_adapter_batches_match_individual_fits(scaling, batch_size):
    net = make_mock_net()
    net.TFdict.update({"C": ["A", "D"], "D": ["A", "B", "C"], "E": ["E"]})
    net.cellstate = pd.DataFrame({"state": np.linspace(-1, 1, len(net.gem))})
    net.gem["state"] = net.cellstate["state"].astype(np.float32)
    net.gem_standerdized["state"] = net.gem["state"]
    expected = {}
    for target in ["A", "B", "C", "D"]:
        regulators = list(set(net.TFdict[target]).intersection(list(net.gem.columns)))
        if target in regulators:
            regulators.remove(target)
        names = regulators + list(net.cellstate.columns)
        frame = net.gem_standerdized if scaling else net.gem
        coefficients = bagging_ridge_cpu(
            frame[names].values, net.gem[target].values, feature_names=names,
            n_estimators=7, n_jobs=1,
        )
        selected = list(set(regulators).intersection(coefficients.columns.values))
        expected[target] = coefficients[selected]
    report = fit_genes_fast(
        net, bagging_number=7, backend="cpu", n_jobs=2,
        target_batch_size=batch_size, scaling=scaling, save_coefs=True, verbose=False,
    )
    assert report.cpu_genes == 4
    assert net.failed_genes == ["E"]
    for target, coefficients in expected.items():
        observed = net.coefs_dict[target]
        assert list(observed.columns) == list(coefficients.columns)
        np.testing.assert_allclose(
            observed.to_numpy(),
            coefficients.to_numpy(),
            atol=2e-5,
            rtol=2e-5,
            equal_nan=True,
        )
        np.testing.assert_allclose(
            net.stats_dict[target].to_numpy(),
            stats_from_coefficients(coefficients).to_numpy(),
            atol=2e-4,
            rtol=2e-4,
            equal_nan=True,
        )


def test_adapter_releases_batch_arrays_and_unsaved_coefficients(monkeypatch):
    import weakref
    import celloraclefast.adapter as adapter

    net = make_mock_net()
    net.TFdict.update({"C": ["A", "D"], "D": ["A", "B", "C"]})
    previous_arrays = []
    previous_coefficients = []
    calls = []

    def fit_batch(X, y, *, feature_names, **kwargs):
        # Previous chunks must be dead before another chunk is fitted.
        assert all(ref() is None for ref in previous_arrays)
        assert all(ref() is None for ref in previous_coefficients)
        calls.append(len(X))
        assert len(X) <= 2
        previous_arrays[:] = [weakref.ref(matrix) for matrix in X]
        outputs = [pd.DataFrame(np.tile([-1.0, 0.0, 1.0], (len(names), 1)).T,
                                columns=names)
                   for names in feature_names]
        previous_coefficients[:] = [weakref.ref(out) for out in outputs]
        return [stats_from_coefficients(out) for out in outputs] if kwargs.get("summary_only") else outputs

    monkeypatch.setattr(adapter, "bagging_ridge_cpu_many", fit_batch)
    report = fit_genes_fast(
        net, backend="cpu", target_batch_size=2, save_coefs=False, verbose=False
    )
    assert calls == [2, 2]
    assert report.cpu_genes == 4
    assert len(net.stats_dict) == 4
    assert net.coefs_dict == {}
    assert all(ref() is None for ref in previous_arrays + previous_coefficients)


def test_batched_auto_gpu_failure_falls_back_to_cpu(monkeypatch):
    import celloraclefast.adapter as adapter

    expected = make_mock_net()
    observed = make_mock_net()
    fit_genes_fast(expected, backend="cpu", n_jobs=1, bagging_number=5,
                   save_coefs=True, verbose=False)
    monkeypatch.setattr(adapter, "select_backend", lambda *a, **k: SimpleNamespace(selected="gpu"))

    def unavailable(*args, **kwargs):
        raise RuntimeError("simulated GPU failure")

    monkeypatch.setattr(adapter, "bagging_ridge_gpu_many", unavailable)
    with pytest.warns(RuntimeWarning, match="falling back to sklearn"):
        report = fit_genes_fast(
            observed, backend="auto", n_jobs=1, bagging_number=5,
            target_batch_size=1, save_coefs=True, verbose=False,
        )
    assert report.cpu_genes == 2
    assert report.gpu_genes == 0
    for gene in expected.coefs_dict:
        pd.testing.assert_frame_equal(observed.coefs_dict[gene], expected.coefs_dict[gene],
                                      check_exact=True)


def test_later_batch_fit_failure_does_not_publish_partial_results(monkeypatch):
    import celloraclefast.adapter as adapter

    net = make_mock_net()
    fit = adapter.bagging_ridge_cpu_many
    calls = 0

    def fail_second(*args, **kwargs):
        nonlocal calls
        calls += 1
        if calls == 2:
            raise ValueError("invalid later target")
        return fit(*args, **kwargs)

    monkeypatch.setattr(adapter, "bagging_ridge_cpu_many", fail_second)
    with pytest.raises(ValueError, match="invalid later target"):
        fit_genes_fast(net, backend="cpu", n_jobs=1, bagging_number=3,
                       target_batch_size=1, save_coefs=True, verbose=False)
    assert net.fitted_genes == []
    assert net.stats_dict == {}
    assert net.coefs_dict == {}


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

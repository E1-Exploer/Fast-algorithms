import os
import subprocess
from pathlib import Path

import numpy as np
import pytest

from wgcnafast import tom_similarity

from conftest import RSCRIPT as Rscript, TMP


def _random_adj(n=24, seed=3, signed=False):
    rng = np.random.default_rng(seed)
    raw = rng.uniform(-0.2 if signed else 0.0, 1.0, size=(n, n))
    raw = 0.5 * (raw + raw.T)
    np.fill_diagonal(raw, 1.0)
    return np.clip(raw, -1.0 if signed else 0.0, 1.0)


def _tom_v1(
    adj,
    tom_type="unsigned",
    tom_denom="min",
    suppress_tom_for_zero_adjacencies=False,
    suppress_negative_tom=False,
):
    """Frozen 0.1.0 allocating implementation for exact regression."""
    adjacency = np.array(adj, dtype=np.float64, copy=True, order="C")
    adjacency[np.isnan(adjacency)] = 0.0
    np.fill_diagonal(adjacency, 1.0)
    connectivity = np.abs(adjacency).sum(axis=0)
    gram = adjacency @ adjacency.T
    denom_base = (
        np.minimum.outer(connectivity, connectivity)
        if tom_denom == "min"
        else 0.5 * np.add.outer(connectivity, connectivity)
    )
    form2 = tom_type.endswith(" 2")
    family = tom_type.replace(" 2", "")
    if family == "unsigned":
        denom = denom_base - adjacency
        if form2:
            ratio = np.divide(
                gram - 2.0 * adjacency,
                denom - 1.0,
                out=np.zeros_like(gram),
                where=denom > 1.0,
            )
            tom = 0.5 * (adjacency + ratio)
        else:
            tom = np.divide(
                gram - adjacency,
                denom,
                out=np.zeros_like(gram),
                where=denom != 0.0,
            )
    else:
        denom = denom_base - np.abs(adjacency)
        if form2:
            ratio = np.divide(
                gram - 2.0 * adjacency,
                denom - 1.0,
                out=np.zeros_like(gram),
                where=denom > 1.0,
            )
            mixed = adjacency + ratio
            tom = 0.5 * np.abs(mixed) if family == "signed" else 0.5 * mixed
        else:
            raw = gram - adjacency
            if family == "signed":
                raw = np.abs(raw)
            tom = np.divide(
                raw, denom, out=np.zeros_like(gram), where=denom != 0.0
            )
        if suppress_tom_for_zero_adjacencies:
            tom = np.where(adjacency > 0.0, tom, 0.0)
        if family == "signed Nowick" and suppress_negative_tom:
            tom = np.where(tom < 0.0, 0.0, tom)
    np.fill_diagonal(tom, 1.0)
    return tom


def test_unsigned_matches_closed_form():
    adj = _random_adj()
    tom = tom_similarity(adj, tom_type="unsigned")
    assert tom.shape == adj.shape
    np.testing.assert_allclose(np.diag(tom), 1.0)
    assert np.all(tom >= -1e-12)


@pytest.mark.parametrize(
    "tom_type",
    [
        "unsigned",
        "signed",
        "signed Nowick",
        "unsigned 2",
        "signed 2",
        "signed Nowick 2",
    ],
)
@pytest.mark.parametrize("tom_denom", ["min", "mean"])
def test_inplace_kernel_is_exactly_v1(tom_type, tom_denom):
    adjacency = _random_adj(31, seed=27, signed=True)
    adjacency[np.abs(adjacency) < 0.15] = 0.0
    adjacency[2, 5] = np.nan
    original = adjacency.copy()
    expected = _tom_v1(
        adjacency,
        tom_type=tom_type,
        tom_denom=tom_denom,
        suppress_tom_for_zero_adjacencies=True,
        suppress_negative_tom=True,
    )
    actual = tom_similarity(
        adjacency,
        tom_type=tom_type,
        tom_denom=tom_denom,
        suppress_tom_for_zero_adjacencies=True,
        suppress_negative_tom=True,
    )
    np.testing.assert_array_equal(actual, expected)
    np.testing.assert_array_equal(adjacency, original)


def test_threadpool_denom_matches_serial():
    adjacency = _random_adj(80, seed=31, signed=True)
    serial = tom_similarity(adjacency, n_jobs=1)
    pooled = tom_similarity(adjacency, n_jobs=None)
    np.testing.assert_array_equal(serial, pooled)
    from wgcnafast import tom_threadpool_workers

    assert tom_threadpool_workers(80) >= 1
    assert tom_threadpool_workers(80) <= 80


def test_isolated_nodes_and_zero_denominators():
    adjacency = np.zeros((5, 5))
    np.testing.assert_array_equal(
        tom_similarity(adjacency), _tom_v1(adjacency)
    )
    np.testing.assert_array_equal(
        tom_similarity(adjacency, tom_type="unsigned 2"),
        _tom_v1(adjacency, tom_type="unsigned 2"),
    )


@pytest.mark.parametrize("workers", [1, 3])
@pytest.mark.parametrize("tom_denom", ["min", "mean"])
@pytest.mark.parametrize("tom_type", [
    "unsigned", "signed", "signed Nowick", "unsigned 2", "signed 2", "signed Nowick 2",
])
def test_shared_scratch_tiles_preserve_all_families(workers, tom_denom, tom_type):
    adjacency = _random_adj(67, seed=12, signed=True)[::-1, ::-1]
    adjacency[np.abs(adjacency) < 0.1] = 0.0
    adjacency[4, 9] = np.nan
    original = adjacency.copy()
    adjacency.setflags(write=False)
    for suppress in (False, True):
        options = dict(tom_type=tom_type, tom_denom=tom_denom,
                       suppress_tom_for_zero_adjacencies=suppress,
                       suppress_negative_tom=suppress)
        expected = _tom_v1(adjacency, **options)
        actual = tom_similarity(adjacency, n_jobs=workers,
                                working_memory_mb=0.005, **options)
        np.testing.assert_array_equal(actual, expected)
    np.testing.assert_array_equal(adjacency, original)


def test_normalization_blocks_share_memory_budget(monkeypatch):
    from wgcnafast import tom as module

    lengths = []
    original = module._normalise_block

    def record(*args):
        lengths.append(args[-1] - args[-2])
        return original(*args)

    monkeypatch.setattr(module, "_normalise_block", record)
    tom_similarity(_random_adj(100), n_jobs=2, working_memory_mb=0.04)
    assert max(lengths) <= int(0.04 * 1024 * 1024) // (2 * 100 * 32)
    assert sum(lengths) == 100


@pytest.mark.skipif(not Path(Rscript).is_file(), reason="R WGCNA missing")
@pytest.mark.parametrize(
    "tom_type,signed",
    [
        ("unsigned", False),
        ("signed", True),
        ("signed Nowick", False),
        ("unsigned 2", False),
        ("signed 2", False),
    ],
)
def test_matches_wgcna_174(tom_type, signed):
    adj = _random_adj(20, seed=9, signed=signed)
    TMP.mkdir(parents=True, exist_ok=True)
    x_path = TMP / "wgcna_adj.csv"
    y_path = TMP / "wgcna_tom.csv"
    np.savetxt(x_path, adj, delimiter=",")
    code = f"""
    suppressPackageStartupMessages(library(WGCNA))
    A <- as.matrix(read.csv('{x_path}', header=FALSE))
    tom <- TOMsimilarity(A, TOMType='{tom_type}', TOMDenom='min', verbose=0)
    write.csv(tom, '{y_path}', row.names=FALSE)
    """
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = "2"
    subprocess.run(
        [Rscript, "--vanilla", "-e", code],
        check=True,
        timeout=60,
        env=env,
        capture_output=True,
        text=True,
    )
    r_tom = np.loadtxt(y_path, delimiter=",", skiprows=1)
    py = tom_similarity(adj, tom_type=tom_type, tom_denom="min")
    max_abs = float(np.max(np.abs(py - r_tom)))
    assert max_abs < 1e-12, (tom_type, max_abs)

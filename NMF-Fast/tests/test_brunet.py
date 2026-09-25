"""Brunet updates against NMF:::nmf_update.brunet_R."""

from __future__ import annotations

import os
import subprocess
import tempfile
from pathlib import Path

import numpy as np

from nmffast import brunet, brunet_update, nndsvd

RSCRIPT = os.environ.get("RSCRIPT", "/root/data/conda_envs/r453/bin/Rscript")


def test_tiled_update_matches_full_gemm():
    rng = np.random.default_rng(0)
    v = rng.random((40, 25))
    w, h = nndsvd(v, 4, backend="full", densify="average")
    w_full, h_full = brunet_update(v, w.copy(), h.copy())
    w_tile, h_tile = brunet_update(v, w.copy(), h.copy(), tile=7)
    np.testing.assert_allclose(w_tile, w_full, atol=1e-10, rtol=1e-10)
    np.testing.assert_allclose(h_tile, h_full, atol=1e-10, rtol=1e-10)


def test_brunet_matches_r_reference_updates():
    rng = np.random.default_rng(1)
    v = rng.random((30, 18))
    w0, h0 = nndsvd(v, 3, backend="full", densify="average")
    n_iter = 30
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        np.savetxt(root / "V.csv", v, delimiter=",")
        np.savetxt(root / "W.csv", w0, delimiter=",")
        np.savetxt(root / "H.csv", h0, delimiter=",")
        script = root / "brunet.R"
        script.write_text(
            f"""
            suppressPackageStartupMessages(library(NMF))
            V <- as.matrix(read.csv('{root / "V.csv"}', header=FALSE))
            W <- as.matrix(read.csv('{root / "W.csv"}', header=FALSE))
            H <- as.matrix(read.csv('{root / "H.csv"}', header=FALSE))
            fit <- nmfModel(W=W, H=H)
            for (i in seq_len({n_iter})) {{
              fit <- NMF:::nmf_update.brunet_R(i, V, fit)
            }}
            write.csv(basis(fit), '{root / "Wr.csv"}', row.names=FALSE)
            write.csv(coef(fit), '{root / "Hr.csv"}', row.names=FALSE)
            """
        )
        subprocess.run([RSCRIPT, "--vanilla", str(script)], check=True, capture_output=True, text=True)
        wr = np.loadtxt(root / "Wr.csv", delimiter=",", skiprows=1)
        hr = np.loadtxt(root / "Hr.csv", delimiter=",", skiprows=1)
    w, h, done = brunet(v, 3, n_iter=n_iter, init=(w0, h0))
    assert done == n_iter
    np.testing.assert_allclose(w, wr, atol=1e-8, rtol=1e-7)
    np.testing.assert_allclose(h, hr, atol=1e-8, rtol=1e-7)

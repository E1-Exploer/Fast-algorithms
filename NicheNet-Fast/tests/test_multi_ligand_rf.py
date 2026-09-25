"""Multi-ligand forest against randomForest on a small classification problem."""

from __future__ import annotations

import os
import subprocess
import tempfile
from pathlib import Path

import numpy as np
from scipy.stats import spearmanr

from nichenetfast.rf import multi_ligand_importances

RSCRIPT = os.environ.get("RSCRIPT", "/root/data/conda_envs/r453/bin/Rscript")


def test_gini_tracks_randomforest():
    """Gini ranks and scale track randomForest; RNGs differ so no bit-identity."""
    rng = np.random.default_rng(4)
    n, p = 80, 12
    x = rng.normal(size=(n, p))
    y = (x[:, 0] + 0.5 * x[:, 1] + rng.normal(scale=0.4, size=n) > 0).astype(np.int64)
    gini, _acc = multi_ligand_importances(x, y, n_trees=200, mtry=2, seed=7)
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        np.savetxt(root / "X.csv", x, delimiter=",")
        np.savetxt(root / "y.csv", y, delimiter=",")
        script = root / "rf.R"
        script.write_text(
            f"""
            suppressPackageStartupMessages(library(randomForest))
            X <- as.matrix(read.csv('{root / "X.csv"}', header=FALSE))
            y <- factor(scan('{root / "y.csv"}', quiet=TRUE))
            set.seed(7)
            fit <- randomForest(x=X, y=y, ntree=200, mtry=ceiling(ncol(X)^(1/2)), importance=TRUE)
            write.csv(importance(fit), '{root / "imp.csv"}', row.names=FALSE)
            """
        )
        subprocess.run([RSCRIPT, "--vanilla", str(script)], check=True, capture_output=True, text=True)
        table = np.genfromtxt(root / "imp.csv", delimiter=",", names=True)
    rf_gini = np.asarray(table["MeanDecreaseGini"], dtype=np.float64)
    order = np.argsort(-gini)
    assert set(order[:2].tolist()) == {0, 1}, order[:4]
    rho, _p = spearmanr(gini, rf_gini)
    assert rho > 0.65, rho
    top_fast = float(gini[order[0]])
    top_rf = float(rf_gini[np.argmax(rf_gini)])
    ratio = top_fast / top_rf if top_rf > 0 else np.inf
    assert 0.5 <= ratio <= 2.0, (top_fast, top_rf, ratio)
    assert gini.shape == (p,)
    assert np.all(np.isfinite(gini))

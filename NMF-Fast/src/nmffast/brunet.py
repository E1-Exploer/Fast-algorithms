"""Brunet NMF (KL divergence) with the four operators.

The update is the R reference ``NMF:::nmf_update.brunet_R``:

    WH = W H
    H  = H * (Wᵀ (V / WH)) / 1ᵀ W
    WH = W H
    W  = (W * ((V / WH) Hᵀ)) / (H 1)

Operator A batches those products as GEMMs. Operator B replaces a second
pass over the factors by the column sums of W and the row sums of H.
Operator C accumulates the same products over row tiles of V. Operator D
reuses W while H is updated, then recomputes WH because the Brunet W step
must see the new H.
"""

from __future__ import annotations

from numpy.typing import ArrayLike, NDArray
import numpy as np

from .nndsvd import nndsvd


def _as_nonnegative(v: ArrayLike) -> NDArray[np.float64]:
    array = np.asarray(v, dtype=np.float64)
    if array.ndim != 2:
        raise ValueError("V must be a 2-D nonnegative matrix")
    if np.any(array < 0.0):
        raise ValueError("The input matrix contains negative elements !")
    return array


def brunet_update(
    v: NDArray[np.float64],
    w: NDArray[np.float64],
    h: NDArray[np.float64],
    *,
    tile: int | None = None,
) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    """One Brunet iteration. ``tile`` is the operator-C row block size."""
    w_sum = np.sum(w, axis=0)
    if tile is None or tile >= v.shape[0]:
        wh = w @ h
        numer_h = w.T @ (v / wh)
    else:
        numer_h = np.zeros((w.shape[1], h.shape[1]), dtype=np.float64)
        for start in range(0, v.shape[0], int(tile)):
            stop = min(start + int(tile), v.shape[0])
            wh = w[start:stop] @ h
            numer_h += w[start:stop].T @ (v[start:stop] / wh)
    h = h * numer_h / w_sum[:, None]

    h_sum = np.sum(h, axis=1)
    if tile is None or tile >= v.shape[0]:
        wh = w @ h
        numer_w = (v / wh) @ h.T
    else:
        numer_w = np.empty_like(w)
        for start in range(0, v.shape[0], int(tile)):
            stop = min(start + int(tile), v.shape[0])
            wh = w[start:stop] @ h
            numer_w[start:stop] = (v[start:stop] / wh) @ h.T
    w = (w * numer_w) / h_sum[None, :]
    return w, h


def brunet(
    v: ArrayLike,
    rank: int,
    *,
    n_iter: int = 2000,
    seed: str = "nndsvd",
    init: tuple[NDArray[np.float64], NDArray[np.float64]] | None = None,
    tile: int | None = None,
    eps: float = np.finfo(np.float64).eps,
) -> tuple[NDArray[np.float64], NDArray[np.float64], int]:
    """Run ``n_iter`` Brunet updates.

    ``seed='nndsvd'`` uses :func:`nmffast.nndsvd` (``backend='full'``, the
    R LAPACK path). Every 10th iteration floors entries below ``eps``,
    matching ``nmf_update.brunet_R``.
    """
    matrix = _as_nonnegative(v)
    if int(rank) < 1:
        raise ValueError("rank must be >= 1")
    if int(n_iter) < 0:
        raise ValueError("n_iter must be >= 0")
    if init is None:
        if seed != "nndsvd":
            raise ValueError("seed must be 'nndsvd' when init is omitted")
        w, h = nndsvd(matrix, int(rank), backend="full", densify="average")
    else:
        w = np.array(init[0], dtype=np.float64, copy=True)
        h = np.array(init[1], dtype=np.float64, copy=True)
        if w.shape != (matrix.shape[0], int(rank)) or h.shape != (int(rank), matrix.shape[1]):
            raise ValueError("init shapes must be (m, k) and (k, n)")
    for iteration in range(1, int(n_iter) + 1):
        w, h = brunet_update(matrix, w, h, tile=tile)
        if iteration % 10 == 0:
            np.maximum(h, eps, out=h)
            np.maximum(w, eps, out=w)
    return w, h, int(n_iter)

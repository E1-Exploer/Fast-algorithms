"""GNU R 4.x default RNG: Mersenne-Twister ``set.seed`` + ``sample.int``.

CellChat 2.2 ``computeCommunProb`` does::

    set.seed(seed.use)
    permutation <- replicate(nboot, sample.int(nC, size = nC))

R's MT initialization is Ripley's 50-step LCG scramble, not NumPy
``SeedSequence``. ``sample.kind = "Rejection"`` (R ≥ 3.6 default) draws
``R_unif_index`` then Fisher–Yates without replacement. Matches R 4.5.3
on this box (the CellChat 2.2.0.9001 control).
"""

from __future__ import annotations

import math

import numpy as np

_N = 624
_M = 397
_MATRIX_A = np.uint32(0x9908B0DF)
_UPPER = np.uint32(0x80000000)
_LOWER = np.uint32(0x7FFFFFFF)
_TEMPER_B = np.uint32(0x9D2C5680)
_TEMPER_C = np.uint32(0xEFC60000)
# R RNG.c: (double)y * 2.3283064365386963e-10  and  i2_32m1 = 1/(2^32-1)
_MT_MULT = 2.3283064365386963e-10
_I2_32M1 = 2.328306437080797e-10
_LCG_A = 69069


def _uint32(x: int) -> int:
    return int(x) & 0xFFFFFFFF


def _lcg(seed: int) -> int:
    return _uint32(_LCG_A * seed + 1)


class RGenerator:
    """R default ``RNGkind()``: Mersenne-Twister / Inversion / Rejection."""

    __slots__ = ("_mt", "_mti")

    def __init__(self, seed: int = 1) -> None:
        self._mt = np.zeros(_N, dtype=np.uint32)
        self._mti = _N
        self.set_seed(seed)

    def set_seed(self, seed: int) -> None:
        """``set.seed(seed)`` for Mersenne-Twister (``RNG_Init`` + ``FixupSeeds``)."""
        seed = _uint32(int(seed))
        for _ in range(50):
            seed = _lcg(seed)
        state = np.empty(_N, dtype=np.uint32)
        for j in range(_N + 1):
            seed = _lcg(seed)
            if j > 0:
                state[j - 1] = np.uint32(seed)
        self._mt = state
        self._mti = _N  # FixupSeeds(initial=1) sets mti to 624

    def unif_rand(self) -> float:
        """R ``unif_rand()`` for Mersenne-Twister, including ``fixup``."""
        return _fixup(self._mt_genrand())

    def sample_int(self, n: int, size: int | None = None) -> np.ndarray:
        """``sample.int(n, size)`` without replacement, 0-based indices.

        R returns 1-based ``1:n``; this returns the same permutation minus 1
        so it can index NumPy arrays.
        """
        n = int(n)
        k = n if size is None else int(size)
        if k < 0 or n < 0:
            raise ValueError("n and size must be non-negative")
        if k > n:
            raise ValueError("cannot take a sample larger than the population")
        if k == 0:
            return np.empty(0, dtype=np.int64)
        # R: if (replace || k < 2) sample with R_unif_index(n) each time;
        # k==1 still consumes one index. k>=2 and replace=FALSE uses the pool.
        if k < 2:
            return np.array([self._unif_index(n)], dtype=np.int64)
        pool = np.arange(n, dtype=np.int64)
        out = np.empty(k, dtype=np.int64)
        left = n
        for i in range(k):
            j = self._unif_index(left)
            out[i] = pool[j]
            left -= 1
            pool[j] = pool[left]
        return out

    def _unif_index(self, n: int) -> int:
        """R ``R_unif_index(n)`` with ``sample.kind = "Rejection"``."""
        if n <= 0:
            return 0
        bits = int(math.ceil(math.log2(n)))
        while True:
            dv = self._rbits(bits)
            if dv < n:
                return dv

    def _rbits(self, bits: int) -> int:
        """R ``rbits``: 16-bit chunks from ``unif_rand``, mask to ``bits``."""
        v = 0
        n = 0
        while n <= bits:
            v1 = int(math.floor(self.unif_rand() * 65536.0))
            v = 65536 * v + v1
            n += 16
        if bits <= 0:
            return 0
        return int(v & ((1 << bits) - 1))

    def _mt_genrand(self) -> float:
        mt = self._mt
        mti = self._mti
        if mti >= _N:
            self._twist()
            mti = 0
        y = np.uint32(mt[mti])
        mti += 1
        self._mti = mti
        y ^= y >> np.uint32(11)
        y ^= (y << np.uint32(7)) & _TEMPER_B
        y ^= (y << np.uint32(15)) & _TEMPER_C
        y ^= y >> np.uint32(18)
        return float(int(y)) * _MT_MULT

    def _twist(self) -> None:
        mt = self._mt
        mag01 = (np.uint32(0), _MATRIX_A)
        for kk in range(_N - _M):
            y = (mt[kk] & _UPPER) | (mt[kk + 1] & _LOWER)
            mt[kk] = mt[kk + _M] ^ (y >> np.uint32(1)) ^ mag01[int(y & np.uint32(1))]
        for kk in range(_N - _M, _N - 1):
            y = (mt[kk] & _UPPER) | (mt[kk + 1] & _LOWER)
            mt[kk] = mt[kk + (_M - _N)] ^ (y >> np.uint32(1)) ^ mag01[int(y & np.uint32(1))]
        y = (mt[_N - 1] & _UPPER) | (mt[0] & _LOWER)
        mt[_N - 1] = mt[_M - 1] ^ (y >> np.uint32(1)) ^ mag01[int(y & np.uint32(1))]
        self._mti = 0


def _fixup(x: float) -> float:
    if x <= 0.0:
        return 0.5 * _I2_32M1
    if (1.0 - x) <= 0.0:
        return 1.0 - 0.5 * _I2_32M1
    return x


def sample_int(n: int, size: int | None = None, *, seed: int) -> np.ndarray:
    """One-shot ``set.seed(seed); sample.int(n, size)`` (0-based)."""
    return RGenerator(seed).sample_int(n, size)


def replicate_sample_int(n: int, nboot: int, *, seed: int) -> np.ndarray:
    """``set.seed(seed); replicate(nboot, sample.int(n, size=n))`` as ``(n, nboot)`` 0-based."""
    rng = RGenerator(seed)
    cols = [rng.sample_int(n, n) for _ in range(int(nboot))]
    return np.stack(cols, axis=1)

import numpy as np

from sctenifoldknkfast import apply_knockout, strict_direction


def test_lambda_zero_is_copy():
    rng = np.random.default_rng(2)
    x = rng.normal(size=(8, 8))
    out = strict_direction(x, 0.0)
    np.testing.assert_array_equal(out, x)
    out[0, 1] = 99.0
    assert x[0, 1] != 99.0


def test_strict_direction_keeps_larger_magnitude():
    x = np.array([[0.0, 0.4, -0.1], [-0.9, 0.0, 0.2], [0.3, -0.05, 0.0]])
    out = strict_direction(x, 1.0)
    # |x[1,0]|=0.9 > |x[0,1]|=0.4 → keep (1,0), zero (0,1)
    assert out[0, 1] == 0.0
    assert out[1, 0] == -0.9
    # |x[0,2]|=0.1 < |x[2,0]|=0.3
    assert out[0, 2] == 0.0
    assert out[2, 0] == 0.3
    mixed = strict_direction(x, 0.5)
    np.testing.assert_allclose(mixed, 0.5 * x + 0.5 * out)


def test_knockout_zeros_named_row():
    names = np.array(["a", "b", "c"])
    wt = np.arange(9, dtype=np.float64).reshape(3, 3)
    ko = apply_knockout(wt, "b", names)
    np.testing.assert_allclose(ko[1], 0.0)
    np.testing.assert_allclose(ko[0], wt[0])
    np.testing.assert_allclose(wt[1], [3, 4, 5])

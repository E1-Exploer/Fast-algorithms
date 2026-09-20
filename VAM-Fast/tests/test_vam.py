import numpy as np
import pytest
from scipy import sparse

from vamfast import vam_distance


def reference(expression, sets, *, tech_var_prop=None, gene_weights=None,
              set_weights=None, center=False):
    """Literal diagonal quadratic forms used by the author's vam(), per set."""
    output = []
    for j, selected in enumerate(sets):
        selected = np.asarray(selected)
        part = np.asarray(expression)[:, selected]
        means = part.mean(axis=0)
        variances = part.var(axis=0, ddof=1)
        keep = (means > 0) & (variances > 0)
        part, means, variances = part[:, keep], means[keep], variances[keep]
        ids = selected[keep]
        if tech_var_prop is not None:
            variances = variances * tech_var_prop[ids]
        if set_weights is not None:
            variances = variances / np.asarray(set_weights[j])[keep]
        elif gene_weights is not None:
            variances = variances / gene_weights[ids]
        inverse = np.diag(1.0 / variances)
        centered = part - means if center else part
        output.append([row @ inverse @ row for row in centered])
    return np.asarray(output).T


@pytest.mark.parametrize("center", [False, True])
@pytest.mark.parametrize("matrix_type", [np.asarray, sparse.csr_matrix, sparse.csc_matrix])
@pytest.mark.parametrize("weight_mode", ["none", "shared", "set"])
def test_matches_author_equations(center, matrix_type, weight_mode):
    rng = np.random.default_rng(21)
    x = np.log1p(rng.poisson(0.4, (29, 19))).astype(float)
    x[:, 0] = 0  # author drops zero means
    x[:, 1] = 2  # author drops zero variances
    sets = [[0, 1, 2, 3], [3, 5, 7, 9], [2], [8, 8, 9]]
    kwargs = {"center": center, "tech_var_prop": rng.uniform(0.2, 1, 19)}
    if weight_mode == "shared":
        kwargs["gene_weights"] = rng.uniform(0.1, 2, 19)
    elif weight_mode == "set":
        kwargs["set_weights"] = [rng.uniform(0.1, 2, len(s)) for s in sets]
    expected = reference(x, sets, **kwargs)
    for block_size in (1, 8, 100):
        actual = vam_distance(matrix_type(x), sets, block_size=block_size, **kwargs)
        np.testing.assert_allclose(actual, expected, rtol=5e-13, atol=5e-13)


def test_centered_nearly_constant_values():
    x = np.array([[1e9 + 1, 2], [1e9 + 2, 0], [1e9 + 3, 1]], dtype=float)
    for supplied in (x, sparse.csr_matrix(x)):
        result = vam_distance(supplied, [[0], [0, 1]], center=True)
        np.testing.assert_allclose(result, reference(x, [[0], [0, 1]], center=True), atol=1e-13)
        np.testing.assert_allclose(result[:, 0], [1, 0, 1], atol=1e-13)


def test_duplicate_sparse_entries_and_input_preserved():
    x = sparse.csr_matrix(([1., 2., 1., 2., 3.], [0, 0, 1, 0, 1], [0, 3, 5]), shape=(2, 2))
    old_data = x.data.copy()
    old_indices = x.indices.copy()
    actual = vam_distance(x, [[0, 1]])
    np.testing.assert_allclose(actual, reference(x.toarray(), [[0, 1]]))
    np.testing.assert_array_equal(x.data, old_data)
    np.testing.assert_array_equal(x.indices, old_indices)


def test_invalid_domains_are_not_activity_scores():
    with pytest.raises(ValueError, match="no nonconstant"):
        vam_distance(np.ones((3, 2)), [[0, 1]])
    with pytest.raises(ValueError, match="nonnegative"):
        vam_distance([[0, -1], [1, 2]], [[0]])
    with pytest.raises(ValueError, match="positive"):
        vam_distance([[0, 2], [1, 3]], [[0]], tech_var_prop=[0, 1])

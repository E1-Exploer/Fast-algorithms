"""Expression-plan regressions independent of the R integration fixtures."""

from __future__ import annotations

import numpy as np
import pytest

from cellchatfast.expr import (
    _ExpressionPlan,
    expr_complex,
    expr_coreceptor,
    expr_lr,
    expr_modulators,
)


def test_required_rows_keep_last_duplicate_and_direct_gene_precedence():
    genes = np.array(["unused", "D", "unused_2", "A", "D", "B", "named_complex", "nan"])
    plan = _ExpressionPlan(
        genes,
        ["X", "D", "named_complex", "unknown"],
        ["B", "X", "D", "no_subunit"],
        complex_subunits={
            "X": ["D", "A", "D", "missing"],
            "named_complex": ["unused"],
            "no_subunit": ["missing"],
        },
        co_a=["CO", "", "", ""],
        agonists=["AG", "", "", ""],
        cofactor_genes={"CO": ["B", "A"], "AG": ["nan", "missing"]},
    )
    np.testing.assert_array_equal(plan.gene_rows, [3, 4, 5, 6, 7])


def test_plan_evaluates_complexes_and_all_cofactor_kinds():
    genes = np.array(["unused", "A", "B", "A"])
    data = np.array([[99.0, 99.0], [1.0, 1.0], [9.0, 25.0], [4.0, 16.0]])
    plan = _ExpressionPlan(
        genes,
        ["CX", "A", "missing"],
        ["B", "CX", "A"],
        complex_subunits={"CX": ["A", "B"]},
        co_a=["CO", "", "CO"],
        co_i=["", "CO", None],
        agonists=["MOD", "MOD", ""],
        antagonists=["", "MOD", "MOD"],
        cofactor_genes={"CO": ["A", "B"], "MOD": ["A"]},
    )
    ligand, receptor, agonist, antagonist = plan.evaluate(data[plan.gene_rows])
    np.testing.assert_allclose(ligand, [[6.0, 20.0], [4.0, 16.0], [1.0, 1.0]], rtol=1e-15)
    np.testing.assert_allclose(
        receptor, [[450.0, 11050.0], [6.0 / 50.0, 20.0 / 442.0], [200.0, 7072.0]], rtol=1e-15
    )
    np.testing.assert_array_equal(
        agonist, [[1.0 + 4.0 / 4.5, 1.0 + 16.0 / 16.5]] * 2 + [[1.0, 1.0]]
    )
    np.testing.assert_array_equal(
        antagonist, [[1.0, 1.0]] + [[0.5 / 4.5, 0.5 / 16.5]] * 2
    )


def test_reusing_plan_does_not_reuse_values_from_previous_permutation():
    genes = np.array(["unused", "A", "B", "C"])
    ligands = ["CX", "CX", "A"]
    receptors = ["C", "CX", "B"]
    subunits = {"CX": ["B", "A", "B"]}
    cofactors = {"CO": ["C", "A", "C"]}
    names = ["CO", "CO", None]
    plan = _ExpressionPlan(
        genes, ligands, receptors, complex_subunits=subunits,
        co_a=names, co_i=names[::-1], agonists=names, antagonists=names,
        cofactor_genes=cofactors, kh=0.7, n=1.3,
    )
    rng = np.random.default_rng(81)
    results = []
    for _ in range(2):
        data = rng.random((4, 5))
        actual = plan.evaluate(data[plan.gene_rows])
        expected = (
            expr_lr(data, genes, ligands, subunits),
            expr_lr(data, genes, receptors, subunits)
            * expr_coreceptor(data, genes, names, cofactors)
            / expr_coreceptor(data, genes, names[::-1], cofactors),
            expr_modulators(data, genes, names, cofactors, kind="agonist", kh=0.7, n=1.3),
            expr_modulators(data, genes, names, cofactors, kind="antagonist", kh=0.7, n=1.3),
        )
        for computed, reference in zip(actual, expected):
            np.testing.assert_array_equal(computed, reference)
        results.append(actual)
    for first, second in zip(*results):
        assert not np.array_equal(first, second)


@pytest.mark.parametrize("subunits, expected", [(None, 0.0), ({}, 0.0), ({"other": ["absent"]}, 1.0)])
def test_missing_lr_fallback_with_no_required_genes(subunits, expected):
    plan = _ExpressionPlan(
        ["unused"], ["missing", "missing"], ["unknown", "unknown"],
        complex_subunits=subunits, co_a=["", None], agonists=["nan", "None"],
    )
    assert plan.gene_rows.size == 0
    ligand, receptor, agonist, antagonist = plan.evaluate(np.empty((0, 3)))
    np.testing.assert_array_equal(ligand, np.full((2, 3), expected))
    np.testing.assert_array_equal(receptor, np.full((2, 3), expected))
    np.testing.assert_array_equal(agonist, np.ones((2, 3)))
    assert antagonist is None


def test_lr_nan_conversion_is_separate_for_ligand_and_receptor():
    data = np.array([[np.inf, -np.inf], [np.nan, 2.0]])
    genes = ["A", "B"]
    plan = _ExpressionPlan(genes, ["A"], ["B"])
    ligand, receptor, _, _ = plan.evaluate(data[plan.gene_rows])
    np.testing.assert_array_equal(ligand, [[np.inf, -np.inf]])
    np.testing.assert_array_equal(receptor, [[0.0, 2.0]])
    max_float = np.finfo(np.float64).max
    np.testing.assert_array_equal(expr_lr(data, genes, genes), [[max_float, -max_float], [0.0, 2.0]])
    cofactor = {"CO": ["B"]}
    np.testing.assert_array_equal(expr_coreceptor(data, genes, ["CO", "CO"], cofactor), [[np.nan, 3.0]] * 2)
    np.testing.assert_array_equal(
        expr_modulators(data, genes, ["CO", "CO"], cofactor, kind="agonist"),
        [[np.nan, 1.8]] * 2,
    )


def test_reductions_preserve_repeated_subunits_and_database_order():
    data = np.array([[1e300, 0.2], [1e-300, 0.8], [2.0, 0.1], [1e-100, 0.5], [1e100, 0.4]])
    genes = np.array(["A", "B", "C", "D", "E"])
    ordered_rows = [0, 3, 2, 1, 4, 2, 0, 1]
    ordered_genes = [genes[i] for i in ordered_rows]
    expected = np.exp(np.mean(np.log(data[ordered_rows]), axis=0))
    np.testing.assert_array_equal(
        expr_complex(data, {g: i for i, g in enumerate(genes)}, ["CX", "CX"], {"CX": ordered_genes}),
        np.stack([expected, expected]),
    )
    plan = _ExpressionPlan(genes, ["CX", "CX"], ["CX", "C"], complex_subunits={"CX": ordered_genes})
    ligand, receptor, _, _ = plan.evaluate(data[plan.gene_rows])
    np.testing.assert_array_equal(ligand, np.stack([expected, expected]))
    np.testing.assert_array_equal(receptor, np.stack([expected, data[2]]))

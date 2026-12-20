"""Tests for rxnpipeline.custom (CustomReactionEnumerator)."""

import pytest
from rdkit import Chem
from smartreact import ReactionEnumerator

from rxnpipeline import CustomReactionEnumerator


def canon(smi: str) -> str:
    return Chem.CanonSmiles(smi)


N_ALKYLATION_SMARTS = "[NX3;H1,H2:1].[C:2][Br,Cl,I]>>[N:1][C:2]"


def test_custom_reaction_produces_expected_product():
    """N-alkylation: amine + propargyl bromide."""
    custom = {"n_alkylation": N_ALKYLATION_SMARTS}
    with CustomReactionEnumerator(custom) as enumerator:
        results = enumerator.enumerate_pair("NC1=CC=C(P(C)(C)=O)C=C1OC", "BrCC#C")
    names = [r.reaction_name for r in results]
    assert names == ["n_alkylation"]
    assert (results[0].reactant_a, results[0].reactant_b) == (
        "NC1=CC=C(P(C)(C)=O)C=C1OC",
        "BrCC#C",
    )
    n_alk = [r for r in results if r.reaction_name == "n_alkylation"][0]
    assert canon("COC1=CC(P(C)(C)=O)=CC=C1NCC#C") in {canon(p) for p in n_alk.products}


def test_custom_reaction_without_match_gives_no_results():
    """A pair the custom SMARTS does not match gives no results."""
    with CustomReactionEnumerator({"n_alkylation": N_ALKYLATION_SMARTS}) as enumerator:
        assert enumerator.enumerate_pair("c1ccc(Br)cc1", "c1ccc(B(O)O)cc1") == []


def test_custom_reaction_tried_both_orientations():
    """Custom template matches regardless of which reactant is s1 vs s2."""
    custom = {"n_alkylation": N_ALKYLATION_SMARTS}
    with CustomReactionEnumerator(custom) as enumerator:
        r1 = enumerator.enumerate_pair("BrCC#C", "NC1=CC=C(P(C)(C)=O)C=C1OC")
        r2 = enumerator.enumerate_pair("NC1=CC=C(P(C)(C)=O)C=C1OC", "BrCC#C")
    prods1 = {canon(p) for r in r1 for p in r.products if r.reaction_name == "n_alkylation"}
    prods2 = {canon(p) for r in r2 for p in r.products if r.reaction_name == "n_alkylation"}
    assert prods1 == prods2, "Both orientations should give the same products"
    assert prods1, "Should produce at least one product"


def test_no_bundled_template_matches_this_pair():
    """The pair above needs the custom reaction: no bundled template matches it."""
    with ReactionEnumerator(n_cores=1) as enumerator:
        results = enumerator.enumerate_pair("NC1=CC=C(P(C)(C)=O)C=C1OC", "BrCC#C")
    assert len(results) == 0


@pytest.mark.parametrize(
    ("smarts", "match"),
    [
        (">>>", "Invalid reaction SMARTS"),
        ("[N:1]>>[N:1]C", "must have 2 reactant templates"),
    ],
)
def test_invalid_custom_smarts_raises(smarts, match):
    """Invalid SMARTS should raise ValueError at construction time."""
    with pytest.raises(ValueError, match=match):
        CustomReactionEnumerator({"bad": smarts})


def test_empty_reactions_raise():
    with pytest.raises(ValueError, match="must not be empty"):
        CustomReactionEnumerator({})


def test_unparseable_reactant_is_skipped():
    with CustomReactionEnumerator({"n_alkylation": N_ALKYLATION_SMARTS}) as enumerator:
        assert enumerator.enumerate_pairs([("not-a-smiles", "BrCC#C")]) == []


def test_results_keep_pair_order_and_reaction_order():
    """enumerate_pairs returns results in input pair order, then reaction order."""
    custom = {
        "n_alkylation": N_ALKYLATION_SMARTS,
        "n_alkylation_copy": N_ALKYLATION_SMARTS,
    }
    pairs = [("CCN", "BrCC#C"), ("c1ccccc1", "BrCC#C"), ("BrCC", "NCC")]
    with CustomReactionEnumerator(custom) as enumerator:
        results = enumerator.enumerate_pairs(pairs)
    assert [(r.reactant_a, r.reactant_b, r.reaction_name) for r in results] == [
        ("CCN", "BrCC#C", "n_alkylation"),
        ("CCN", "BrCC#C", "n_alkylation_copy"),
        ("BrCC", "NCC", "n_alkylation"),
        ("BrCC", "NCC", "n_alkylation_copy"),
    ]
    assert results[0].products == [canon("C#CCNCC")]


def test_parallel_matches_serial():
    """The process pool gives the same results, in the same order, as the serial path."""
    amines = ["CCN", "NCc1ccccc1", "CNC", "NC1=CC=C(P(C)(C)=O)C=C1OC"]
    halides = ["BrCC#C", "ClCC(=O)OC", "c1ccccc1"]
    pairs = [(a, h) for a in amines for h in halides]
    with CustomReactionEnumerator({"n_alkylation": N_ALKYLATION_SMARTS}, n_cores=2) as e:
        serial = e.enumerate_pairs(pairs)
        parallel = e.enumerate_pairs(pairs, parallel=True)
        assert e._pool is not None
    assert e._pool is None, "close() shuts the pool down"
    assert parallel == serial
    assert len(serial) == 8

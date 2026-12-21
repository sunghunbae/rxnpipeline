"""Integrity tests for the upstream smartreact features that rxnpipeline relies on.

rxnpipeline pins smartreact to one upstream commit (see ``pyproject.toml``) and
uses only its public API.  These tests pin down that API and its behaviour, so a
changed pin or a modified installation fails here, with a clear message, rather
than somewhere deep in the pipeline tests.

When the pin is moved on purpose, check the upstream changes and update the
pinned values below (data checksums and counts) to match the new commit.
"""

import hashlib
import inspect
import json
import os
import re
from dataclasses import fields, is_dataclass
from importlib.metadata import PackageNotFoundError, distribution
from importlib.resources import files
from pathlib import Path

import pytest
import smartreact
from rdkit import Chem
from rdkit.Chem import AllChem
from smartreact import (
    KeyGenerator,
    ReactionEnumerator,
    ReactionResult,
    load_rules,
    load_templates,
    preprocess_smiles,
)
from smartreact.cleaning import clean_smiles

from .conftest import ACETIC_ACID, ETHYLAMINE

PYPROJECT = Path(__file__).resolve().parents[1] / "pyproject.toml"

# Bundled data of smartreact a87275a.
DATA_SHA256 = {
    "templates.txt": "57ce24d92eafec0b5a4fa8772272ff204ccba8a0f06ece54664a41f8dd9dcda4",
    "keys.txt": "53feb039c264a466ad1c381c1ff5199cf6dd33c557c8a522c23a0512f2e7a13c",
}
N_TEMPLATES = 9770
N_REACTIONS = 37
N_RULES = 406

ACETAMIDE = "CCNC(C)=O"  # amide_coupling product of ETHYLAMINE + ACETIC_ACID


def _pinned_commit() -> str:
    """The smartreact commit hash pinned in [project].dependencies."""
    text = PYPROJECT.read_text(encoding="utf-8")
    pattern = r"smartreact @ git\+https://github\.com/MolecularAI/smartreact@([0-9a-f]{40})"
    match = re.search(pattern, text)
    assert match, "smartreact git pin not found in pyproject.toml"
    return match.group(1)


# --------------------------------------------------------------------------- #
# installed version
# --------------------------------------------------------------------------- #
def test_installed_from_pinned_commit():
    """The installed smartreact was built from the commit pinned in pyproject.toml."""
    try:
        direct_url = distribution("smartreact").read_text("direct_url.json")
    except PackageNotFoundError:
        pytest.skip("smartreact is importable but not installed (e.g. via PYTHONPATH)")
    if not direct_url:
        pytest.skip("smartreact was not installed from a direct URL (no direct_url.json)")
    vcs_info = json.loads(direct_url).get("vcs_info")
    if vcs_info is None:
        pytest.skip("smartreact was installed from a local path, not from git")
    assert vcs_info["commit_id"] == _pinned_commit()


# --------------------------------------------------------------------------- #
# public API used by rxnpipeline
# --------------------------------------------------------------------------- #
def test_public_api_names():
    used = {
        "KeyGenerator",
        "ReactionEnumerator",
        "ReactionResult",
        "clean_smiles",
        "load_rules",
        "load_templates",
        "preprocess_smiles",
    }
    assert used <= set(smartreact.__all__)
    assert smartreact.clean_smiles is clean_smiles


@pytest.mark.parametrize(
    ("func", "params"),
    [
        (ReactionEnumerator, {"reaction_list", "n_cores"}),
        (KeyGenerator, {"n_cores"}),
        (preprocess_smiles, {"smiles_list", "keygen"}),
        (load_templates, {"reaction_list"}),
        (clean_smiles, {"smiles"}),
        (ReactionEnumerator.enumerate_pair, {"s1", "s2", "sort_reactants"}),
        (
            ReactionEnumerator.enumerate_pairs_lazy,
            {
                "pairs",
                "parallel",
                "clean_smiles",
                "precomputed_keys",
                "chunk_size",
                "sort_reactants",
            },
        ),
    ],
    ids=lambda x: getattr(x, "__qualname__", ""),
)
def test_signatures(func, params):
    assert params <= set(inspect.signature(func).parameters)


@pytest.mark.parametrize("cls", [ReactionEnumerator, KeyGenerator])
def test_context_managers_close(cls):
    assert callable(cls.close)
    with cls() as obj:
        assert isinstance(obj, cls)


def test_reaction_result_fields():
    assert is_dataclass(ReactionResult)
    assert [f.name for f in fields(ReactionResult)] == [
        "reactant_a",
        "reactant_b",
        "reaction_name",
        "products",
    ]


@pytest.mark.parametrize("cls", [ReactionEnumerator, KeyGenerator])
@pytest.mark.parametrize("n_cores", [0, -1])
def test_n_cores_all_cpus(cls, n_cores):
    """0 and -1 mean all CPUs, as documented for ReactionPipeline.react()."""
    with cls(n_cores=n_cores) as obj:
        assert obj.n_cores == (os.cpu_count() or 1)


# --------------------------------------------------------------------------- #
# bundled data
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize("name", sorted(DATA_SHA256))
def test_bundled_data_checksum(name):
    data = (files("smartreact") / "data" / name).read_bytes()
    assert hashlib.sha256(data).hexdigest() == DATA_SHA256[name]


@pytest.fixture(scope="module")
def templates():
    return load_templates(reaction_list="all")


def test_templates(templates):
    assert len(templates) == N_TEMPLATES
    assert len({t.name for t in templates}) == N_REACTIONS
    assert len({t.template_id for t in templates}) == N_TEMPLATES
    for t in templates:
        assert isinstance(t.reactant_categories, tuple)
        assert len(t.reactant_categories) == 2, t.template_id


def test_template_smarts_are_two_component(templates):
    """Every template parses as a reaction with two reactants and a product."""
    bad = []
    for t in templates:
        rxn = AllChem.ReactionFromSmarts(t.smarts)
        if rxn is None or rxn.GetNumReactantTemplates() != 2 or rxn.GetNumProductTemplates() < 1:
            bad.append(t.template_id)
    assert not bad


def test_load_templates_subset_and_unknown(templates):
    subset = load_templates(reaction_list=["amide_coupling", "suzuki"])
    assert {t.name for t in subset} == {"amide_coupling", "suzuki"}
    assert len(subset) == sum(t.name in {"amide_coupling", "suzuki"} for t in templates)
    with pytest.raises(ValueError):
        load_templates(reaction_list=["no_such_reaction"])


def test_rules_give_one_family_per_level3_key(templates):
    """print_reactions() maps each Level 3 key of a template to one Level 1 family."""
    rules = load_rules()
    assert len(rules) == N_RULES
    families: dict[str, set[str]] = {}
    for rule in rules:
        families.setdefault(rule.subsubcategory, set()).add(rule.category)
    assert all(len(f) == 1 for f in families.values())
    used = {c for t in templates for c in t.reactant_categories}
    assert used <= set(families)


# --------------------------------------------------------------------------- #
# preprocessing
# --------------------------------------------------------------------------- #
def test_preprocess_smiles():
    with KeyGenerator(n_cores=1) as keygen:
        keys = preprocess_smiles([ETHYLAMINE, ACETIC_ACID, "not_a_smiles"], keygen)
    assert keys == {
        ETHYLAMINE: {"Amine_Primary_SaturatedAliphatic"},
        ACETIC_ACID: {"Acid_SaturatedAliphatic"},
        "not_a_smiles": set(),
    }


@pytest.mark.parametrize(
    ("smiles", "expected"),
    [
        ("CCN.Cl", "CCN"),  # salt stripped
        ("[O-]C(=O)c1ccccc1.[Na+]", "O=C(O)c1ccccc1"),  # neutralized
        ("not_a_smiles", None),
    ],
)
def test_clean_smiles(smiles, expected):
    assert clean_smiles(smiles) == expected


# --------------------------------------------------------------------------- #
# enumeration
# --------------------------------------------------------------------------- #
@pytest.fixture(scope="module")
def enumerator():
    with ReactionEnumerator(reaction_list=["amide_coupling", "suzuki"]) as e:
        yield e


def test_enumerate_pair_tries_both_orders(enumerator):
    """find_reactions() relies on enumerate_pair() trying both reactant orders."""
    for a, b in [(ETHYLAMINE, ACETIC_ACID), (ACETIC_ACID, ETHYLAMINE)]:
        results = enumerator.enumerate_pair(a, b, sort_reactants=False)
        assert [(r.reaction_name, r.products) for r in results] == [("amide_coupling", [ACETAMIDE])]


def test_sort_reactants_false_keeps_input_order(enumerator):
    """ReactionPipeline.react() maps reactant_a/b back to the two libraries."""
    pairs = [(ETHYLAMINE, ACETIC_ACID), (ACETIC_ACID, ETHYLAMINE)]
    kept = list(enumerator.enumerate_pairs_lazy(pairs=pairs, sort_reactants=False))
    assert [(r.reactant_a, r.reactant_b) for r in kept] == pairs
    swapped = list(enumerator.enumerate_pairs_lazy(pairs=pairs, sort_reactants=True))
    assert [(r.reactant_a, r.reactant_b) for r in swapped] == [(ACETIC_ACID, ETHYLAMINE)] * 2


def test_products_are_canonical(enumerator):
    """Products are compared as strings across steps, so they must be canonical."""
    results = enumerator.enumerate_pair("Brc1ccc(C#N)cc1", "OB(O)c1ccccc1")
    products = [p for r in results for p in r.products]
    assert products == ["N#Cc1ccc(-c2ccccc2)cc1"]
    for p in products:
        assert Chem.MolToSmiles(Chem.MolFromSmiles(p)) == p


def test_no_product_and_unparseable_give_empty(enumerator):
    assert enumerator.enumerate_pair("CCC", "CCC") == []
    assert enumerator.enumerate_pair("not_a_smiles", ETHYLAMINE) == []


def _summary(results):
    return sorted((r.reactant_a, r.reactant_b, r.reaction_name, tuple(r.products)) for r in results)


def test_lazy_precomputed_keys_and_parallel_match_eager():
    """The options react() passes give the same results as a plain serial run."""
    smiles = [ETHYLAMINE, ACETIC_ACID, "Brc1ccc(C#N)cc1", "OB(O)c1ccccc1", "OC(=O)c1cccnc1"]
    pairs = [(a, b) for a in smiles for b in smiles]
    with ReactionEnumerator(reaction_list=["amide_coupling", "suzuki"], n_cores=2) as e:
        eager = e.enumerate_pairs(pairs, sort_reactants=False)
        with KeyGenerator(n_cores=1) as keygen:
            keys = preprocess_smiles(smiles, keygen)
        options = {"precomputed_keys": keys, "clean_smiles": False, "sort_reactants": False}
        lazy = list(e.enumerate_pairs_lazy(pairs=pairs, chunk_size=7, **options))
        parallel = list(e.enumerate_pairs_lazy(pairs=pairs, parallel=True, chunk_size=7, **options))
    assert len(eager) >= 4
    assert _summary(lazy) == _summary(eager)
    assert _summary(parallel) == _summary(eager)

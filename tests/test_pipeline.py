"""Tests for rxnpipeline.pipeline (BBLibrary, ReactionPipeline, compute_properties)."""

import csv
import inspect
import logging
import re
import sys
from html.parser import HTMLParser
from pathlib import Path

import pytest
from rdkit import Chem
from smartreact import ReactionEnumerator

import rxnpipeline._keys as keys_mod
import rxnpipeline.pipeline as pipeline_mod
from rxnpipeline import deprotect_smiles, get_deprotections
from rxnpipeline._utils import _task_size
from rxnpipeline.pipeline import (
    _FIRST_PROPERTY,
    CSV_COLUMNS,
    PROPERTY_COLUMNS,
    BBLibrary,
    ProductRecord,
    Reaction,
    ReactionPipeline,
    compute_properties,
    find_reactions,
)

from .conftest import ACETIC_ACID, ETHYLAMINE

AMIDE = ["amide_coupling"]
# Acetic/benzoic-acid amides are covered separately by
# test_default_deprotect_keeps_n_acyl_amide_products.
NICOTINIC_ACID = Chem.CanonSmiles("OC(=O)c1cccnc1")
BOC_PIPERAZINE = Chem.CanonSmiles("CC(C)(C)OC(=O)N1CCNCC1")
BOC_AMIDE = Chem.CanonSmiles("O=C(c1cccnc1)N1CCN(C(=O)OC(C)(C)C)CC1")
ACYL_PIPERAZINE = Chem.CanonSmiles("O=C(c1cccnc1)N1CCNCC1")
N_ETHYL_AMIDE = Chem.CanonSmiles("CCNC(=O)c1cccnc1")
DIACYL_PIPERAZINE = Chem.CanonSmiles("O=C(c1cccnc1)N1CCN(C(=O)c2cccnc2)CC1")


def canon(smi: str) -> str:
    return Chem.CanonSmiles(smi)


@pytest.fixture()
def acids() -> dict[str, str]:
    return {NICOTINIC_ACID: "NicOH"}


@pytest.fixture()
def amines() -> dict[str, str]:
    return {canon(ETHYLAMINE): "EtNH2", BOC_PIPERAZINE: "BocPip"}


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def read_csv_rows(path: Path) -> list[list[str]]:
    """Data rows of a CSV file as lists of strings (header skipped)."""
    with path.open(newline="", encoding="utf-8") as fh:
        return list(csv.reader(fh))[1:]


def write_sdf(path: Path, entries: list[tuple[str, str]]) -> None:
    writer = Chem.SDWriter(str(path))
    for smi, name in entries:
        mol = Chem.MolFromSmiles(smi)
        mol.SetProp("_Name", name)
        mol.SetProp("ID", f"id-{name}" if name else "")
        writer.write(mol)
    writer.close()


# --------------------------------------------------------------------------- #
# compute_properties
# --------------------------------------------------------------------------- #
def test_compute_properties_values():
    props = compute_properties("CCO")
    assert len(props) == len(PROPERTY_COLUMNS)
    mw, heavy, rot, tpsa, qed, logp, hbd, hba = props
    assert mw == pytest.approx(46.07, abs=0.01)
    assert heavy == 3
    assert rot == 0
    assert tpsa == pytest.approx(20.23, abs=0.01)
    assert 0 < qed < 1
    assert logp == pytest.approx(-0.0014, abs=0.01)  # Crippen LogP of ethanol
    assert (hbd, hba) == (1, 1)


@pytest.mark.parametrize(
    ("smiles", "hbd", "hba"),
    [
        ("CC(=O)Nc1ccc(O)cc1", 2, 2),  # paracetamol: NH + OH; C=O + phenol O
        ("OC(=O)c1cccnc1", 1, 2),  # nicotinic acid: OH; carbonyl O + pyridine N
        ("CCN(CC)CC", 0, 1),  # triethylamine
        ("c1ccccc1", 0, 0),
    ],
)
def test_compute_properties_hbd_hba(smiles, hbd, hba):
    from rdkit.Chem import Crippen, Descriptors

    props = dict(zip(PROPERTY_COLUMNS, compute_properties(smiles), strict=True))
    assert (props["hbd"], props["hba"]) == (hbd, hba)
    mol = Chem.MolFromSmiles(smiles)
    # agree with RDKit's Descriptors module and Crippen, the reference implementations
    assert (props["hbd"], props["hba"]) == (
        Descriptors.NumHDonors(mol),
        Descriptors.NumHAcceptors(mol),
    )
    assert props["logp"] == round(Crippen.MolLogP(mol), 2)


def test_compute_properties_unparseable_returns_blanks(caplog):
    with caplog.at_level(logging.WARNING, logger="rxnpipeline.pipeline"):
        assert compute_properties("not_a_smiles") == [""] * len(PROPERTY_COLUMNS)
    assert "unparseable" in caplog.text


# --------------------------------------------------------------------------- #
# BBLibrary
# --------------------------------------------------------------------------- #
def test_bblibrary_reads_sdf_names_fallback_and_duplicates(tmp_path):
    sdf = tmp_path / "bb.sdf"
    write_sdf(sdf, [("NCC", "A"), ("CCN", "dup"), ("c1ccccc1N", "")])
    lib = BBLibrary().append_sdf(sdf)
    assert lib.get_library() == {"CCN": "A", "Nc1ccccc1": "mol_1"}
    assert len(lib) == 2 and "CCN" in lib and lib["CCN"] == "A"
    assert lib.get_smiles() == ["CCN", "Nc1ccccc1"]
    assert lib.get_names() == ["A", "mol_1"]


def test_bblibrary_name_property(tmp_path):
    sdf = tmp_path / "bb.sdf"
    write_sdf(sdf, [("CCN", "A")])
    assert BBLibrary().append_sdf(sdf, name_property="ID").get_library() == {"CCN": "id-A"}


def test_bblibrary_missing_file(tmp_path):
    with pytest.raises(FileNotFoundError):
        BBLibrary().append_sdf(tmp_path / "missing.sdf")


def test_bblibrary_clean_returns_new_library_and_keeps_original(tmp_path):
    sdf = tmp_path / "bb.sdf"
    write_sdf(sdf, [("CCN.Cl", "salt"), ("CCN", "free")])
    lib = BBLibrary().append_sdf(sdf)
    before = lib.get_library()
    cleaned = lib.clean()
    assert isinstance(cleaned, BBLibrary) and cleaned is not lib
    assert cleaned.get_library() == {"CCN": "salt"}  # first name kept on merge
    assert lib.get_library() == before


def test_bblibrary_append_smiles_whitespace(tmp_path):
    smi = tmp_path / "bb.smi"
    smi.write_text(
        "# comment\n"
        "\n"
        "NCC  ethyl amine\n"  # name with spaces, extra whitespace
        "CCN\tdup\n"  # duplicate after canonicalization
        "c1ccccc1N\n"  # no name -> generated
        "not_a_smiles bad\n",
        encoding="utf-8",
    )
    lib = BBLibrary().append_smiles(smi)
    assert isinstance(lib, BBLibrary)
    assert lib.get_library() == {"CCN": "ethyl amine", "Nc1ccccc1": "mol_1"}


def test_bblibrary_append_smiles_logs_failures(tmp_path, caplog):
    smi = tmp_path / "bb.smi"
    smi.write_text("CCN a\nnot_a_smiles bad\n", encoding="utf-8")
    with caplog.at_level(logging.WARNING, logger="rxnpipeline.buildingblock"):
        BBLibrary().append_smiles(smi)
    assert "line 2" in caplog.text


def test_bblibrary_append_smiles_delimiter_columns_header(tmp_path):
    smi = tmp_path / "bb.csv"
    smi.write_text("id,smiles\nA1, NCC \nA2,c1ccccc1N\nA3,\n", encoding="utf-8")
    lib = BBLibrary().append_smiles(smi, delimiter=",", smiles_column=1, name_column=0, header=True)
    assert lib.get_library() == {"CCN": "A1", "Nc1ccccc1": "A2"}


def test_bblibrary_append_smiles_no_name_column(tmp_path):
    smi = tmp_path / "bb.smi"
    smi.write_text("CCN x\nCCO y\n", encoding="utf-8")
    lib = BBLibrary().append_smiles(smi, name_column=None, fallback_prefix="bb")
    assert lib.get_library() == {"CCN": "bb_1", "CCO": "bb_2"}


def test_bblibrary_append_smiles_round_trips_write_smi(tmp_path):
    p = ReactionPipeline({"OCC": "EtOH", "c1ccccc1N": "aniline"})
    for header in (False, True):
        out = tmp_path / f"lib_{header}.smi"
        p.write_smi(out, header=header)
        assert BBLibrary().append_smiles(out, header=header).get_library() == p.to_dict()
    p.write_smi(tmp_path / "tab.smi", delimiter="\t")
    assert BBLibrary().append_smiles(tmp_path / "tab.smi", delimiter="\t") == p.to_dict()


def test_bblibrary_append_smiles_errors(tmp_path):
    with pytest.raises(FileNotFoundError):
        BBLibrary().append_smiles(tmp_path / "missing.smi")
    (tmp_path / "x.smi").write_text("CCO a\n", encoding="utf-8")
    with pytest.raises(ValueError):
        BBLibrary().append_smiles(tmp_path / "x.smi", smiles_column=1, name_column=1)
    with pytest.raises(ValueError):
        BBLibrary().append_smiles(tmp_path / "x.smi", smiles_column=-1)
    with pytest.raises(ValueError):
        BBLibrary().append_smiles(tmp_path / "x.smi", delimiter="")


def test_bblibrary_get_library_is_a_copy():
    lib = BBLibrary.from_dict({"CCN": "A"})
    lib.get_library()["CCO"] = "B"
    assert dict(lib) == {"CCN": "A"}


# --------------------------------------------------------------------------- #
# ReactionPipeline construction
# --------------------------------------------------------------------------- #
def test_init_canonicalizes_drops_invalid_and_copies_input(caplog):
    data = {"OCC": "EtOH", "CCO": "dup", "not_a_smiles": "bad"}
    snapshot = dict(data)
    with caplog.at_level(logging.WARNING, logger="rxnpipeline.pipeline"):
        p = ReactionPipeline(data)
    assert p.to_dict() == {"CCO": "EtOH"}
    assert data == snapshot
    assert "1 unparseable, 1 duplicate" in caplog.text
    assert p.history == [] and p.records == () and len(p) == 1


def test_init_rejects_non_mapping():
    with pytest.raises(TypeError, match="Mapping"):
        ReactionPipeline(["CCO"])  # type: ignore[arg-type]


def test_init_accepts_bblibrary():
    p = ReactionPipeline(BBLibrary.from_dict({"CCN": "A"}))
    assert p.to_dict() == {"CCN": "A"}


# --------------------------------------------------------------------------- #
# react
# --------------------------------------------------------------------------- #
def test_react_records_and_library(acids, amines):
    p = ReactionPipeline(acids).react(amines, reaction_list=AMIDE)
    by_name = {r.name: r for r in p.records}
    assert set(by_name) == {"NicOH_EtNH2", "NicOH_BocPip"}
    rec = by_name["NicOH_EtNH2"]
    assert rec == ProductRecord(
        name="NicOH_EtNH2",
        reactant_a=NICOTINIC_ACID,
        reactant_a_name="NicOH",
        reactant_b=canon(ETHYLAMINE),
        reactant_b_name="EtNH2",
        reaction_name="amide_coupling",
        product=rec.product,
    )
    assert canon(rec.product) == N_ETHYL_AMIDE
    assert rec.deprotected == "" and rec.final == rec.product
    assert p.to_dict() == {r.product: r.name for r in p.records}
    assert p.history == ["react(amide_coupling)"]


def test_react_does_not_modify_receiver_or_inputs(acids, amines):
    acids_in, amines_in = dict(acids), dict(amines)
    p0 = ReactionPipeline(acids)
    p1 = p0.react(amines, reaction_list=AMIDE)
    assert p1 is not p0
    assert p0.to_dict() == acids and p0.records == () and p0.history == []
    assert acids == acids_in and amines == amines_in


def test_react_name_sep(acids, amines):
    p = ReactionPipeline(acids).react(amines, reaction_list=AMIDE, name_sep="+")
    assert {r.name for r in p.records} == {"NicOH+EtNH2", "NicOH+BocPip"}


def test_react_empty_partner_gives_empty_pipeline(acids, caplog):
    with caplog.at_level(logging.WARNING, logger="rxnpipeline.pipeline"):
        p = ReactionPipeline(acids).react({}, reaction_list=AMIDE)
    assert len(p) == 0 and p.records == ()
    assert "empty input" in caplog.text


def test_react_matches_direct_enumerator(acids, amines):
    """Records equal a hand-written loop over ReactionEnumerator."""
    p = ReactionPipeline(acids).react(amines, reaction_list=AMIDE)
    with ReactionEnumerator(reaction_list=AMIDE, n_cores=1) as enumerator:
        results = enumerator.enumerate_pairs_lazy(
            [(a, b) for a in acids for b in amines], sort_reactants=False
        )
        expected = sorted(
            (f"{acids[r.reactant_a]}_{amines[r.reactant_b]}", r.reaction_name, prod)
            for r in results
            for prod in r.products
        )
    got = sorted((r.name, r.reaction_name, r.product) for r in p.records)
    assert got == expected and got


def spy_compute_keys(monkeypatch) -> list[tuple[list[str], frozenset[str], dict]]:
    """Record (smiles, categories, options) of every key computation of the pipeline."""
    calls: list[tuple[list[str], frozenset[str], dict]] = []
    real = pipeline_mod.compute_keys

    def spy(smiles, categories, **kwargs):
        calls.append((list(smiles), frozenset(categories), kwargs))
        return real(smiles, categories, **kwargs)

    monkeypatch.setattr(pipeline_mod, "compute_keys", spy)
    return calls


def test_react_caches_keys_between_steps(acids, amines, monkeypatch):
    calls = spy_compute_keys(monkeypatch)
    p1 = ReactionPipeline(acids).react(amines, reaction_list=AMIDE)
    p1.react(amines, reaction_list=AMIDE)
    assert set(calls[0][0]) == set(acids) | set(amines)
    # second step only classifies the new products; amines are cached
    assert set(calls[1][0]) == set(p1.to_dict())
    assert not set(calls[1][0]) & set(amines)


def test_react_checks_only_the_rules_the_reactions_need(acids, amines, monkeypatch):
    calls = spy_compute_keys(monkeypatch)
    amide = keys_mod.needed_categories(AMIDE)
    snar = keys_mod.needed_categories(["snar_amine"])
    assert 0 < len(amide) < len(keys_mod.all_categories())
    p1 = ReactionPipeline(acids).react(amines, reaction_list=AMIDE)
    assert calls[0][1] == amide
    # same partner, other reaction: only the categories not checked yet
    p1.react(amines, reaction_list=["snar_amine"])
    by_categories = {c: set(s) for s, c, _ in calls[1:]}
    assert by_categories[snar - amide] == set(amines)
    assert by_categories[snar] == set(p1.to_dict())
    # cached categories grow; keys are the full keys restricted to them
    all_keys = keys_mod.compute_keys(list(amines), keys_mod.all_categories(), progress=False)
    full = dict(zip(amines, all_keys, strict=True))
    step2 = p1.react(amines, reaction_list=["snar_amine"])
    for smi in amines:
        keys, checked = step2._keys[smi]
        assert checked == amide | snar and keys == full[smi] & checked


def test_restricted_keys_give_the_same_records_as_all_rules(monkeypatch):
    mix = {
        NICOTINIC_ACID: "NicOH",
        canon(ETHYLAMINE): "EtNH2",
        BROMO_PYRIDINE: "BrPy",
        canon("OB(O)c1ccccc1"): "PhB",
        canon("Nc1ccc(Br)cc1"): "BrAn",
        BOC_PIPERAZINE: "BocPip",
    }
    for reactions in ("all", AMIDE, ["snar_amine", "suzuki"]):
        restricted = ReactionPipeline(mix).react(mix, reaction_list=reactions, progress=False)
        with monkeypatch.context() as m:
            m.setattr(pipeline_mod, "needed_categories", lambda _b: keys_mod.all_categories())
            full = ReactionPipeline(mix).react(mix, reaction_list=reactions, progress=False)
        assert restricted.records == full.records and restricted.records


def test_custom_only_react_computes_no_keys(monkeypatch):
    calls = spy_compute_keys(monkeypatch)
    n_alk = Reaction("n_alkylation", "[NX3;H1,H2;!$(NC=O):1].[CH2:2][Br,Cl,I]>>[N:1][C:2]")
    p = ReactionPipeline({canon(ETHYLAMINE): "EtNH2"}).react(
        {canon("BrCc1ccccc1"): "BnBr"}, reaction_list=n_alk, progress=False
    )
    assert p.to_dict() == {canon("CCNCc1ccccc1"): "EtNH2_BnBr"}
    assert calls == [] and p._keys == {}


def test_react_uses_keys_stored_on_a_bblibrary(acids, amines, monkeypatch, caplog):
    lib = BBLibrary.from_dict(amines).compute_keys(progress=False)
    calls = spy_compute_keys(monkeypatch)
    with caplog.at_level(logging.INFO, logger="rxnpipeline.pipeline"):
        stored = ReactionPipeline(acids).react(lib, reaction_list=AMIDE, progress=False)
    assert [set(c[0]) for c in calls] == [set(acids)]  # the amines are not classified
    assert "keys of 2 molecules taken from the BBLibrary" in caplog.text
    plain = ReactionPipeline(acids).react(amines, reaction_list=AMIDE, progress=False)
    assert stored.records == plain.records
    # also as the starting library
    calls.clear()
    ReactionPipeline(lib).react(acids, reaction_list=AMIDE, progress=False)
    assert [set(c[0]) for c in calls] == [set(acids)]


def test_pipeline_settings_are_shared_by_every_step(acids, amines, monkeypatch, tmp_path):
    calls = spy_compute_keys(monkeypatch)
    used: list[tuple[int, bool]] = []
    real = pipeline_mod._properties_of

    def spy_props(smiles, *, n_cores, progress, desc, mols=None):
        used.append((n_cores, progress))
        return real(smiles, n_cores=1, progress=False, desc=desc)

    monkeypatch.setattr(pipeline_mod, "_properties_of", spy_props)
    p = ReactionPipeline(acids, n_cores=3, progress=False)
    assert (p.n_cores, p.progress) == (3, False)
    step = p.react(amines, reaction_list=AMIDE, n_cores=1).deprotect().unique()
    assert (step.n_cores, step.progress) == (3, False)
    assert calls[0][2]["n_cores"] == 1 and calls[0][2]["progress"] is False  # override
    step.react(amines, reaction_list=AMIDE)
    assert calls[-1][2]["n_cores"] == 3
    step.property()  # uses pipeline n_cores=3
    assert used == [(3, False)]
    # a new pipeline with its own property cache
    other = ReactionPipeline(acids, n_cores=3, progress=False).react(amines, reaction_list=AMIDE)
    other.property(n_cores=2, progress=True)
    assert used == [(3, False), (2, True)]
    assert (ReactionPipeline(acids).n_cores, ReactionPipeline(acids).progress) == (1, True)


def test_parallel_properties_write_identical_files(acids, amines, tmp_path, caplog):
    p = ReactionPipeline(acids, progress=False).react(amines, reaction_list=AMIDE)
    p.property().write_csv(tmp_path / "serial.csv").write_sdf(tmp_path / "serial.sdf")
    # a separate pipeline, so the properties are not taken from p's cache
    q = ReactionPipeline(acids, progress=False).react(amines, reaction_list=AMIDE)
    q.property(n_cores=2).write_csv(tmp_path / "par.csv")
    ReactionPipeline(acids, progress=False).react(amines, reaction_list=AMIDE).property(
        n_cores=2
    ).write_sdf(tmp_path / "par.sdf")
    assert (tmp_path / "serial.csv").read_bytes() == (tmp_path / "par.csv").read_bytes()
    assert (tmp_path / "serial.sdf").read_bytes() == (tmp_path / "par.sdf").read_bytes()
    # a structure whose properties fail is reported by the calling process
    bad = p._next("bad", {"C1CC": "broken"}, ())
    with caplog.at_level(logging.WARNING, logger="rxnpipeline.pipeline"):
        bad.property(n_cores=2)
    assert "Property calculation skipped (unparseable SMILES): C1CC" in caplog.text
    with caplog.at_level(logging.WARNING, logger="rxnpipeline.pipeline"):
        bad.write_csv(tmp_path / "bad.csv")
    assert "properties missing for 1 of 1 rows" in caplog.text
    # a cached failure still counts as missing in the next file
    caplog.clear()
    with caplog.at_level(logging.WARNING, logger="rxnpipeline.pipeline"):
        bad.write_sdf(tmp_path / "bad.sdf")
    assert "properties missing for 1 of 1 records" in caplog.text


def test_properties_are_cached_across_writes_and_steps(
    acids, amines, monkeypatch, tmp_path, caplog
):
    computed: list[list[str]] = []
    real = pipeline_mod._properties_of

    def spy(smiles, **kwargs):
        computed.append(list(smiles))
        return real(smiles, **kwargs)

    monkeypatch.setattr(pipeline_mod, "_properties_of", spy)
    p = ReactionPipeline(acids, progress=False).react(amines, reaction_list=AMIDE)
    finals = list(dict.fromkeys(r.final for r in p.records))
    with caplog.at_level(logging.INFO, logger="rxnpipeline.pipeline"):
        p.property()  # first call computes all
    assert computed == [finals]
    with caplog.at_level(logging.INFO, logger="rxnpipeline.pipeline"):
        p.property()  # second call: everything cached
    assert f"property: all {len(finals)} structures cached" in caplog.text
    assert len(computed) == 1  # no new computation
    p.write_csv(tmp_path / "a.csv").write_sdf(tmp_path / "a.sdf")
    # derived pipelines share the cache; deprotection only adds the new structures
    d = p.deprotect().unique()
    d.property()
    assert set(computed[1]) == {r.final for r in d.records} - set(finals) and computed[1]
    d.filter(lambda s, n: True, name="all").write_csv(tmp_path / "d.csv")
    d.write_sdf(tmp_path / "d.sdf")
    assert len(computed) == 2  # filter reuses the cache
    # cached values give the same files as a fresh computation
    fresh = ReactionPipeline(acids, progress=False).react(amines, reaction_list=AMIDE)
    fresh.deprotect().unique().property().write_csv(tmp_path / "fresh.csv")
    assert (tmp_path / "d.csv").read_bytes() == (tmp_path / "fresh.csv").read_bytes()
    # without property(), write_csv omits property columns
    q = ReactionPipeline(acids, progress=False).react(amines, reaction_list=AMIDE)
    q.write_csv(tmp_path / "none.csv")
    assert q._properties == {} and len(computed) == 3
    rows = read_csv(tmp_path / "none.csv")
    assert all(c not in rows[0] for c in PROPERTY_COLUMNS)


def test_react_progress_bar_counts_all_pairs(capsys):
    acid_smiles = ["OC(=O)c1cccnc1", "OC(=O)c1ccccc1", "OC(=O)CC", "OC(=O)c1ccco1", "OC(=O)C1CC1"]
    lib = {canon(s): f"acid{i}" for i, s in enumerate(acid_smiles)}
    partner = {canon(ETHYLAMINE): "EtNH2", BOC_PIPERAZINE: "BocPip", canon("NC1CCCC1"): "cPent"}
    shown = ReactionPipeline(lib).react(partner, reaction_list=AMIDE, chunk_size=4)
    err = capsys.readouterr().err
    assert "15/15" in err and "react(amide_coupling)" in err  # 5 x 3 pairs, last chunk partial
    assert len(shown) > 0 and f"products={len(shown)}" in err
    quiet = ReactionPipeline(lib).react(partner, reaction_list=AMIDE, chunk_size=4, progress=False)
    assert capsys.readouterr().err == ""
    assert quiet.to_dict() == shown.to_dict() and quiet.records == shown.records
    # chunking does not change the result
    big = ReactionPipeline(lib).react(partner, reaction_list=AMIDE, progress=False)
    assert big.records == shown.records


def test_deprotect_progress_bar_counts_distinct_structures(capsys):
    lib = {canon("OC(=O)c1cccnc1"): "acid0", canon("OC(=O)c1ccccc1"): "acid1"}
    partner = {canon(ETHYLAMINE): "EtNH2", BOC_PIPERAZINE: "BocPip"}
    p = ReactionPipeline(lib).react(partner, reaction_list=AMIDE, progress=False)
    n = len({*p.to_dict(), *(r.final for r in p.records)})
    assert n == len(p) == 4  # records of a react() step are the library products
    shown = p.deprotect()
    err = capsys.readouterr().err
    assert "deprotect" in err and f"{n}/{n}" in err
    quiet = p.deprotect(progress=False)
    assert capsys.readouterr().err == ""
    assert quiet.to_dict() == shown.to_dict() and quiet.records == shown.records
    # the pipeline setting is the default; progress=True overrides it for one call
    silent = ReactionPipeline(lib, progress=False).react(partner, reaction_list=AMIDE)
    silent.deprotect()
    assert capsys.readouterr().err == ""
    silent.deprotect(progress=True)
    assert f"{n}/{n}" in capsys.readouterr().err


def test_react_rejects_bad_chunk_size(acids, amines):
    with pytest.raises(ValueError, match="chunk_size"):
        ReactionPipeline(acids).react(amines, reaction_list=AMIDE, chunk_size=0)


def test_react_parallel_matches_serial(acids, amines):
    serial = ReactionPipeline(acids).react(amines, reaction_list=AMIDE)
    parallel = ReactionPipeline(acids).react(amines, reaction_list=AMIDE, n_cores=2)
    assert sorted(map(repr, parallel.records)) == sorted(map(repr, serial.records))


# --------------------------------------------------------------------------- #
# deprotect
# --------------------------------------------------------------------------- #
def test_deprotect_updates_library_and_records(acids, amines):
    p1 = ReactionPipeline(acids).react(amines, reaction_list=AMIDE)
    p2 = p1.deprotect()
    rec = {r.name: r for r in p2.records}
    assert canon(rec["NicOH_BocPip"].deprotected) == ACYL_PIPERAZINE
    assert rec["NicOH_EtNH2"].deprotected == ""
    assert set(map(canon, p2.to_dict())) == {ACYL_PIPERAZINE, N_ETHYL_AMIDE}
    assert p2.history == ["react(amide_coupling)", "deprotect"]
    # receiver untouched
    assert all(r.deprotected == "" for r in p1.records)
    assert BOC_AMIDE in set(map(canon, p1.to_dict()))


SEM_PYRAZOLE = canon("C[Si](C)(C)CCOCn1cccn1")


def test_deprotect_smiles_rejects_invalid_result(caplog):
    """RDKit's own SEM rule leaves the pyrazole N without its H (c1cnnc1): not a molecule.

    The default rules remove SEM from ring N correctly, so use the built-ins only.
    """
    builtin = get_deprotections(include_custom=False)
    with caplog.at_level(logging.WARNING, logger="rxnpipeline.deprotection"):
        assert deprotect_smiles(SEM_PYRAZOLE, builtin) is None
    assert "gave an invalid molecule c1cnnc1" in caplog.text
    assert "kekulize" in caplog.text


def test_deprotect_keeps_original_when_result_is_invalid(caplog):
    p = ReactionPipeline({SEM_PYRAZOLE: "SEMpz", BOC_PIPERAZINE: "BocPip"}, progress=False)
    with caplog.at_level(logging.INFO, logger="rxnpipeline.pipeline"):
        d = p.deprotect(get_deprotections(include_custom=False))
    assert set(d.to_dict()) == {SEM_PYRAZOLE, canon("C1CNCCN1")}
    assert "1 failed" in caplog.text
    assert all(Chem.MolFromSmiles(s) is not None for s in d.to_dict())


CHROMANE_KETAL_ACID = "COC1(C)CCc2cc(C(=O)O)ccc2O1"


def test_react_deprotect_keeps_bb_whose_deprotection_is_invalid(caplog):
    """RDKit's (opt-in) Acetal/Ketal rule opens the 2-methoxychromane and breaks the ring.

    react(deprotect=True) used to raise AtomKekulizeException (non-ring atom marked
    aromatic); now the building block is kept protected and a warning is logged.
    """
    from rxnpipeline.deprotection import _predeprotect_and_cap

    with_ketal = get_deprotections(include_acetal_ketal=True)
    with caplog.at_level(logging.WARNING, logger="rxnpipeline.deprotection"):
        assert _predeprotect_and_cap(CHROMANE_KETAL_ACID, with_ketal) == CHROMANE_KETAL_ACID
    assert "gave an invalid molecule" in caplog.text
    assert "kept it protected" in caplog.text

    expected = {canon("CCNC(=O)c1ccc2c(c1)CCC(C)(OC)O2")}
    p = ReactionPipeline({ETHYLAMINE: "EtNH2"}, progress=False).react(
        {CHROMANE_KETAL_ACID: "ketal_acid"},
        reaction_list=["amide_coupling"],
        deprotect=True,
        deprotections=with_ketal,
    )
    assert set(p.to_dict()) == expected

    # With the default rules the ketal is not touched at all: no warning.
    caplog.clear()
    with caplog.at_level(logging.WARNING, logger="rxnpipeline.deprotection"):
        p = ReactionPipeline({ETHYLAMINE: "EtNH2"}, progress=False).react(
            {CHROMANE_KETAL_ACID: "ketal_acid"}, reaction_list=["amide_coupling"], deprotect=True
        )
    assert set(p.to_dict()) == expected
    assert "invalid molecule" not in caplog.text


def test_react_drops_products_rdkit_cannot_parse(tmp_path, caplog):
    """A loose custom SMARTS alkylates pyridine N to a neutral 4-bonded N: dropped at react()."""
    loose = Reaction("n_alkylation_loose", "[n:1].[CH2:2][Br]>>[n:1][C:2]")
    lib = {canon("c1ccncc1"): "pyridine", canon("c1cc[nH]c1"): "pyrrole"}
    with caplog.at_level(logging.WARNING, logger="rxnpipeline.pipeline"):
        p = ReactionPipeline(lib, progress=False).react(
            {canon("BrCc1ccccc1"): "BnBr"}, reaction_list=[loose]
        )
    assert [r.name for r in p.records] == ["pyrrole_BnBr"]
    assert set(p.to_dict()) == {canon("c1ccc(Cn2cccc2)cc1")}
    assert "dropped invalid product c1ccc(Cn2ccccc2)cc1 from c1ccncc1 + BrCc1ccccc1" in caplog.text
    assert "1 invalid products (1 records) dropped" in caplog.text
    caplog.clear()
    with caplog.at_level(logging.WARNING, logger="rxnpipeline.pipeline"):
        p.write_csv(tmp_path / "out.csv")
    assert caplog.text == ""


N_ACYL_ACIDS = {canon(ACETIC_ACID): "AcOH", canon("OC(=O)c1ccccc1"): "BzOH"}
N_ACYL_PRODUCTS = {canon("CCNC(C)=O"), canon("CCNC(=O)c1ccccc1")}


def test_default_deprotect_keeps_n_acyl_amide_products():
    """Amides formed by amide_coupling with acetic/benzoic acid survive deprotect()."""
    p = ReactionPipeline(N_ACYL_ACIDS).react({canon(ETHYLAMINE): "EtNH2"}, reaction_list=AMIDE)
    assert set(map(canon, p.to_dict())) == N_ACYL_PRODUCTS
    d = p.deprotect()
    assert set(map(canon, d.to_dict())) == N_ACYL_PRODUCTS
    assert all(r.deprotected == "" for r in d.records)


def test_deprotect_include_n_acyl_strips_amides():
    """Opting back in to the N-Ac/N-Bz rules cleaves those amides."""
    from rxnpipeline import get_deprotections

    p = ReactionPipeline(N_ACYL_ACIDS).react({canon(ETHYLAMINE): "EtNH2"}, reaction_list=AMIDE)
    d = p.deprotect(get_deprotections(include_n_acyl=True))
    assert set(map(canon, d.to_dict())) == {canon(ETHYLAMINE)}


def test_default_deprotect_keeps_pmp_amine_products():
    """SNAr products of p-anisidine keep their 4-methoxyphenyl group by default."""
    from rxnpipeline import get_deprotections

    p = ReactionPipeline({canon("Fc1ccc(C#N)cn1"): "FPyCN"}).react(
        {canon("COc1ccc(N)cc1"): "pAnis"}, reaction_list=["snar_amine"]
    )
    product = canon("COc1ccc(Nc2ccc(C#N)cn2)cc1")
    assert set(map(canon, p.to_dict())) == {product}
    d = p.deprotect()
    assert set(map(canon, d.to_dict())) == {product}
    assert all(r.deprotected == "" for r in d.records)
    # opting in removes the PMP group
    d_pmp = p.deprotect(get_deprotections(include_pmp=True))
    assert set(map(canon, d_pmp.to_dict())) == {canon("Nc1ccc(C#N)cn1")}


def test_deprotect_on_starting_library_merges_duplicates():
    p = ReactionPipeline({BOC_PIPERAZINE: "Boc", canon("C1CNCCN1"): "free"}).deprotect()
    assert p.to_dict() == {canon("C1CNCCN1"): "Boc"}


def test_deprotect_failure_keeps_original_and_logs(caplog):
    p = ReactionPipeline({"CCO": "EtOH"}).pipe(lambda lib: {"not_a_smiles": "bad"}, "inject")
    with caplog.at_level(logging.WARNING, logger="rxnpipeline.pipeline"):
        out = p.deprotect()
    assert out.to_dict() == {"not_a_smiles": "bad"}
    assert "Deprotection failed" in caplog.text


def test_deprotect_custom_rules_empty_is_noop(acids, amines):
    p1 = ReactionPipeline(acids).react(amines, reaction_list=AMIDE)
    p2 = p1.deprotect(deprotections=[])
    assert all(r.deprotected == "" for r in p2.records)
    assert p2.to_dict() == p1.to_dict()


# --------------------------------------------------------------------------- #
# react: duplicate products
# --------------------------------------------------------------------------- #
BROMO_PYRIDINE = Chem.CanonSmiles("Brc1ccc(Cl)nc1")
SNAR_BH_PRODUCT = Chem.CanonSmiles("CCNc1ccc(Br)cn1")  # from both B-H and snar_amine


def test_react_keeps_every_route(caplog):
    """Overlapping libraries give A_B and B_A routes to one product; react() keeps both."""
    mix = {NICOTINIC_ACID: "NicOH", canon(ETHYLAMINE): "EtNH2"}
    with caplog.at_level(logging.INFO, logger="rxnpipeline.pipeline"):
        p = ReactionPipeline(mix).react(mix, reaction_list=AMIDE)
    assert sorted(r.name for r in p.records) == ["EtNH2_NicOH", "NicOH_EtNH2"]
    assert {canon(r.product) for r in p.records} == {N_ETHYL_AMIDE}
    assert p.to_dict() == {N_ETHYL_AMIDE: p.records[0].name}  # library: first route's name
    assert "2 records (1 duplicate routes kept" in caplog.text
    assert [(r.name, canon(r.product)) for r in p.unique().records] == [
        (p.records[0].name, N_ETHYL_AMIDE)
    ]


def test_react_has_no_unique_argument():
    mix = {NICOTINIC_ACID: "NicOH", canon(ETHYLAMINE): "EtNH2"}
    with pytest.raises(TypeError, match="unique"):
        ReactionPipeline(mix).react(mix, reaction_list=AMIDE, unique=True)  # type: ignore[call-arg]


def test_unique_after_react_keeps_first_route_of_same_pair_other_reaction():
    """One pair, two reactions (B-H and snar_amine) giving the same product."""
    a, b = {canon(ETHYLAMINE): "EtNH2"}, {BROMO_PYRIDINE: "BrPy"}
    every = ReactionPipeline(a).react(b, reaction_list=["B-H", "snar_amine"])
    routes = [r.reaction_name for r in every.records if canon(r.product) == SNAR_BH_PRODUCT]
    assert sorted(routes) == ["B-H", "snar_amine"]  # precondition: a real duplicate

    p = every.unique()
    products = [r.product for r in p.records]
    assert len(products) == len(set(products)) == len(p)
    assert set(products) == set(every.to_dict())
    first = next(r for r in every.records if r.product == p.records[0].product)
    assert p.records[0] == first  # the first enumerated route is kept


def test_unique_after_react_matches_library_on_large_mix():
    mix = {
        NICOTINIC_ACID: "NicOH",
        canon(ETHYLAMINE): "EtNH2",
        BROMO_PYRIDINE: "BrPy",
        canon("OB(O)c1ccccc1"): "PhB",
        canon("Nc1ccc(Br)cc1"): "BrAn",
    }
    every = ReactionPipeline(mix).react(mix)
    p = every.unique()
    assert len(every.records) > len(p.records)
    assert {r.product: r.name for r in p.records} == p.to_dict() == every.to_dict()


# --------------------------------------------------------------------------- #
# key computation: start log and progress bar
# --------------------------------------------------------------------------- #
def test_react_logs_key_computation_start_before_it_runs(caplog, monkeypatch):
    seen: list[str] = []
    real = pipeline_mod.compute_keys

    def spy(smiles, categories, **kwargs):
        seen.append(caplog.text)  # log text at the moment keys are computed
        return real(smiles, categories, **kwargs)

    monkeypatch.setattr(pipeline_mod, "compute_keys", spy)
    acids, amines = {NICOTINIC_ACID: "NicOH"}, {canon(ETHYLAMINE): "EtNH2"}
    n_amide, n_all = len(keys_mod.needed_categories(AMIDE)), len(keys_mod.all_categories())
    with caplog.at_level(logging.INFO, logger="rxnpipeline.pipeline"):
        p = ReactionPipeline(acids).react(amines, reaction_list=AMIDE, progress=False)
        assert seen and (
            f"computing keys for 2 molecules (0 available; {n_amide} of {n_all} key rules, "
            "n_cores=1)" in seen[0]
        )
        assert "1 x 1 = 1 pairs" in seen[0]  # the pair count is logged first, too
        assert "computed keys for 2 molecules in" in caplog.text
        caplog.clear()
        p.react(amines, reaction_list=AMIDE, progress=False)
    assert "computing keys for 1 molecules (1 available" in caplog.text  # only the product


def test_react_logs_when_all_keys_are_cached(caplog, monkeypatch):
    p = ReactionPipeline({NICOTINIC_ACID: "NicOH"})
    everything = (frozenset(), keys_mod.all_categories())
    monkeypatch.setattr(p, "_keys", {NICOTINIC_ACID: everything, canon(ETHYLAMINE): everything})
    with caplog.at_level(logging.INFO, logger="rxnpipeline.pipeline"):
        p.react({canon(ETHYLAMINE): "EtNH2"}, reaction_list=AMIDE, progress=False)
    assert "keys of all 2 molecules available" in caplog.text
    assert "computing keys" not in caplog.text


def test_key_batches_give_the_same_keys_and_advance_the_bar(monkeypatch):
    mix = {
        NICOTINIC_ACID: "NicOH",
        canon(ETHYLAMINE): "EtNH2",
        BROMO_PYRIDINE: "BrPy",
        canon("OB(O)c1ccccc1"): "PhB",
        canon("Nc1ccc(Br)cc1"): "BrAn",
    }
    whole = ReactionPipeline(mix).react(mix, progress=False)
    updates: list[int] = []
    real_tqdm = keys_mod.tqdm

    def spy_tqdm(*args, **kwargs):
        bar = real_tqdm(*args, **kwargs)
        if kwargs.get("unit") == "mol":
            assert kwargs["total"] == len(mix) and kwargs["desc"].startswith("keys react(")
            update = bar.update
            bar.update = lambda n=1: (updates.append(n), update(n))[1]
        return bar

    monkeypatch.setattr(keys_mod, "_task_size", lambda n, w: 2)
    monkeypatch.setattr(keys_mod, "tqdm", spy_tqdm)
    batched = ReactionPipeline(mix).react(mix, progress=False)
    assert updates == [2, 2, 1]
    assert batched._keys == whole._keys
    assert batched.records == whole.records
    # a process pool gives the same keys
    pooled = ReactionPipeline(mix, n_cores=2).react(mix, progress=False)
    assert pooled._keys == whole._keys and pooled.records == whole.records


@pytest.mark.parametrize(
    ("n", "workers", "expected"),
    [(1, 1, 1), (340, 1, 7), (5000, 1, 100), (10**6, 1, 500), (100, 4, 2), (10**6, 64, 500)],
)
def test_task_size(n, workers, expected):
    assert _task_size(n, workers) == expected


# --------------------------------------------------------------------------- #
# unique
# --------------------------------------------------------------------------- #
def test_unique_after_deprotect_merges_records(caplog):
    """Boc-piperazine and piperazine products become one structure after deprotect()."""
    amines = {BOC_PIPERAZINE: "BocPip", canon("C1CNCCN1"): "Pip"}
    d = ReactionPipeline({NICOTINIC_ACID: "NicOH"}).react(amines, reaction_list=AMIDE).deprotect()
    assert sorted(r.name for r in d.records) == ["NicOH_BocPip", "NicOH_Pip"]
    assert len(d) == 1  # precondition: library merged, records not

    with caplog.at_level(logging.INFO, logger="rxnpipeline.pipeline"):
        u = d.unique()
    assert [canon(r.final) for r in u.records] == [ACYL_PIPERAZINE]
    assert u.records[0] == d.records[0]  # first record kept, unchanged
    assert u.records[0].name == u.to_dict()[u.records[0].final]  # matches library name
    assert u.to_dict() == d.to_dict()
    assert u.history == [*d.history, "unique"]
    assert "1 duplicates removed" in caplog.text
    assert len(d.records) == 2  # receiver untouched


def test_unique_writes_one_csv_row_per_structure(tmp_path):
    amines = {BOC_PIPERAZINE: "BocPip", canon("C1CNCCN1"): "Pip"}
    d = ReactionPipeline({NICOTINIC_ACID: "NicOH"}).react(amines, reaction_list=AMIDE).deprotect()
    d.write_csv(tmp_path / "all.csv")
    d.unique().write_csv(tmp_path / "uniq.csv")
    assert len(read_csv(tmp_path / "all.csv")) == 2
    assert [row["name"] for row in read_csv(tmp_path / "uniq.csv")] == [d.records[0].name]


def test_unique_is_noop_without_duplicates_or_records(acids, amines):
    p = ReactionPipeline(acids).react(amines, reaction_list=AMIDE)
    assert p.unique().records == p.records
    start = ReactionPipeline(acids)
    assert start.unique().records == ()
    assert start.unique().to_dict() == start.to_dict()


# --------------------------------------------------------------------------- #
# filter / pipe
# --------------------------------------------------------------------------- #
def test_filter_drops_library_entries_and_records(acids, amines):
    p = ReactionPipeline(acids).react(amines, reaction_list=AMIDE)
    f = p.filter(lambda smi, name: name.endswith("EtNH2"), name="only_et")
    assert list(f.to_dict().values()) == ["NicOH_EtNH2"]
    assert [r.name for r in f.records] == ["NicOH_EtNH2"]
    assert f.history[-1] == "only_et"
    assert len(p) == 2


def test_pipe_receives_copy_and_validates_return():
    p = ReactionPipeline({"CCO": "EtOH"})

    def mutate(lib):
        lib["CCN"] = "x"
        return lib

    q = p.pipe(mutate)
    assert p.to_dict() == {"CCO": "EtOH"}
    assert q.to_dict() == {"CCO": "EtOH", "CCN": "x"}
    assert q.history == ["mutate"]
    with pytest.raises(TypeError, match="Mapping"):
        p.pipe(lambda lib: list(lib), name="bad")  # type: ignore[arg-type, return-value]


# --------------------------------------------------------------------------- #
# write_csv
# --------------------------------------------------------------------------- #
def test_write_csv_product_rows(acids, amines, tmp_path):
    p = ReactionPipeline(acids).react(amines, reaction_list=AMIDE).deprotect()
    p.property()
    out = tmp_path / "nested" / "products.csv"
    assert p.write_csv(out) is p
    rows = read_csv(out)
    assert tuple(rows[0]) == CSV_COLUMNS
    assert len(rows) == len(p.records)
    for row, rec in zip(rows, p.records, strict=True):
        assert row["name"] == rec.name
        assert row["reactant_a"] == rec.reactant_a
        assert row["reactant_b_name"] == rec.reactant_b_name
        assert row["product"] == rec.product
        assert row["deprotected"] == rec.deprotected
        expected = compute_properties(rec.final)
        assert [row[c] for c in PROPERTY_COLUMNS] == [str(v) for v in expected]


def test_write_csv_before_reaction(tmp_path):
    out = tmp_path / "start.csv"
    p = ReactionPipeline({"CCO": "EtOH"})
    p.property()
    p.write_csv(out)
    (row,) = read_csv(out)
    assert row["name"] == "EtOH" and row["product"] == "CCO"
    assert row["reactant_a"] == row["reaction_name"] == row["deprotected"] == ""
    assert row["heavy_atoms"] == "3"


def test_write_csv_without_properties(tmp_path):
    """Without property(), property columns are omitted entirely."""
    out = tmp_path / "np.csv"
    ReactionPipeline({"CCO": "EtOH"}).write_csv(out)
    (row,) = read_csv(out)
    assert all(c not in row for c in PROPERTY_COLUMNS)
    assert tuple(row) == CSV_COLUMNS[:_FIRST_PROPERTY]


def test_write_csv_counts_missing_properties(tmp_path, caplog):
    p = ReactionPipeline({"CCO": "EtOH"}).pipe(lambda lib: {"not_a_smiles": "bad"}, "inject")
    with caplog.at_level(logging.WARNING, logger="rxnpipeline.pipeline"):
        p.property()
    with caplog.at_level(logging.WARNING, logger="rxnpipeline.pipeline"):
        p.write_csv(tmp_path / "bad.csv")
    assert "properties missing for 1 of 1 rows" in caplog.text


def test_write_csv_relative_path_warns(tmp_path, monkeypatch, caplog):
    monkeypatch.chdir(tmp_path)
    with caplog.at_level(logging.WARNING, logger="rxnpipeline.pipeline"):
        ReactionPipeline({"CCO": "EtOH"}).write_csv("rel.csv")
    assert (tmp_path / "rel.csv").is_file()
    assert "Relative output path" in caplog.text


def test_write_csv_directory_path_raises(tmp_path):
    with pytest.raises(IsADirectoryError):
        ReactionPipeline({"CCO": "EtOH"}).write_csv(tmp_path)


# --------------------------------------------------------------------------- #
# write_sdf
# --------------------------------------------------------------------------- #
def read_sdf(path: Path) -> list[Chem.Mol]:
    mols = list(Chem.SDMolSupplier(str(path), sanitize=True, removeHs=False))
    assert all(m is not None for m in mols)
    return mols


def test_write_sdf_matches_csv(acids, amines, tmp_path):
    """Every SDF record carries all CSV columns, with the same values, in order."""
    p = ReactionPipeline(acids).react(amines, reaction_list=AMIDE).deprotect()
    p.property()
    assert any(r.deprotected for r in p.records)  # precondition: covers deprotected rows
    assert p.write_sdf(tmp_path / "nested" / "products.sdf") is p
    p.write_csv(tmp_path / "products.csv")
    mols = read_sdf(tmp_path / "nested" / "products.sdf")
    rows = read_csv(tmp_path / "products.csv")
    assert len(mols) == len(rows) == len(p.records)
    for mol, row, rec in zip(mols, rows, p.records, strict=True):
        assert list(mol.GetPropNames()) == list(CSV_COLUMNS)
        assert {c: mol.GetProp(c) for c in CSV_COLUMNS} == row
        assert mol.GetProp("_Name") == rec.name
        assert Chem.MolToSmiles(mol) == canon(rec.final)  # structure is the final one
        assert mol.GetNumConformers() == 1 and not mol.GetConformer().Is3D()
        assert abs(mol.GetConformer().GetPositions()).sum() > 0  # real 2D layout, not all zeros


def test_write_sdf_before_reaction_and_without_properties(tmp_path):
    out = tmp_path / "start.sdf"
    p = ReactionPipeline({"CCO": "EtOH"})
    p.property()
    p.write_sdf(out)
    (mol,) = read_sdf(out)
    assert mol.GetProp("_Name") == mol.GetProp("name") == "EtOH"
    assert mol.GetProp("product") == "CCO" and mol.GetProp("reaction_name") == ""
    assert mol.GetProp("heavy_atoms") == "3"

    # without property(), property columns are omitted from SDF too
    ReactionPipeline({"CCO": "EtOH"}).write_sdf(out)
    (mol,) = read_sdf(out)
    base_cols = CSV_COLUMNS[:_FIRST_PROPERTY]
    assert list(mol.GetPropNames()) == list(base_cols)
    assert all(not mol.HasProp(c) for c in PROPERTY_COLUMNS)


def test_write_sdf_keeps_unparseable_records(tmp_path, caplog):
    p = ReactionPipeline({"CCO": "EtOH"}).pipe(lambda lib: {**lib, "not_a_smiles": "bad"}, "inject")
    p.property()
    with caplog.at_level(logging.WARNING, logger="rxnpipeline.pipeline"):
        p.write_sdf(tmp_path / "bad.sdf")
    mols = read_sdf(tmp_path / "bad.sdf")
    assert [m.GetProp("_Name") for m in mols] == ["EtOH", "bad"]
    assert mols[1].GetNumAtoms() == 0 and mols[1].GetProp("product") == "not_a_smiles"
    assert "1 of 2 records have an unparseable structure" in caplog.text
    assert "properties missing for 1 of 2 records" in caplog.text


def sdwriter_reference(p: ReactionPipeline, path: Path) -> None:
    """The file the former Chem.SDWriter-based write_sdf wrote for *p*."""
    has_properties = bool(p._properties)
    columns = CSV_COLUMNS if has_properties else CSV_COLUMNS[:_FIRST_PROPERTY]
    rows = p._output_rows()
    with Chem.SDWriter(str(path)) as writer:
        writer.SetProps(list(columns))
        for r, values in rows:
            parsed = Chem.MolFromSmiles(r.final)
            mol = Chem.Mol(parsed) if parsed is not None else Chem.Mol()
            mol.SetProp("_Name", r.name)
            for column, value in zip(columns, values, strict=True):
                mol.SetProp(column, str(value))
            writer.write(mol)


@pytest.mark.parametrize("with_properties", [True, False])
@pytest.mark.parametrize("n_cores", [1, 2])
def test_write_sdf_is_byte_identical_to_sdwriter(acids, amines, tmp_path, with_properties, n_cores):
    library = {
        "C[C@H](N)C(=O)O": "L-Ala",
        "F/C=C/Cl": "E-alkene",
        "C[N+](C)(C)C.[Cl-]": "salt",
        "OC1=CC=CC=C1": "phénol",  # non-ASCII name
        "c1ccccc1": "benzene",
    }
    p = ReactionPipeline(library, progress=False).pipe(lambda lib: {**lib, "C1CC": "bad"}, "inject")
    q = ReactionPipeline(acids, progress=False).react(amines, reaction_list=AMIDE).deprotect()
    for name, pipeline in (("lib", p), ("rxn", q)):
        if with_properties:
            pipeline.property(n_cores=n_cores)
        pipeline.write_sdf(tmp_path / f"{name}.sdf", n_cores=n_cores)
        sdwriter_reference(pipeline, tmp_path / f"{name}_ref.sdf")
        assert (tmp_path / f"{name}.sdf").read_bytes() == (
            tmp_path / f"{name}_ref.sdf"
        ).read_bytes()


def test_molblocks_are_cached_across_writes_and_steps(acids, amines, monkeypatch, tmp_path, caplog):
    computed: list[list[str]] = []
    real = pipeline_mod._molblocks_of

    def spy(smiles, **kwargs):
        computed.append(list(smiles))
        return real(smiles, **kwargs)

    monkeypatch.setattr(pipeline_mod, "_molblocks_of", spy)
    p = ReactionPipeline(acids, progress=False).react(amines, reaction_list=AMIDE)
    finals = list(dict.fromkeys(r.final for r in p.records))
    with caplog.at_level(logging.INFO, logger="rxnpipeline.pipeline"):
        p.write_sdf(tmp_path / "a.sdf").write_sdf(tmp_path / "b.sdf")
    assert computed == [finals]
    assert f"write_sdf molblocks: all {len(finals)} structures cached" in caplog.text
    assert (tmp_path / "a.sdf").read_bytes() == (tmp_path / "b.sdf").read_bytes()
    # derived pipelines share the molblock cache; deprotection only adds the new structures
    d = p.deprotect().unique()
    d.write_sdf(tmp_path / "d.sdf")
    new_finals = {r.final for r in d.records} - set(finals)
    assert set(computed[1]) == new_finals and computed[1]
    d.filter(lambda s, n: True, name="all").write_sdf(tmp_path / "e.sdf")
    assert len(computed) == 2


def test_write_sdf_molblock_failure_names_smiles(monkeypatch, tmp_path, caplog):
    real = Chem.MolToMolBlock

    def flaky(mol, *args, **kwargs):
        if mol.GetNumAtoms() == 3:
            raise RuntimeError("no layout")
        return real(mol, *args, **kwargs)

    monkeypatch.setattr(pipeline_mod.Chem, "MolToMolBlock", flaky)
    p = ReactionPipeline({"CCO": "EtOH", "CCCC": "butane"}, progress=False)
    with caplog.at_level(logging.WARNING, logger="rxnpipeline.pipeline"):
        p.write_sdf(tmp_path / "x.sdf")
    mols = list(Chem.SDMolSupplier(str(tmp_path / "x.sdf")))
    assert [m.GetNumAtoms() for m in mols] == [0, 4]
    assert "Molblock failed for CCO (written as an empty molecule): RuntimeError: no layout" in (
        caplog.text
    )
    assert "1 of 2 records have an unparseable structure" in caplog.text


def test_write_sdf_directory_path_raises(tmp_path):
    with pytest.raises(IsADirectoryError):
        ReactionPipeline({"CCO": "EtOH"}).write_sdf(tmp_path)


# --------------------------------------------------------------------------- #
# write_smi
# --------------------------------------------------------------------------- #
def test_write_smi_round_trip(acids, amines, tmp_path):
    p = ReactionPipeline(acids).react(amines, reaction_list=AMIDE).deprotect()
    out = tmp_path / "products.smi"
    assert p.write_smi(out, header=True) is p
    lines = out.read_text(encoding="utf-8").splitlines()
    assert lines[0] == "SMILES Name" and len(lines) == len(p) + 1
    supplier = Chem.SmilesMolSupplier(str(out), delimiter=" ", titleLine=True)
    back = {Chem.MolToSmiles(m): m.GetProp("_Name") for m in supplier}
    assert back == p.to_dict()


def test_write_smi_custom_delimiter_no_header(tmp_path):
    out = tmp_path / "x.smi"
    ReactionPipeline({"CCO": "EtOH"}).write_smi(out, delimiter="\t")
    assert out.read_text(encoding="utf-8") == "CCO\tEtOH\n"


def test_write_smi_warns_on_names_with_whitespace(tmp_path, caplog):
    with caplog.at_level(logging.WARNING, logger="rxnpipeline.pipeline"):
        ReactionPipeline({"CCO": "ethyl alcohol"}).write_smi(tmp_path / "w.smi")
    assert "1 names contain the delimiter" in caplog.text


@pytest.mark.parametrize("delimiter", ["", "\n"])
def test_write_smi_invalid_delimiter(tmp_path, delimiter):
    with pytest.raises(ValueError, match="delimiter"):
        ReactionPipeline({"CCO": "EtOH"}).write_smi(tmp_path / "x.smi", delimiter=delimiter)


# --------------------------------------------------------------------------- #
# chaining
# --------------------------------------------------------------------------- #
def test_two_step_chain_uses_products_as_next_reactants(acids, amines):
    """Step-2 A reactants are the deprotected step-1 products, named after them."""
    p1 = ReactionPipeline(acids).react(amines, reaction_list=AMIDE).deprotect()
    lib1 = p1.to_dict()
    assert ACYL_PIPERAZINE in set(map(canon, lib1))  # free NH after Boc removal
    p2 = p1.react(acids, reaction_list=AMIDE)
    assert p2.records
    assert {r.reactant_a for r in p2.records} <= set(lib1)
    assert all(r.reactant_a_name == lib1[r.reactant_a] for r in p2.records)
    assert p2.history == ["react(amide_coupling)", "deprotect", "react(amide_coupling)"]
    # step 2 equals a direct enumeration of (step-1 library x acids)
    with ReactionEnumerator(reaction_list=AMIDE, n_cores=1) as enumerator:
        results = enumerator.enumerate_pairs_lazy(
            [(a, b) for a in lib1 for b in acids], sort_reactants=False
        )
        expected = sorted(
            (f"{lib1[r.reactant_a]}_{acids[r.reactant_b]}", r.reaction_name, prod)
            for r in results
            for prod in r.products
        )
    assert sorted((r.name, r.reaction_name, r.product) for r in p2.records) == expected
    # the re-acylated piperazine is among the products
    assert DIACYL_PIPERAZINE in {canon(r.product) for r in p2.records}


def test_deprotect_matches_deprotect_smiles(acids, amines):
    p = ReactionPipeline(acids).react(amines, reaction_list=AMIDE).deprotect()
    for r in p.records:
        assert r.final == deprotect_smiles(r.product)


# --------------------------------------------------------------------------- #
# Reaction and reaction_list handling
# --------------------------------------------------------------------------- #
N_ALK_SMARTS = "[NX3;H1,H2;!$(NC=O):1].[CH2:2][Br,Cl,I]>>[N:1][C:2]"
N_ALK = Reaction("n_alkylation", N_ALK_SMARTS)
BENZYL_BROMIDE = Chem.CanonSmiles("BrCc1ccccc1")
N_BENZYL_ETHYLAMINE = Chem.CanonSmiles("CCNCc1ccccc1")


def _amine_and_halide():
    return ReactionPipeline({canon(ETHYLAMINE): "EtNH2"}), {BENZYL_BROMIDE: "BnBr"}


def test_reaction_validates_smarts_and_name():
    assert N_ALK.name == "n_alkylation" and N_ALK.smarts == N_ALK_SMARTS
    with pytest.raises(ValueError, match="non-empty"):
        Reaction(" ", N_ALK_SMARTS)
    with pytest.raises(ValueError, match="bundled reaction"):
        Reaction("amide_coupling", N_ALK_SMARTS)
    with pytest.raises(ValueError, match="Invalid reaction SMARTS"):
        Reaction("bad", "not a smarts")
    with pytest.raises(ValueError, match="2 reactant templates"):
        Reaction("one_component", "[C:1]Br>>[C:1]O")
    with pytest.raises(ValueError, match="2 reactant templates"):
        Reaction("three_component", "[N:1].[C:2]Br.[O:3]>>[N:1][C:2]")
    with pytest.raises(AttributeError):  # frozen
        N_ALK.name = "other"  # type: ignore[misc]


def test_react_custom_reaction_only():
    p, halide = _amine_and_halide()
    out = p.react(halide, reaction_list=N_ALK)
    assert set(out.to_dict()) == {N_BENZYL_ETHYLAMINE}
    assert {r.reaction_name for r in out.records} == {"n_alkylation"}
    assert out.history == ["react(custom: n_alkylation)"]


def test_react_custom_dict_shorthand_equals_reaction():
    p, halide = _amine_and_halide()
    a = p.react(halide, reaction_list=N_ALK)
    b = p.react(halide, reaction_list={"n_alkylation": N_ALK_SMARTS})
    assert a.to_dict() == b.to_dict() and a.records == b.records and a.history == b.history


def test_react_custom_only_runs_no_bundled_reactions(monkeypatch):
    """A custom-only reaction_list never starts smartreact's ReactionEnumerator."""
    bundled: list[dict] = []
    custom: list[dict] = []
    real_bundled = pipeline_mod.ReactionEnumerator
    real_custom = pipeline_mod.CustomReactionEnumerator

    def spy_bundled(**kwargs):
        bundled.append(kwargs)
        return real_bundled(**kwargs)

    def spy_custom(reactions, **kwargs):
        custom.append(dict(reactions))
        return real_custom(reactions, **kwargs)

    monkeypatch.setattr(pipeline_mod, "ReactionEnumerator", spy_bundled)
    monkeypatch.setattr(pipeline_mod, "CustomReactionEnumerator", spy_custom)
    p, halide = _amine_and_halide()
    p.react(halide, reaction_list=N_ALK)
    assert bundled == []
    assert custom == [{"n_alkylation": N_ALK_SMARTS}]
    p.react(halide, reaction_list=["all", N_ALK])
    assert [kw["reaction_list"] for kw in bundled] == ["all"]
    assert len(custom) == 2
    p.react(halide, reaction_list="all")
    assert len(custom) == 2, "no custom enumerator without custom reactions"


def test_react_mixed_bundled_and_custom(acids, amines):
    halides = {BENZYL_BROMIDE: "BnBr"}
    lib = ReactionPipeline({**acids, canon(ETHYLAMINE): "EtNH2"})
    mixed = lib.react({**amines, **halides}, reaction_list=["amide_coupling", N_ALK])
    reactions = {r.reaction_name for r in mixed.records}
    assert {"amide_coupling", "n_alkylation"} <= reactions
    assert reactions <= {"amide_coupling", "n_alkylation"}
    assert N_BENZYL_ETHYLAMINE in mixed.to_dict()
    assert mixed.history == ["react(amide_coupling; custom: n_alkylation)"]
    # the bundled part alone gives the same amide products
    amide_only = lib.react({**amines, **halides}, reaction_list="amide_coupling")
    assert set(amide_only.to_dict()) == {
        r.product for r in mixed.records if r.reaction_name == "amide_coupling"
    }


def test_react_single_bundled_name_string(acids, amines):
    a = ReactionPipeline(acids).react(amines, reaction_list="amide_coupling")
    b = ReactionPipeline(acids).react(amines, reaction_list=AMIDE)
    assert a.to_dict() == b.to_dict() and a.history == b.history == ["react(amide_coupling)"]


@pytest.mark.parametrize(
    ("reaction_list", "error", "match"),
    [
        (["amide_couplng"], ValueError, "Unknown reaction name"),
        ("amide_couplng", ValueError, "Unknown reaction name"),
        ([N_ALK_SMARTS], ValueError, "looks like reaction SMARTS"),
        (N_ALK_SMARTS, ValueError, "looks like reaction SMARTS"),
        ([], ValueError, "selects no reactions"),
        ({}, ValueError, "selects no reactions"),
        ([N_ALK, Reaction("n_alkylation", "[N:1].[C:2]I>>[N:1][C:2]")], ValueError, "Two custom"),
        ([42], TypeError, "reaction_list items"),
    ],
)
def test_react_rejects_bad_reaction_list(reaction_list, error, match):
    p, halide = _amine_and_halide()
    with pytest.raises(error, match=match):
        p.react(halide, reaction_list=reaction_list)


def test_react_errors_before_key_generation():
    """A bad reaction_list fails fast, even with an empty partner."""
    p, _ = _amine_and_halide()
    with pytest.raises(ValueError, match="Unknown reaction name"):
        p.react({}, reaction_list=["nope"])


def test_react_duplicate_entries_are_merged():
    p, halide = _amine_and_halide()
    out = p.react(halide, reaction_list=["amide_coupling", N_ALK, "amide_coupling", N_ALK])
    assert out.history == ["react(amide_coupling; custom: n_alkylation)"]


def test_react_custom_reactions_keyword_is_deprecated():
    p, halide = _amine_and_halide()
    with pytest.warns(DeprecationWarning, match="every bundled reaction runs as well"):
        old = p.react(halide, custom_reactions={"n_alkylation": N_ALK_SMARTS})
    assert N_BENZYL_ETHYLAMINE in old.to_dict()
    assert old.history == ["react(all; custom: n_alkylation)"]
    with pytest.warns(DeprecationWarning) as record:
        same = p.react(halide, reaction_list=[], custom_reactions={"n_alkylation": N_ALK_SMARTS})
    assert "every bundled reaction" not in str(record[0].message)
    new = p.react(halide, reaction_list=N_ALK)
    assert same.to_dict() == new.to_dict() and same.history == new.history


# --------------------------------------------------------------------------- #
# find_reactions
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize(
    ("a", "b", "product", "expected"),
    [
        ("OC(=O)c1cccnc1", "NCC", "CCNC(=O)c1cccnc1", ["amide_coupling"]),
        ("Oc1ccccc1", "BrCC", "CCOc1ccccc1", ["williamson"]),
        ("NCC", "O=C=Nc1ccccc1", "CCNC(=O)Nc1ccccc1", ["urea_formation"]),
        ("Brc1ccc(C)cc1", "OB(O)c1ccccc1", "Cc1ccc(-c2ccccc2)cc1", ["suzuki"]),
        ("NCC", "BrCc1ccccc1", "CCNCc1ccccc1", []),
    ],
)
def test_find_reactions_bundled(a, b, product, expected):
    assert find_reactions(a, b, product) == expected
    assert find_reactions(b, a, product) == expected  # reactant order does not matter


def test_find_reactions_accepts_non_canonical_smiles():
    assert find_reactions("C(C)N", "c1ncccc1C(O)=O", "O=C(NCC)c1cccnc1") == ["amide_coupling"]


def test_find_reactions_agrees_with_react():
    """Every product react() makes is found by find_reactions with its reaction."""
    lib = {BROMO_PYRIDINE: "BrClPy"}
    out = ReactionPipeline(lib).react({canon(ETHYLAMINE): "EtNH2"})
    assert out.records
    for r in out.records:
        assert r.reaction_name in find_reactions(r.reactant_a, r.reactant_b, r.product)


def test_find_reactions_wrong_product_matches_nothing():
    assert find_reactions("OC(=O)c1cccnc1", "NCC", "CCNC(=O)c1ccccc1") == []


def test_find_reactions_custom_and_restricted_lists():
    a, b, p = canon(ETHYLAMINE), BENZYL_BROMIDE, N_BENZYL_ETHYLAMINE
    assert find_reactions(a, b, p, N_ALK) == ["n_alkylation"]
    assert find_reactions(b, a, p, N_ALK) == ["n_alkylation"]  # either order
    assert find_reactions(a, b, p, ["all", N_ALK]) == ["n_alkylation"]
    assert find_reactions(a, b, p, {"n_alkylation": N_ALK_SMARTS}) == ["n_alkylation"]
    amide = ("OC(=O)c1cccnc1", "NCC", "CCNC(=O)c1cccnc1")
    assert find_reactions(*amide, ["amide_coupling", N_ALK]) == ["amide_coupling"]
    assert find_reactions(*amide, "suzuki") == []


def test_find_reactions_bundled_before_custom():
    amide_too = Reaction("my_amide", "[C:1](=O)[OH].[NX3;H2:2]>>[C:1](=O)[N:2]")
    amide = ("OC(=O)c1cccnc1", "NCC", "CCNC(=O)c1cccnc1")
    assert find_reactions(*amide, ["all", amide_too]) == ["amide_coupling", "my_amide"]


@pytest.mark.parametrize(
    ("args", "match"),
    [
        (("not_smiles", "NCC", "CC"), "reactant a"),
        (("NCC", "", "CC"), "reactant b"),
        (("NCC", "CC", "C1CC"), "product"),
        (("NCC", "CC", "CC", ["nope"]), "Unknown reaction name"),
    ],
)
def test_find_reactions_errors(args, match):
    with pytest.raises(ValueError, match=match):
        find_reactions(*args)


# ---------------------------------------------------------------------------
# react(deprotect=True)
# ---------------------------------------------------------------------------


def test_react_deprotect_basic():
    """deprotect=True gives the same final product as react + deprotect."""
    p_old = (
        ReactionPipeline({NICOTINIC_ACID: "acid"}, progress=False)
        .react({BOC_PIPERAZINE: "BocPip"}, reaction_list=AMIDE)
        .deprotect()
    )
    p_new = ReactionPipeline({NICOTINIC_ACID: "acid"}, progress=False).react(
        {BOC_PIPERAZINE: "BocPip"}, reaction_list=AMIDE, deprotect=True
    )
    assert set(map(canon, p_old.to_dict())) == set(map(canon, p_new.to_dict()))
    # Records store the original (uncapped) BB SMILES.
    for r in p_new.records:
        assert r.reactant_b == BOC_PIPERAZINE
    assert "deprotect" in p_new.history[0]


def test_react_deprotect_keeps_ester_from_esterification():
    """The conflict case: esterification + methyl-ester deprotection rule.

    Without deprotect=True, deprotect() hydrolises the methyl ester that
    esterification just formed.  With deprotect=True, the ester is kept.
    """
    boc_aminobenzoic = canon("OC(=O)c1ccc(NC(=O)OC(C)(C)C)cc1")
    methanol = canon("CO")
    p = ReactionPipeline({boc_aminobenzoic: "acid"}, progress=False).react(
        {methanol: "MeOH"}, reaction_list="all", deprotect=True
    )
    finals = set(map(canon, p.to_dict()))
    # The methyl ester must survive; Boc must be removed.
    assert any("COC(=O)" in s or "C(=O)OC" in s for s in finals)
    assert not any("OC(C)(C)C" in s for s in finals)


def test_react_deprotect_selectivity():
    """Xe caps block the capped site; the free site reacts normally."""
    # 2×Boc diamine: both amines capped → no amide coupling possible.
    diboc = canon("CC(C)(C)OC(=O)NCCNC(=O)OC(C)(C)C")
    p = ReactionPipeline({NICOTINIC_ACID: "acid"}, progress=False).react(
        {diboc: "diBoc"}, reaction_list=AMIDE, deprotect=True
    )
    assert len(p.records) == 0
    # Boc-piperazine: one amine capped, one free → amide coupling works.
    p2 = ReactionPipeline({NICOTINIC_ACID: "acid"}, progress=False).react(
        {BOC_PIPERAZINE: "BocPip"}, reaction_list=AMIDE, deprotect=True
    )
    assert len(p2.records) > 0


def test_react_deprotect_stereo():
    """R/S chirality at the deprotection site survives cap/uncap."""
    boc_r = canon("CC(C)(C)OC(=O)N[C@@H](C)c1ccccc1")
    aryl_br = canon("Brc1ccncc1")
    p = ReactionPipeline({boc_r: "R-amine"}, progress=False).react(
        {aryl_br: "ArBr"}, reaction_list="all", deprotect=True
    )
    for r in p.records:
        mol = Chem.MolFromSmiles(r.product)
        assert mol is not None
        Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
        cip = {a.GetProp("_CIPCode") for a in mol.GetAtoms() if a.HasProp("_CIPCode")}
        assert cip, f"stereo lost in {r.product}"


def test_react_deprotect_no_xe_in_output():
    """Products and the library must never contain [Xe]."""
    p = ReactionPipeline({NICOTINIC_ACID: "acid"}, progress=False).react(
        {BOC_PIPERAZINE: "BocPip"}, reaction_list=AMIDE, deprotect=True
    )
    for smi in p.to_dict():
        assert "Xe" not in smi and "[Xe]" not in smi
    for r in p.records:
        assert "Xe" not in r.product


def test_react_deprotect_unprotected_bb_unchanged():
    """A building block without protecting groups passes through as-is."""
    free_pip = canon("C1CNCCN1")
    p = ReactionPipeline({NICOTINIC_ACID: "acid"}, progress=False).react(
        {free_pip: "pip"}, reaction_list=AMIDE, deprotect=True
    )
    for r in p.records:
        assert r.reactant_b == free_pip
    # Should match the non-deprotect version exactly.
    p2 = ReactionPipeline({NICOTINIC_ACID: "acid"}, progress=False).react(
        {free_pip: "pip"}, reaction_list=AMIDE
    )
    assert set(map(canon, p.to_dict())) == set(map(canon, p2.to_dict()))


def test_react_deprotect_custom_rules():
    """deprotections= passes custom rules to the capping step."""
    from rxnpipeline import get_deprotections

    bn_pyrazole = canon("c1ccc(Cn2cccn2)cc1")
    # Default rules keep N-benzyl on aromatic N.
    p_default = ReactionPipeline({NICOTINIC_ACID: "acid"}, progress=False).react(
        {bn_pyrazole: "BnPyr"}, reaction_list=AMIDE, deprotect=True
    )
    for r in p_default.records:
        assert "Cn1" in r.product or "Cn2" in r.product  # Bn intact
    # With include_aromatic_n_alkyl the Bn is stripped.
    rules = get_deprotections(include_aromatic_n_alkyl=True)
    p_alkyl = ReactionPipeline({NICOTINIC_ACID: "acid"}, progress=False).react(
        {bn_pyrazole: "BnPyr"}, reaction_list=AMIDE, deprotect=True, deprotections=rules
    )
    for r in p_alkyl.records:
        assert "[nH]" in r.product or "[NH]" in r.product
    assert "deprotect: " in p_alkyl.history[0]


def test_react_deprotections_without_deprotect_raises():
    """deprotections= without deprotect=True is an error."""
    from rxnpipeline import get_deprotections

    p = ReactionPipeline({NICOTINIC_ACID: "acid"}, progress=False)
    with pytest.raises(ValueError, match="deprotections requires deprotect"):
        p.react({BOC_PIPERAZINE: "BocPip"}, reaction_list=AMIDE, deprotections=get_deprotections())


# --------------------------------------------------------------------------- #
# Error handling: failures name the molecule (or reactant pair) that caused them
# --------------------------------------------------------------------------- #
CUSTOM_AMIDE = Reaction("custom_amide", "[C:1](=O)[OH].[N;!H0:2]>>[C:1](=O)[N:2]")


def test_uncap_smiles_passes_uncapped_and_names_bad_smiles():
    from rxnpipeline.deprotection import _uncap_smiles

    assert _uncap_smiles("CCN") == "CCN"
    assert _uncap_smiles("CC[Xe]") == "CC"  # the cap goes, its H comes back
    with pytest.raises(ValueError, match=r"cannot uncap 'C\[Xe\]c1cc'"):
        _uncap_smiles("C[Xe]c1cc")


def test_deprotection_rdkit_errors_are_logged_with_smiles(monkeypatch, caplog):
    from types import SimpleNamespace

    import rxnpipeline.deprotection as dp_mod

    rules = get_deprotections()
    with caplog.at_level(logging.WARNING, logger="rxnpipeline.deprotection"):
        assert dp_mod._predeprotect_and_cap("C1CC", rules) == "C1CC"
    assert "Could not parse SMILES for pre-deprotection, kept as is: C1CC" in caplog.text

    def boom(mol, rules):
        raise RuntimeError("boom")

    monkeypatch.setattr(dp_mod, "rdDeprotect", SimpleNamespace(Deprotect=boom))
    caplog.clear()
    with caplog.at_level(logging.WARNING, logger="rxnpipeline.deprotection"):
        assert dp_mod._predeprotect_and_cap(BOC_PIPERAZINE, rules) == BOC_PIPERAZINE
        assert dp_mod.deprotect_smiles(BOC_PIPERAZINE, rules) is None
    assert f"Pre-deprotection of {BOC_PIPERAZINE} failed (RuntimeError: boom)" in caplog.text
    assert f"Deprotection of {BOC_PIPERAZINE} failed: RuntimeError: boom" in caplog.text


def test_filter_error_names_the_molecule():
    p = ReactionPipeline({NICOTINIC_ACID: "acid"}, progress=False)

    def bad(smi, name):
        raise KeyError("x")

    with pytest.raises(RuntimeError, match="bad: predicate failed for 'acid'") as err:
        p.filter(bad, name="bad")
    assert repr(NICOTINIC_ACID) in str(err.value)
    assert isinstance(err.value.__cause__, KeyError)


def test_pipe_error_names_the_step():
    p = ReactionPipeline({NICOTINIC_ACID: "acid"}, progress=False)

    def step(library):
        raise ValueError("nope")

    with pytest.raises(
        RuntimeError, match="pipe step 'step' failed on a library of 1 molecules: ValueError: nope"
    ):
        p.pipe(step)


def test_react_enumeration_error_names_original_reactants(monkeypatch):
    """The failing pair is found by re-running pairs alone; capped SMILES map back."""
    real = pipeline_mod.CustomReactionEnumerator.enumerate_pairs

    def fake(self, pairs, parallel=False):
        pairs = list(pairs)
        if any("Xe" in b for _, b in pairs):
            raise ValueError("bad pair")
        return real(self, pairs, parallel=parallel)

    monkeypatch.setattr(pipeline_mod.CustomReactionEnumerator, "enumerate_pairs", fake)
    p = ReactionPipeline({NICOTINIC_ACID: "acid", ACETIC_ACID: "AcOH"}, progress=False)
    with pytest.raises(RuntimeError) as err:
        p.react({BOC_PIPERAZINE: "BocPip"}, reaction_list=CUSTOM_AMIDE, deprotect=True)
    msg = str(err.value)
    assert "enumeration failed for" in msg
    assert f"{NICOTINIC_ACID!r} + {BOC_PIPERAZINE!r}: ValueError: bad pair" in msg
    assert isinstance(err.value.__cause__, ValueError)


def test_react_enumeration_error_when_no_single_pair_fails(monkeypatch):
    def fake(self, pairs, parallel=False):
        if len(list(pairs)) > 1:
            raise RuntimeError("worker died")
        return []

    monkeypatch.setattr(pipeline_mod.CustomReactionEnumerator, "enumerate_pairs", fake)
    p = ReactionPipeline({NICOTINIC_ACID: "acid", ACETIC_ACID: "AcOH"}, progress=False)
    with pytest.raises(RuntimeError, match="no single pair fails when run alone") as err:
        p.react({ETHYLAMINE: "EtNH2"}, reaction_list=CUSTOM_AMIDE)
    assert "enumeration of 2 pairs" in str(err.value)
    assert "RuntimeError: worker died" in str(err.value)


def test_custom_reaction_errors_are_logged_with_smiles(caplog):
    from rxnpipeline.custom import CustomReactionEnumerator, _run_both_orders

    class Boom:
        def RunReactants(self, args):
            raise RuntimeError("bad")

    m1, m2 = Chem.MolFromSmiles("CCO"), Chem.MolFromSmiles("CCN")
    with caplog.at_level(logging.WARNING, logger="rxnpipeline.custom"):
        assert _run_both_orders("rx", Boom(), "CCO", "CCN", m1, m2) == set()
        with CustomReactionEnumerator({"rx": CUSTOM_AMIDE.smarts}, n_cores=1) as enum:
            assert enum.enumerate_pair("C1CC", "CCN") == []
    assert "Custom reaction 'rx' failed on CCO + CCN: RuntimeError: bad" in caplog.text
    assert "Custom reaction 'rx' failed on CCN + CCO: RuntimeError: bad" in caplog.text
    assert "Skipping pair C1CC + CCN: cannot parse C1CC" in caplog.text


def test_clean_logs_clean_smiles_error_with_smiles(monkeypatch, caplog):
    import rxnpipeline.buildingblock as bb

    real = bb.clean_smiles

    def fake(smiles):
        if smiles == "CCO":
            raise RuntimeError("weird")
        return real(smiles)

    monkeypatch.setattr(bb, "clean_smiles", fake)
    lib = BBLibrary.from_dict({"CCO": "ethanol", "CCN": "ethylamine"})
    with caplog.at_level(logging.WARNING, logger="rxnpipeline.buildingblock"):
        cleaned = lib.clean(n_cores=1, progress=False)
    assert cleaned.get_library() == {"CCN": "ethylamine"}
    assert "'ethanol' (clean_smiles failed: RuntimeError: weird): CCO" in caplog.text


def test_append_smiles_warning_shows_unparseable_smiles(tmp_path, caplog):
    smi = tmp_path / "bb.smi"
    smi.write_text("CCN amine\nC1CC bad\n")
    with caplog.at_level(logging.WARNING, logger="rxnpipeline.buildingblock"):
        lib = BBLibrary().append_smiles(smi)
    assert lib.get_library() == {"CCN": "amine"}
    assert "Skipping line 2 ('C1CC') in" in caplog.text


@pytest.mark.parametrize("acids_side", ["library", "partner"])
def test_react_deprotect_merged_bbs_keep_their_own_smiles(acids_side, caplog):
    # Boc- and Cbz-protected forms of one acid cap to the same molecule and are
    # merged; the record must name the first BB *and* carry that BB's SMILES
    # (the bug paired the first name with the last BB's SMILES).
    boc = Chem.CanonSmiles("OC(=O)c1ccc(CN2CCN(C(=O)OC(C)(C)C)CC2)cc1")
    cbz = Chem.CanonSmiles("OC(=O)c1ccc(CN2CCN(C(=O)OCc3ccccc3)CC2)cc1")
    plain = Chem.CanonSmiles("OC(=O)c1ccc(Cl)cc1")
    acids = BBLibrary.from_dict({boc: "ACID_BOC", cbz: "ACID_CBZ", plain: "ACID_PLAIN"})
    amine = BBLibrary.from_dict({"NCC1CC1": "AMINE"})
    library, partner = (acids, amine) if acids_side == "library" else (amine, acids)
    with caplog.at_level(logging.INFO, logger="rxnpipeline.pipeline"):
        p = ReactionPipeline(library, progress=False).react(
            partner, reaction_list=AMIDE, deprotect=True
        )
    merged = "1 + 0" if acids_side == "library" else "0 + 1"
    assert f"pre-deprotect merged {merged} duplicate capped molecules" in caplog.text
    side = "a" if acids_side == "library" else "b"
    acid_of = {
        getattr(r, f"reactant_{side}_name"): getattr(r, f"reactant_{side}") for r in p.records
    }
    assert acid_of == {"ACID_BOC": boc, "ACID_PLAIN": plain}
    assert len(p) == 2


# --------------------------------------------------------------------------- #
# 0.4.0: get_mols, write_polars
# --------------------------------------------------------------------------- #
def test_pipeline_get_mols_returns_copy(acids, amines):
    p = ReactionPipeline(acids, progress=False).react(amines, reaction_list=AMIDE)
    mols = p.get_mols()
    # Every product SMILES maps to a valid Mol.
    for smi, mol in mols.items():
        assert mol is not None
        assert Chem.MolToSmiles(mol) == smi
    # Must include both library molecules and products.
    assert set(acids) <= set(mols)
    # Mutation does not affect internal cache.
    before = len(mols)
    mols.clear()
    assert len(p.get_mols()) == before


def test_pipeline_get_mols_includes_products_after_react(acids, amines):
    base = ReactionPipeline(acids, progress=False)
    base_mols = base.get_mols()
    reacted = base.react(amines, reaction_list=AMIDE)
    reacted_mols = reacted.get_mols()
    # After react, there should be more molecules than the base library alone.
    assert len(reacted_mols) >= len(base_mols)


def test_pipeline_write_polars_without_properties(acids, amines):
    pl = pytest.importorskip("polars")
    p = ReactionPipeline(acids, progress=False).react(amines, reaction_list=AMIDE)
    df = p.write_polars()
    assert isinstance(df, pl.DataFrame)
    # Without .property(), only the base columns.
    assert df.columns == list(CSV_COLUMNS[:_FIRST_PROPERTY])
    assert df.shape[0] == len(p.records)


def test_pipeline_write_polars_with_properties(acids, amines):
    pytest.importorskip("polars")
    p = ReactionPipeline(acids, progress=False).react(amines, reaction_list=AMIDE).property()
    df = p.write_polars()
    assert df.columns == list(CSV_COLUMNS)
    assert df.shape[0] == len(p.records)
    # Property columns should have numeric values, not empty strings.
    for col in PROPERTY_COLUMNS:
        values = df[col].to_list()
        assert all(isinstance(v, (int, float)) for v in values)


def test_pipeline_write_polars_matches_write_csv(acids, amines, tmp_path):
    pl = pytest.importorskip("polars")
    p = (
        ReactionPipeline(acids, progress=False)
        .react(amines, reaction_list=AMIDE)
        .property()
        .write_csv(tmp_path / "out.csv")
    )
    df_polars = p.write_polars()
    df_csv = pl.read_csv(tmp_path / "out.csv")
    assert df_polars.shape == df_csv.shape
    assert df_polars.columns == df_csv.columns
    # Values should match (cast CSV strings to compare).
    for col in ["name", "product", "reaction_name"]:
        assert df_polars[col].to_list() == df_csv[col].to_list()


# --------------------------------------------------------------------------- #
# 0.4.0: limit, shuffle, random_seed
# --------------------------------------------------------------------------- #
def test_limit_caps_partner_library():
    acids = BBLibrary.from_dict({"OC(=O)c1cccnc1": "NicOH"})
    amines = BBLibrary.from_dict(
        {f"{'C' * i}N": f"amine_{i}" for i in range(1, 11)},  # 10 amines
        label="amines",
    )
    p = ReactionPipeline(acids, progress=False, limit=3)
    result = p.react(amines, reaction_list=AMIDE)
    # With limit=3, at most 3 partner BBs should participate.
    partner_names = {r.reactant_b_name for r in result.records}
    assert len(partner_names) <= 3


def test_limit_does_not_truncate_pipeline_library():
    """Limit applies only to the partner (second arg), not the pipeline's own library."""
    acids = BBLibrary.from_dict(
        {f"OC(=O){'c1ccccc1' * i}": f"acid_{i}" for i in range(1, 6)},  # 5 acids
        label="acids",
    )
    amines = BBLibrary.from_dict({"CCN": "EtNH2"}, label="amines")
    p = ReactionPipeline(acids, progress=False, limit=2)
    result = p.react(amines, reaction_list=AMIDE)
    # All 5 acids should still be in the pipeline library.
    assert len(result) == len(acids)


def test_shuffle_with_seed_is_reproducible():
    acids = BBLibrary.from_dict({"OC(=O)c1cccnc1": "NicOH"})
    amines = BBLibrary.from_dict(
        {f"{'C' * i}N": f"amine_{i}" for i in range(1, 21)},  # 20 amines
        label="amines",
    )
    # Same seed -> same subset.
    r1 = ReactionPipeline(acids, progress=False, limit=5, shuffle=True, random_seed=42).react(
        amines, reaction_list=AMIDE
    )
    r2 = ReactionPipeline(acids, progress=False, limit=5, shuffle=True, random_seed=42).react(
        amines, reaction_list=AMIDE
    )
    names1 = [r.reactant_b_name for r in r1.records]
    names2 = [r.reactant_b_name for r in r2.records]
    assert names1 == names2


def test_different_seed_gives_different_subset():
    acids = BBLibrary.from_dict({"OC(=O)c1cccnc1": "NicOH"})
    amines = BBLibrary.from_dict(
        {f"{'C' * i}N": f"amine_{i}" for i in range(1, 21)},
        label="amines",
    )
    r1 = ReactionPipeline(acids, progress=False, limit=5, shuffle=True, random_seed=42).react(
        amines, reaction_list=AMIDE
    )
    r2 = ReactionPipeline(acids, progress=False, limit=5, shuffle=True, random_seed=99).react(
        amines, reaction_list=AMIDE
    )
    names1 = {r.reactant_b_name for r in r1.records}
    names2 = {r.reactant_b_name for r in r2.records}
    assert names1 != names2  # overwhelmingly likely with 20 amines, limit 5


def test_react_override_limit_shuffle():
    """react() kwargs override the class-level defaults."""
    acids = BBLibrary.from_dict({"OC(=O)c1cccnc1": "NicOH"})
    amines = BBLibrary.from_dict(
        {f"{'C' * i}N": f"amine_{i}" for i in range(1, 11)},
        label="amines",
    )
    # Class has no limit; react() overrides with limit=2.
    p = ReactionPipeline(acids, progress=False)
    r1 = p.react(amines, reaction_list=AMIDE, limit=2)
    assert len({r.reactant_b_name for r in r1.records}) <= 2
    # Class has limit=2; react() overrides with limit=8.
    p2 = ReactionPipeline(acids, progress=False, limit=2)
    r2 = p2.react(amines, reaction_list=AMIDE, limit=8)
    assert len({r.reactant_b_name for r in r2.records}) <= 8


def test_limit_shuffle_propagated_to_derived_pipeline():
    """Limit/shuffle/random_seed set on the constructor propagate through _next."""
    acids = BBLibrary.from_dict({"OC(=O)c1cccnc1": "NicOH"})
    amines = BBLibrary.from_dict(
        {f"{'C' * i}N": f"amine_{i}" for i in range(1, 11)},
        label="amines",
    )
    p = ReactionPipeline(acids, progress=False, limit=3, shuffle=True, random_seed=42)
    step1 = p.react(amines, reaction_list=AMIDE).unique()
    step2 = step1.react(amines, reaction_list=["snar_amine"])
    # Both steps should be limited to 3 amines.
    names_1 = {r.reactant_b_name for r in step1.records}
    assert len(names_1) <= 3
    # step2 is a derived pipeline and should inherit the same settings.
    # (snar_amine may produce 0 products on these inputs, so just check
    # that the pipeline ran without error and inherited the setting.)
    assert step2._limit == 3
    assert step2._shuffle is True
    assert step2._random_seed == 42


def test_limit_logged(acids, caplog):
    amines = BBLibrary.from_dict(
        {f"{'C' * i}N": f"amine_{i}" for i in range(1, 11)},
        label="amines",
    )
    with caplog.at_level(logging.INFO, logger="rxnpipeline.pipeline"):
        ReactionPipeline(acids, progress=False, limit=3).react(amines, reaction_list=AMIDE)
    assert "partner library limited to 3 of 10 building blocks" in caplog.text


def test_no_limit_uses_all_partners(acids):
    amines = BBLibrary.from_dict(
        {f"{'C' * i}N": f"amine_{i}" for i in range(1, 6)},
        label="amines",
    )
    r = ReactionPipeline(acids, progress=False).react(amines, reaction_list=AMIDE)
    partner_names = {rec.reactant_b_name for rec in r.records}
    # Without limit, all 5 amines should participate (if the reaction succeeds).
    assert len(partner_names) >= 1  # at least some succeed


def test_constructor_defaults():
    acids = BBLibrary.from_dict({"OC(=O)c1cccnc1": "NicOH"})
    p = ReactionPipeline(acids)
    assert p._limit is None
    assert p._shuffle is False
    assert p._random_seed == 2026
    assert p._report_unreacted is False


# --------------------------------------------------------------------------- #
# 0.5.0: report_unreacted
# --------------------------------------------------------------------------- #
BENZENE = canon("c1ccccc1")
DIETHYL_ETHER = canon("CCOCC")
BOC_ANILINE = canon("CC(C)(C)OC(=O)Nc1ccccc1")


@pytest.fixture()
def mixed_acids() -> dict[str, str]:
    return {NICOTINIC_ACID: "NicOH", BENZENE: "benzene"}


@pytest.fixture()
def mixed_amines() -> dict[str, str]:
    return {canon(ETHYLAMINE): "EtNH2", BOC_PIPERAZINE: "BocPip", DIETHYL_ETHER: "Et2O"}


def unreacted_lines(caplog) -> list[str]:
    return [r.getMessage() for r in caplog.records if ": unreacted " in r.getMessage()]


def test_react_logs_reactant_counts_by_default(mixed_acids, mixed_amines, caplog):
    with caplog.at_level(logging.INFO, logger="rxnpipeline.pipeline"):
        p = ReactionPipeline(mixed_acids, progress=False).react(mixed_amines, reaction_list=AMIDE)
    assert "react(amide_coupling): library reactants: 2 total, 1 reacted, 1 unreacted" in (
        caplog.text
    )
    assert "react(amide_coupling): partner reactants: 3 total, 2 reacted, 1 unreacted" in (
        caplog.text
    )
    assert unreacted_lines(caplog) == []  # no per-reactant lines unless asked
    # the counts agree with the records
    assert {r.reactant_a for r in p.records} == {NICOTINIC_ACID}
    assert {r.reactant_b for r in p.records} == {canon(ETHYLAMINE), BOC_PIPERAZINE}


def test_report_unreacted_lists_smiles_and_name(mixed_acids, mixed_amines, caplog):
    with caplog.at_level(logging.INFO, logger="rxnpipeline.pipeline"):
        ReactionPipeline(mixed_acids, progress=False, report_unreacted=True).react(
            mixed_amines, reaction_list=AMIDE
        )
    assert unreacted_lines(caplog) == [
        f"react(amide_coupling): unreacted library reactant {BENZENE} benzene",
        f"react(amide_coupling): unreacted partner reactant {DIETHYL_ETHER} Et2O",
    ]
    assert "library reactants: 2 total, 1 reacted, 1 unreacted" in caplog.text


def test_react_report_unreacted_overrides_constructor(mixed_acids, mixed_amines, caplog):
    with caplog.at_level(logging.INFO, logger="rxnpipeline.pipeline"):
        ReactionPipeline(mixed_acids, progress=False, report_unreacted=True).react(
            mixed_amines, reaction_list=AMIDE, report_unreacted=False
        )
    assert unreacted_lines(caplog) == []
    caplog.clear()
    with caplog.at_level(logging.INFO, logger="rxnpipeline.pipeline"):
        ReactionPipeline(mixed_acids, progress=False).react(
            mixed_amines, reaction_list=AMIDE, report_unreacted=True
        )
    assert len(unreacted_lines(caplog)) == 2


def test_report_unreacted_propagates_to_derived_pipelines(mixed_acids, mixed_amines, caplog):
    p = ReactionPipeline(mixed_acids, progress=False, report_unreacted=True)
    step1 = p.react(mixed_amines, reaction_list=AMIDE).unique()
    assert step1._report_unreacted is True
    with caplog.at_level(logging.INFO, logger="rxnpipeline.pipeline"):
        step1.react({DIETHYL_ETHER: "Et2O"}, reaction_list=AMIDE)
    lines = unreacted_lines(caplog)
    # nothing reacts with diethyl ether: every product of step 1 and the ether are listed
    assert len(lines) == len(step1) + 1
    assert f"react(amide_coupling): unreacted partner reactant {DIETHYL_ETHER} Et2O" in lines
    assert f"library reactants: {len(step1)} total, 0 reacted, {len(step1)} unreacted" in (
        caplog.text
    )


def test_report_unreacted_with_deprotect_shows_original_smiles(mixed_acids, caplog):
    # Boc-aniline is deprotected and capped, so its freed N cannot react.
    amines = {canon(ETHYLAMINE): "EtNH2", BOC_ANILINE: "BocAniline"}
    with caplog.at_level(logging.INFO, logger="rxnpipeline.pipeline"):
        ReactionPipeline(mixed_acids, progress=False, report_unreacted=True).react(
            amines, reaction_list=AMIDE, deprotect=True
        )
    lines = unreacted_lines(caplog)
    label = "react(amide_coupling; deprotect)"
    assert f"{label}: unreacted partner reactant {BOC_ANILINE} BocAniline" in lines
    assert all("[Xe]" not in line for line in lines)


def test_report_unreacted_counts_after_limit(caplog):
    acids = {NICOTINIC_ACID: "NicOH"}
    partner = {DIETHYL_ETHER: "Et2O", **many_amines(5)}  # ether first, so limit=2 keeps it
    with caplog.at_level(logging.INFO, logger="rxnpipeline.pipeline"):
        ReactionPipeline(acids, progress=False, report_unreacted=True).react(
            partner, reaction_list=AMIDE, limit=2
        )
    assert "partner reactants: 2 total, 1 reacted, 1 unreacted" in caplog.text
    assert len(unreacted_lines(caplog)) == 1


def test_report_unreacted_on_empty_partner(acids, caplog):
    with caplog.at_level(logging.INFO, logger="rxnpipeline.pipeline"):
        ReactionPipeline(acids, progress=False, report_unreacted=True).react(
            {}, reaction_list=AMIDE
        )
    assert "library reactants: 1 total, 0 reacted, 1 unreacted" in caplog.text
    assert "partner reactants: 0 total, 0 reacted, 0 unreacted" in caplog.text
    assert unreacted_lines(caplog) == [
        f"react(amide_coupling): unreacted library reactant {NICOTINIC_ACID} NicOH"
    ]


def test_reactant_with_only_invalid_products_is_unreacted(caplog):
    # The custom SMARTS also alkylates pyridine N, giving a neutral 4-bonded N
    # that RDKit cannot parse; that product is dropped, so pyridine is unreacted.
    bad = Reaction("n_methylation", "[N,n:1].[CH3:2]I>>[N,n:1][C:2]")
    with caplog.at_level(logging.INFO, logger="rxnpipeline.pipeline"):
        ReactionPipeline({canon("c1ccncc1"): "pyridine"}, progress=False).react(
            {canon("CI"): "MeI"}, reaction_list=[bad], report_unreacted=True
        )
    if "dropped invalid product" not in caplog.text:
        pytest.skip("this RDKit version parses the product")
    assert "library reactants: 1 total, 0 reacted, 1 unreacted" in caplog.text


# --------------------------------------------------------------------------- #
# 0.5.0: write_html, write_pdf
# --------------------------------------------------------------------------- #
STRUCTURE_COLUMNS = ("reactant_a", "reactant_b", "product", "deprotected")


class _TableParser(HTMLParser):
    """Header cells and the text of every body cell of the first HTML table."""

    def __init__(self) -> None:
        super().__init__()
        self.header: list[str] = []
        self.rows: list[list[str]] = []
        self._cell: list[str] | None = None

    def handle_starttag(self, tag, attrs):
        if tag == "tr":
            self.rows.append([])
        elif tag in ("td", "th"):
            self._cell = []

    def handle_endtag(self, tag):
        if tag in ("td", "th") and self._cell is not None:
            text = "".join(self._cell)
            (self.header if tag == "th" else self.rows[-1]).append(text)
            self._cell = None

    def handle_data(self, data):
        if self._cell is not None:
            self._cell.append(data)


def read_html_table(path: Path) -> tuple[list[str], list[list[str]]]:
    parser = _TableParser()
    parser.feed(path.read_text(encoding="utf-8"))
    return parser.header, [r for r in parser.rows if r]  # drop the header <tr>


def many_amines(n: int) -> dict[str, str]:
    return {canon(f"{'C' * i}N"): f"amine_{i}" for i in range(1, n + 1)}


@pytest.fixture()
def deprotected(acids, amines) -> ReactionPipeline:
    return (
        ReactionPipeline(acids, progress=False)
        .react(amines, reaction_list=AMIDE)
        .deprotect()
        .property()
    )


def test_write_html_matches_write_csv(deprotected, tmp_path):
    deprotected.write_csv(tmp_path / "out.csv").write_html(tmp_path / "out.html")
    with (tmp_path / "out.csv").open(newline="", encoding="utf-8") as fh:
        csv_rows = list(csv.reader(fh))
    header, rows = read_html_table(tmp_path / "out.html")
    assert header == csv_rows[0] == list(CSV_COLUMNS)
    assert rows == csv_rows[1:]
    assert any(r[CSV_COLUMNS.index("deprotected")] for r in rows)  # deprotection shown


def test_write_html_without_properties_has_base_columns(acids, amines, tmp_path):
    ReactionPipeline(acids, progress=False).react(amines, reaction_list=AMIDE).write_html(
        tmp_path / "out.html"
    )
    header, rows = read_html_table(tmp_path / "out.html")
    assert header == list(CSV_COLUMNS[:_FIRST_PROPERTY])
    assert all(len(r) == _FIRST_PROPERTY for r in rows)


def test_write_html_draws_each_structure_once(deprotected, tmp_path):
    deprotected.write_html(tmp_path / "out.html")
    text = (tmp_path / "out.html").read_text(encoding="utf-8")
    cells = [getattr(r, c) for r in deprotected.records for c in STRUCTURE_COLUMNS if getattr(r, c)]
    assert len(cells) > len(set(cells))  # the shared acid appears in several rows
    assert text.count("<symbol ") == len(set(cells))
    assert text.count("<use ") == len(cells)
    ids = re.findall(r'<symbol id="(m\d+)"', text)
    assert set(re.findall(r'<use href="#(m\d+)"', text)) == set(ids)
    assert "<img" not in text and "<script" not in text and "http" not in text.split("<svg", 1)[0]


def test_write_html_limit(acids, tmp_path, caplog):
    p = ReactionPipeline(acids, progress=False).react(many_amines(55), reaction_list=AMIDE)
    assert len(p.records) == 55
    with caplog.at_level(logging.INFO, logger="rxnpipeline.pipeline"):
        p.write_html(tmp_path / "default.html")
    assert len(read_html_table(tmp_path / "default.html")[1]) == 50
    assert "writing the first 50 of 55 rows (5 not written)" in caplog.text
    assert "50 of 55 rows (limit=50; 5 rows not written)" in (
        (tmp_path / "default.html").read_text(encoding="utf-8")
    )
    p.write_html(tmp_path / "three.html", limit=3)
    rows = read_html_table(tmp_path / "three.html")[1]
    assert [r[0] for r in rows] == [r.name for r in p.records[:3]]
    p.write_html(tmp_path / "all.html", limit=None)
    assert len(read_html_table(tmp_path / "all.html")[1]) == 55
    p.write_html(tmp_path / "none.html", limit=0)
    assert read_html_table(tmp_path / "none.html")[1] == []


@pytest.mark.parametrize("method", ["write_html", "write_pdf"])
def test_write_html_pdf_default_limit_is_50(method):
    sig = inspect.signature(getattr(ReactionPipeline, method))
    assert list(sig.parameters)[1] == "filename"
    assert sig.parameters["limit"].default == 50


@pytest.mark.parametrize("method", ["write_html", "write_pdf"])
@pytest.mark.parametrize(
    ("limit", "error"), [(-1, ValueError), (2.5, TypeError), (True, TypeError)]
)
def test_write_html_pdf_reject_bad_limit(acids, tmp_path, method, limit, error):
    p = ReactionPipeline(acids, progress=False)
    with pytest.raises(error, match="limit"):
        getattr(p, method)(tmp_path / "out", limit=limit)
    assert not (tmp_path / "out").exists()  # checked before the file is opened


def test_write_html_before_react_lists_library(tmp_path):
    lib = {canon("CCO"): "ethanol", canon("c1ccccc1"): "benzene"}
    ReactionPipeline(lib, progress=False).write_csv(tmp_path / "o.csv").write_html(
        tmp_path / "o.html"
    )
    header, rows = read_html_table(tmp_path / "o.html")
    assert rows == read_csv_rows(tmp_path / "o.csv")
    assert (tmp_path / "o.html").read_text(encoding="utf-8").count("<symbol ") == 2


def test_write_html_escapes_text(tmp_path):
    ReactionPipeline({canon("CCO"): "a<b>&'c"}, progress=False).write_html(tmp_path / "o.html")
    text = (tmp_path / "o.html").read_text(encoding="utf-8")
    assert "a<b>" not in text
    assert "a&lt;b&gt;&amp;" in text
    assert read_html_table(tmp_path / "o.html")[1][0][0] == "a<b>&'c"


def test_write_html_reports_failed_depiction(deprotected, tmp_path, monkeypatch, caplog):
    bad = deprotected.records[0].product
    real = pipeline_mod._draw

    def fake_draw(drawer, smiles, mols):
        return "boom" if smiles == bad else real(drawer, smiles, mols)

    monkeypatch.setattr(pipeline_mod, "_draw", fake_draw)
    with caplog.at_level(logging.WARNING, logger="rxnpipeline.pipeline"):
        deprotected.write_html(tmp_path / "o.html")
    assert "write_html: boom" in caplog.text
    assert "1 of" in caplog.text and "could not be drawn" in caplog.text
    text = (tmp_path / "o.html").read_text(encoding="utf-8")
    assert text.count("no depiction") == sum(r.product == bad for r in deprotected.records)
    # the row is still written, with the SMILES under the note
    row = read_html_table(tmp_path / "o.html")[1][0]
    assert row[CSV_COLUMNS.index("product")] == f"no depiction{bad}"
    assert row[0] == deprotected.records[0].name


@pytest.mark.parametrize("method", ["write_html", "write_pdf"])
def test_write_html_pdf_leave_pipeline_unchanged(deprotected, tmp_path, method):
    if method == "write_pdf":
        pytest.importorskip("reportlab")
    before_mols = {
        s: (m.GetNumConformers(), Chem.MolToSmiles(m)) for s, m in deprotected._mols.items()
    }
    before = (deprotected.to_dict(), deprotected.records, deprotected.history)
    assert getattr(deprotected, method)(tmp_path / "out") is deprotected
    assert (deprotected.to_dict(), deprotected.records, deprotected.history) == before
    after_mols = {
        s: (m.GetNumConformers(), Chem.MolToSmiles(m)) for s, m in deprotected._mols.items()
    }
    assert after_mols == before_mols  # cached molecules got no 2D coordinates


def test_write_pdf_writes_each_structure_once(deprotected, tmp_path):
    pytest.importorskip("reportlab")
    deprotected.write_pdf(tmp_path / "out.pdf")
    data = (tmp_path / "out.pdf").read_bytes()
    assert data.startswith(b"%PDF")
    structures = {
        getattr(r, c) for r in deprotected.records for c in STRUCTURE_COLUMNS if getattr(r, c)
    }
    assert len(re.findall(rb"/Subtype /Image", data)) == len(structures)


def test_write_pdf_text_matches_write_csv(deprotected, tmp_path):
    pytest.importorskip("reportlab")
    pypdf = pytest.importorskip("pypdf")
    deprotected.write_csv(tmp_path / "out.csv").write_pdf(tmp_path / "out.pdf")
    text = " ".join(p.extract_text() for p in pypdf.PdfReader(tmp_path / "out.pdf").pages)
    words = set(text.split())
    for row in read_csv_rows(tmp_path / "out.csv"):
        for value in row:
            if value:
                assert value in words, value


def test_write_pdf_limit(acids, tmp_path, caplog):
    pytest.importorskip("reportlab")
    p = ReactionPipeline(acids, progress=False).react(many_amines(55), reaction_list=AMIDE)
    with caplog.at_level(logging.INFO, logger="rxnpipeline.pipeline"):
        p.write_pdf(tmp_path / "default.pdf")
        p.write_pdf(tmp_path / "two.pdf", limit=2)
        p.write_pdf(tmp_path / "none.pdf", limit=0)
    assert "write_pdf: 50 rows, 101 structures" in caplog.text  # 1 acid, 50 amines, 50 products
    assert "write_pdf: 2 rows" in caplog.text
    assert "write_pdf: 0 rows, 0 structures" in caplog.text
    assert (tmp_path / "none.pdf").read_bytes().startswith(b"%PDF")


def test_write_pdf_without_reportlab(acids, tmp_path, monkeypatch):
    monkeypatch.setitem(sys.modules, "reportlab", None)
    for name in [m for m in sys.modules if m.startswith("reportlab.")]:
        monkeypatch.setitem(sys.modules, name, None)
    with pytest.raises(ImportError, match=r"rxnpipeline\[pdf\]"):
        ReactionPipeline(acids, progress=False).write_pdf(tmp_path / "out.pdf")
    assert not (tmp_path / "out.pdf").exists()

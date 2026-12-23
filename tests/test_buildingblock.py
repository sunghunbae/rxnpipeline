"""Tests for rxnpipeline.buildingblock: parallel SDF reading, parallel clean, save/load."""

import gzip
import logging
import os
import subprocess
import sys
import textwrap
from pathlib import Path

import pytest
import rdkit
from rdkit import Chem

import rxnpipeline.buildingblock as bb
from rxnpipeline import BBLibrary

BAD_RECORD = "garbage\n  junk\n\nM  END\n$$$$\n"


def record(smi: str, name: str, props: dict[str, str] | None = None) -> str:
    mol = Chem.MolFromSmiles(smi)
    mol.SetProp("_Name", name)
    block = Chem.MolToMolBlock(mol)
    block += "".join(f">  <{k}>\n{v}\n\n" for k, v in (props or {}).items())
    return block + "$$$$\n"


def old_reader(path: Path, prop: str = "_Name", prefix: str = "mol") -> dict[str, str]:
    """Reference: the previous serial implementation (RDKit SDMolSupplier over the file)."""
    library: dict[str, str] = {}
    auto = 0
    for mol in Chem.SDMolSupplier(str(path), sanitize=True, removeHs=True):
        if mol is None:
            continue
        smi = Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True)
        name = (mol.GetProp(prop) if mol.HasProp(prop) else "").strip()
        if not name:
            auto += 1
            name = f"{prefix}_{auto}"
        library.setdefault(smi, name)
    return library


GOOD = [
    record("CCN", "ethyl", {"ID": "A1"}),
    record("c1ccccc1N", "", {"ID": "A2"}),
    record("NCC", "dup", {"ID": "A3"}),
    record("[NH3+]CC.[Cl-]", "salt", {"ID": " A4 "}),
    record("OC(=O)c1ccccc1", "acid"),
]

SDF_CASES = {
    "basic": "".join(GOOD),
    "bad_record": GOOD[0] + BAD_RECORD + "".join(GOOD[1:]),
    "no_final_terminator": "".join(GOOD)[: -len("$$$$\n")],
    "trailing_blank_lines": "".join(GOOD) + "\n\n",
    "crlf": "".join(GOOD).replace("\n", "\r\n"),
}


# --------------------------------------------------------------------------- #
# SDF reading
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize("case", sorted(SDF_CASES))
@pytest.mark.parametrize("prop", ["_Name", "ID"])
@pytest.mark.parametrize("n_cores", [1, 2])
def test_sdf_matches_previous_reader(tmp_path, monkeypatch, case, prop, n_cores):
    path = tmp_path / f"{case}.sdf"
    path.write_bytes(SDF_CASES[case].encode())
    monkeypatch.setattr(bb, "CHUNK_SIZE", 2)  # several chunks even for 5 records
    lib = BBLibrary(n_cores=n_cores, progress=False).append_sdf(path, prop)
    assert list(lib.items()) == list(old_reader(path, prop).items())


def test_sdf_parallel_equals_serial_on_many_chunks(tmp_path, monkeypatch):
    smiles = [f"{'C' * k}N" for k in range(1, 60)] + [f"O{'C' * k}c1ccccc1" for k in range(40)]
    path = tmp_path / "many.sdf"
    path.write_text("".join(record(s, f"bb{i}") for i, s in enumerate(smiles)) + BAD_RECORD)
    monkeypatch.setattr(bb, "CHUNK_SIZE", 7)
    serial = BBLibrary(n_cores=1, progress=False).append_sdf(path)
    for n in (2, 3, 0):
        parallel = BBLibrary(n_cores=n, progress=False).append_sdf(path)
        assert list(parallel.items()) == list(serial.items())
    assert len(serial) == len(smiles)


def test_sdf_failed_records_are_reported(tmp_path, caplog):
    path = tmp_path / "bad.sdf"
    path.write_text(GOOD[0] + BAD_RECORD)
    with caplog.at_level(logging.INFO, logger="rxnpipeline.buildingblock"):
        lib = BBLibrary(progress=False).append_sdf(path)
    assert len(lib) == 1
    assert "Skipping record 1" in caplog.text
    assert "(1 failed, 0 duplicates, 0 auto-named)" in caplog.text


def test_sdf_empty_file_gives_empty_library(tmp_path):
    path = tmp_path / "empty.sdf"
    path.write_bytes(b"")
    assert len(BBLibrary(progress=False).append_sdf(path)) == 0


def test_sdf_non_utf8_name_is_reported(tmp_path, caplog):
    path = tmp_path / "latin1.sdf"
    path.write_bytes(record("CCN", "caf\u00e9").encode("latin-1"))
    with caplog.at_level(logging.WARNING, logger="rxnpipeline.buildingblock"):
        lib = BBLibrary(progress=False).append_sdf(path)
    assert lib.get_names() == ["caf\ufffd"]
    assert "not valid UTF-8" in caplog.text


def test_progress_bar_shown_only_when_requested(tmp_path, capsys):
    path = tmp_path / "bb.sdf"
    path.write_text("".join(GOOD))
    BBLibrary(progress=False).append_sdf(path).clean()  # setting inherited by clean()
    assert capsys.readouterr().err == ""
    BBLibrary(progress=True).append_sdf(path).label("amines").clean()
    err = capsys.readouterr().err
    assert "Reading bb.sdf" in err and "5/5" in err
    assert "Cleaning amines" in err
    BBLibrary(progress=True).append_sdf(path).clean(progress=False)  # explicit wins
    err = capsys.readouterr().err
    assert "Reading bb.sdf" in err and "Cleaning" not in err


# --------------------------------------------------------------------------- #
# clean
# --------------------------------------------------------------------------- #
def test_clean_parallel_equals_serial_and_keeps_input(monkeypatch):
    lib = BBLibrary.from_dict(
        {
            "CCN.Cl": "salt",
            "CCN": "free",
            "C[NH3+]": "cation",
            "not_a_smiles": "bad",
            **{f"{'C' * k}O": f"alc{k}" for k in range(1, 30)},
        }
    )
    before = list(lib.items())
    monkeypatch.setattr(bb, "CHUNK_SIZE", 4)
    serial = lib.clean(progress=False)
    parallel = lib.clean(n_cores=2, progress=False)
    assert list(parallel.items()) == list(serial.items())
    assert serial["CCN"] == "salt"  # first name kept on merge
    assert "not_a_smiles" not in serial.get_names()
    assert list(lib.items()) == before


def test_clean_rejects_smiles_that_become_unparseable(caplog):
    # Upstream clean_smiles neutralises the cyclopentadienide anion
    # [c-]1cccc1 -> c1cccc1, which can't be kekulised; it must be rejected.
    lib = BBLibrary.from_dict({"O=C(O)[c-]1cccc1": "cpd_acid", "CCO": "ethanol"})
    with caplog.at_level(logging.WARNING, logger="rxnpipeline.buildingblock"):
        cleaned = lib.clean(progress=False)
    assert "cpd_acid" not in cleaned.get_names()
    assert cleaned.get_library() == {"CCO": "ethanol"}
    assert "clean_smiles produced an unparseable result" in caplog.text


# --------------------------------------------------------------------------- #
# save / load
# --------------------------------------------------------------------------- #
LIB = {"CCN": "ethyl amine", "Nc1ccccc1": "aniline", "C#N": "#hcn", "O=C(O)c1ccccc1": ""}


@pytest.mark.parametrize("suffix", [".smi", ".smi.gz", ".tsv"])
def test_save_load_round_trip_is_exact(tmp_path, suffix):
    lib = BBLibrary.from_dict(LIB)
    out = tmp_path / "sub" / f"lib{suffix}"
    assert lib.save(out) is lib
    back = BBLibrary.load(out)
    assert isinstance(back, BBLibrary)
    assert list(back.items()) == list(LIB.items())  # same order, names verbatim


def test_saved_file_layout_and_readers(tmp_path):
    out = tmp_path / "lib.smi"
    BBLibrary.from_dict(LIB).save(out)
    lines = out.read_text(encoding="utf-8").split("\n")
    assert lines[0] == f"# rxnpipeline-bblibrary v1 rdkit={rdkit.__version__} n=4"
    assert lines[1] == "smiles\tname\tlabel"
    assert lines[2] == "CCN\tethyl amine\tlibrary"
    named = {k: v for k, v in LIB.items() if v}
    from_smi = BBLibrary().append_smiles(out, delimiter="\t", header=True)
    assert {k: v for k, v in from_smi.items() if k in named} == named


def test_gzip_output_is_reproducible_and_compressed(tmp_path):
    lib = BBLibrary.from_dict({f"{'C' * k}N": f"amine_{k}" for k in range(1, 200)})
    a, b = tmp_path / "a" / "lib.smi.gz", tmp_path / "b" / "lib.smi.gz"
    lib.save(a)
    lib.save(b)
    assert a.read_bytes() == b.read_bytes()
    assert a.read_bytes()[4:8] == b"\0\0\0\0"  # gzip header mtime fixed at 0
    lib.save(tmp_path / "lib.smi")
    assert a.stat().st_size < (tmp_path / "lib.smi").stat().st_size / 3
    assert gzip.decompress(a.read_bytes()) == (tmp_path / "lib.smi").read_bytes()


@pytest.mark.parametrize(
    "library",
    [
        ({"CCN": "a\tb"}, "library"),
        ({"CCN": "line\nbreak"}, "library"),
        ({"CCN": "cr\r"}, "library"),
        ({"": "empty"}, "library"),
    ],
)
def test_save_rejects_unstorable_entries_and_writes_nothing(tmp_path, library):
    out = tmp_path / "lib.smi"
    with pytest.raises(ValueError, match="cannot be saved"):
        BBLibrary.from_dict(*library).save(out)
    assert not out.exists()


def test_save_relative_path_warns(tmp_path, monkeypatch, caplog):
    monkeypatch.chdir(tmp_path)
    with caplog.at_level(logging.WARNING, logger="rxnpipeline._utils"):
        BBLibrary.from_dict({"CCN": "a"}).save("rel.smi")
    assert "Relative output path" in caplog.text
    assert (tmp_path / "rel.smi").is_file()


COLS = "smiles\tname\tlabel"


def write_lines(path: Path, *lines: str) -> Path:
    path.write_text("".join(line + "\n" for line in lines), encoding="utf-8")
    return path


def test_load_errors(tmp_path):
    tag = f"# rxnpipeline-bblibrary v1 rdkit={rdkit.__version__}"
    with pytest.raises(FileNotFoundError):
        BBLibrary.load(tmp_path / "missing.smi")
    with pytest.raises(ValueError, match="not written by BBLibrary.save"):
        BBLibrary.load(write_lines(tmp_path / "plain.smi", "CCN a"))
    with pytest.raises(ValueError, match="column header"):
        BBLibrary.load(write_lines(tmp_path / "nohdr.smi", f"{tag} n=1", "CCN\ta"))
    with pytest.raises(ValueError, match="line 3"):
        BBLibrary.load(write_lines(tmp_path / "cols.smi", f"{tag} n=1", COLS, "CCN\ta"))
    with pytest.raises(ValueError, match="line 3"):
        BBLibrary.load(write_lines(tmp_path / "nolab.smi", f"{tag} n=1", COLS, "CCN\ta\t"))
    with pytest.raises(ValueError, match="duplicate SMILES"):
        BBLibrary.load(
            write_lines(tmp_path / "dup.smi", f"{tag} n=2", COLS, "CCN\ta\tx", "CCN\tb\tx")
        )
    with pytest.raises(ValueError, match="truncated"):
        BBLibrary.load(write_lines(tmp_path / "trunc.smi", f"{tag} n=3", COLS, "CCN\ta\tx"))


def test_load_truncated_gzip_raises(tmp_path):
    out = tmp_path / "lib.smi.gz"
    BBLibrary.from_dict({f"{'C' * k}N": f"a{k}" for k in range(1, 300)}).save(out)
    data = out.read_bytes()
    out.write_bytes(data[: len(data) // 2])
    with pytest.raises((EOFError, ValueError)):
        BBLibrary.load(out)


def test_load_other_rdkit_version_warns_and_validate_recanonicalizes(tmp_path, caplog):
    path = write_lines(
        tmp_path / "old.smi",
        "# rxnpipeline-bblibrary v1 rdkit=2000.01.1 n=4",
        COLS,
        "NCC\tnon-canonical\tA",
        "CCN\tsame molecule\tB",
        "not_a_smiles\tbad\tB",
        "c1ccccc1N\t aniline \tB",
    )
    with caplog.at_level(logging.WARNING, logger="rxnpipeline.buildingblock"):
        raw = BBLibrary.load(path)
    assert "saved with RDKit 2000.01.1" in caplog.text
    assert list(raw) == ["NCC", "CCN", "not_a_smiles", "c1ccccc1N"]  # as saved
    caplog.clear()
    with caplog.at_level(logging.WARNING, logger="rxnpipeline.buildingblock"):
        valid = BBLibrary.load(path, validate=True)
    assert valid.get_library() == {"CCN": "non-canonical", "Nc1ccccc1": "aniline"}
    assert valid.get_labels() == ["A", "B"]  # labels survive re-canonicalization
    assert "line 5" in caplog.text  # dropped molecule is reported


def test_full_round_trip_from_sdf(tmp_path):
    sdf = tmp_path / "bb.sdf"
    sdf.write_text("".join(GOOD))
    lib = BBLibrary(progress=False).append_sdf(sdf, "ID").label("bb").clean()
    lib.save(tmp_path / "bb.smi.gz")
    back = BBLibrary.load(tmp_path / "bb.smi.gz")
    assert list(back.items()) == list(lib.items())
    assert back.get_labels() == lib.get_labels() == ["bb"] * len(lib)


# --------------------------------------------------------------------------- #
# several SDF files, labels, combine
# --------------------------------------------------------------------------- #
@pytest.fixture()
def two_sdfs(tmp_path) -> tuple[Path, Path]:
    a, b = tmp_path / "amines_A.sdf", tmp_path / "amines_B.sdf"
    a.write_text(GOOD[0] + record("c1ccccc1N", "") + BAD_RECORD)  # CCN, aniline (auto)
    b.write_text(record("NCC", "dupB") + record("C1CCNCC1", "") + record("CCN.Cl", "saltB"))
    return a, b


def read_all(paths: tuple[Path, ...], n_cores: int = 1) -> BBLibrary:
    """Append every SDF file in *paths*, in order, to an empty library."""
    lib = BBLibrary(n_cores=n_cores, progress=False)
    for p in paths:
        lib = lib.append_sdf(p)
    return lib


def old_combined(paths: list[Path]) -> dict[str, str]:
    """Reference: the old reader on the concatenation of the files."""
    cat = paths[0].parent / "concatenated.sdf"
    cat.write_text("".join(p.read_text() for p in paths))
    return old_reader(cat)


@pytest.mark.parametrize("n_cores", [1, 2])
def test_several_files_equal_concatenated_file(two_sdfs, monkeypatch, n_cores):
    monkeypatch.setattr(bb, "CHUNK_SIZE", 1)
    lib = read_all(two_sdfs, n_cores=n_cores)
    assert list(lib.items()) == list(old_combined(list(two_sdfs)).items())
    assert lib["CCN"] == "ethyl"  # duplicate in the second file keeps the first name
    assert lib.get_names()[1:3] == ["mol_1", "mol_2"]  # generated names unique across appends
    assert lib.get_labels() == ["amines_A", "amines_A", "amines_B", "amines_B"]
    assert lib.labels == ["amines_A", "amines_B"]
    assert lib.label_counts() == {"amines_A": 2, "amines_B": 2}


def test_append_labels(two_sdfs):
    a, b = two_sdfs
    empty = BBLibrary(progress=False)
    lib = empty.append_sdf(a, label="vendor1").append_sdf(b, label="vendor2")
    assert lib.labels == ["vendor1", "vendor2"]
    shared = empty.append_sdf(a, label="amines").append_sdf(b, label="amines")
    assert shared.labels == ["amines"] and list(shared.items()) == list(lib.items())
    assert empty.append_sdf(a).labels == ["amines_A"]
    assert len(empty) == 0 and empty.labels == []  # appending never modifies a library
    with pytest.raises(ValueError, match="non-empty"):
        empty.append_sdf(a, label="")
    with pytest.raises(FileNotFoundError):
        empty.append_sdf(a.parent / "missing.sdf")


def test_append_sdf_name_property_per_file(tmp_path):
    a, b = tmp_path / "vendor_a.sdf", tmp_path / "vendor_b.sdf"
    a.write_text(record("CCN", "title", {"ID": "A-1"}) + record("CCCN", "t", {"ID": "A-2"}))
    b.write_text(record("NCCO", "title", {"Catalog_ID": "B-1"}) + record("NCCC", "t"))
    lib = (
        BBLibrary(progress=False)
        .append_sdf(a, name_property="ID")
        .append_sdf(b, "Catalog_ID", fallback_prefix="B")
    )
    # each file uses its own name property; NCCC is CCCN again, so it is a duplicate
    assert list(lib.items()) == [("CCN", "A-1"), ("CCCN", "A-2"), ("NCCO", "B-1")]
    assert lib.get_labels() == ["vendor_a", "vendor_a", "vendor_b"]


def test_append_sdf_and_smiles_fluent_chain(two_sdfs, tmp_path):
    a, _ = two_sdfs
    smi = tmp_path / "acids.smi"
    smi.write_text("OC(=O)C acetic\nOC(=O)CC\nCCN ethyl_again\n")
    lib = BBLibrary(progress=False).append_sdf(a).append_smiles(smi)
    assert list(lib.items()) == [
        ("CCN", "ethyl"),
        ("Nc1ccccc1", "mol_1"),
        ("CC(=O)O", "acetic"),
        ("CCC(=O)O", "mol_2"),  # mol_1 is taken by the SDF file
    ]
    assert lib.get_labels() == ["amines_A", "amines_A", "acids", "acids"]


def test_from_smiles_was_removed():
    assert not hasattr(BBLibrary, "from_smiles")


def test_generated_names_skip_names_already_used(tmp_path):
    smi = tmp_path / "unnamed.smi"
    smi.write_text("CCN\nCCCN\n")
    lib = BBLibrary.from_dict({"CCO": "mol_1"}).append_smiles(smi)
    assert lib.get_names() == ["mol_1", "mol_2", "mol_3"]


def test_append_warns_about_shared_names(tmp_path, caplog):
    a, b = tmp_path / "a.smi", tmp_path / "b.smi"
    a.write_text("CCN X1\n")
    b.write_text("CCCN X1\nCCCCN X2\n")
    with caplog.at_level(logging.WARNING, logger="rxnpipeline.buildingblock"):
        lib = BBLibrary().append_smiles(a).append_smiles(b)
    assert lib.get_names() == ["X1", "X1", "X2"]
    assert "1 molecules from" in caplog.text and "share a name" in caplog.text


def test_settings_are_kept_by_derived_libraries(two_sdfs, tmp_path, monkeypatch):
    a, b = two_sdfs
    lib = BBLibrary(n_cores=3, progress=False).append_sdf(a).append_sdf(b)
    assert (lib.n_cores, lib.progress) == (3, False)
    for derived in (lib.clean(), lib.subset("amines_A"), lib + {"CCO": "x"}):
        assert (derived.n_cores, derived.progress) == (3, False)
    assert BBLibrary().n_cores == 1 and BBLibrary().progress is True
    lib.save(tmp_path / "lib.smi")
    loaded = BBLibrary.load(tmp_path / "lib.smi", n_cores=2, progress=False)
    assert (loaded.n_cores, loaded.progress) == (2, False)
    assert BBLibrary.from_dict({"CCN": "a"}, n_cores=4).n_cores == 4
    seen: list[int] = []
    real = bb._resolve_n_cores
    monkeypatch.setattr(bb, "_resolve_n_cores", lambda n: seen.append(n) or real(1))
    lib.clean()
    lib.clean(n_cores=5)
    assert seen == [3, 5]  # clean() uses the library's n_cores unless given


def test_constructor_no_longer_takes_a_path(two_sdfs):
    with pytest.raises(TypeError):
        BBLibrary(two_sdfs[0])


def test_several_files_log_one_summary_per_file(two_sdfs, caplog):
    with caplog.at_level(logging.INFO, logger="rxnpipeline.buildingblock"):
        read_all(two_sdfs)
    assert "Loaded 2 molecules" in caplog.text
    assert "'amines_A' (1 failed, 0 duplicates" in caplog.text
    assert "'amines_B' (0 failed, 1 duplicates, 1 auto-named)" in caplog.text


def test_progress_bar_for_several_files(two_sdfs, capsys):
    BBLibrary(progress=True).append_sdf(two_sdfs[0]).append_sdf(two_sdfs[1])
    err = capsys.readouterr().err
    assert "Reading amines_A.sdf" in err and "Reading amines_B.sdf" in err


def test_clean_individual_labels(two_sdfs, caplog):
    lib = read_all(two_sdfs)
    before = (list(lib.items()), lib.get_labels())
    with caplog.at_level(logging.INFO, logger="rxnpipeline.buildingblock"):
        cleaned = lib.clean(progress=False)
    # CCN.Cl (amines_B) cleans to CCN, already kept from amines_A
    expected = [("CCN", "ethyl"), ("Nc1ccccc1", "mol_1"), ("C1CCNCC1", "mol_2")]
    assert list(cleaned.items()) == expected
    assert cleaned.get_labels() == ["amines_A", "amines_A", "amines_B"]
    assert "amines_A: 2 -> 2 unique after cleaning (0 failed, 0 merged)" in caplog.text
    assert "amines_B: 2 -> 1 unique after cleaning (0 failed, 1 merged)" in caplog.text
    assert "All labels: 4 -> 3 unique" in caplog.text
    assert (list(lib.items()), lib.get_labels()) == before  # input unchanged


def test_clean_shared_label(two_sdfs, caplog):
    lib = read_all(two_sdfs)
    with caplog.at_level(logging.INFO, logger="rxnpipeline.buildingblock"):
        shared = lib.label("amines").clean(progress=False)
    assert list(shared.items()) == list(lib.clean(progress=False).items())
    assert shared.labels == ["amines"]
    assert "amines: 4 -> 3 unique after cleaning (0 failed, 1 merged)" in caplog.text
    assert "All labels" not in caplog.text
    assert lib.labels == ["amines_A", "amines_B"]


def test_clean_no_longer_takes_a_label(two_sdfs):
    with pytest.raises(TypeError):
        read_all(two_sdfs).clean("amines")  # type: ignore[misc]


def test_label_puts_all_molecules_under_one_label(two_sdfs):
    lib = read_all(two_sdfs)
    before = (list(lib.items()), lib.get_labels())
    relabelled = lib.label("amines")
    assert relabelled is not lib
    assert list(relabelled.items()) == before[0]  # names and order unchanged
    assert relabelled.get_labels() == ["amines"] * len(lib)
    assert (list(lib.items()), lib.get_labels()) == before  # input unchanged


def test_label_renames_one_label(two_sdfs):
    lib = read_all(two_sdfs)
    before = lib.get_labels()
    renamed = lib.label("amines_B", "vendor_B")
    assert renamed.get_labels() == ["vendor_B" if lab == "amines_B" else lab for lab in before]
    assert renamed.labels == ["amines_A", "vendor_B"]
    assert list(renamed.items()) == list(lib.items())
    assert lib.get_labels() == before  # input unchanged


def test_label_rename_onto_existing_label_joins_groups(two_sdfs):
    lib = read_all(two_sdfs)
    joined = lib.label("amines_B", "amines_A")
    assert joined.label_counts() == {"amines_A": len(lib)}


def test_label_keeps_settings():
    base = BBLibrary.from_dict({"CCN": "a"}, n_cores=3, progress=False)
    for derived in (base.label("x"), base.label("library", "x")):
        assert (derived.n_cores, derived.progress) == (3, False)


def test_label_errors(two_sdfs):
    lib = read_all(two_sdfs)
    with pytest.raises(ValueError, match="Unknown label 'nope'"):
        lib.label("nope", "x")
    for bad in ("", "  "):
        with pytest.raises(ValueError, match="non-empty"):
            lib.label(bad)
        with pytest.raises(ValueError, match="non-empty"):
            lib.label("amines_A", bad)


@pytest.mark.parametrize("bad", ["tab\tlabel", "line\nbreak", "cr\r", "\t"])
def test_labels_with_tabs_or_line_breaks_are_rejected_when_set(two_sdfs, tmp_path, bad):
    smi = tmp_path / "x.smi"
    smi.write_text("CCN a\n", encoding="utf-8")
    lib = read_all(two_sdfs)
    before = (list(lib.items()), lib.get_labels())
    calls = [
        lambda: BBLibrary(progress=False).append_sdf(two_sdfs[0], label=bad),
        lambda: BBLibrary(progress=False).append_smiles(smi, label=bad),
        lambda: lib.append_smiles(smi, label=bad),
        lambda: BBLibrary.from_dict({"CCN": "a"}, bad),
        lambda: lib.label(bad),
        lambda: lib.label("amines_A", bad),
    ]
    for call in calls:
        with pytest.raises(ValueError, match="Labels must"):
            call()
    assert (list(lib.items()), lib.get_labels()) == before


def test_clean_labels_parallel_equals_serial(two_sdfs, monkeypatch):
    lib = read_all(two_sdfs)
    monkeypatch.setattr(bb, "CHUNK_SIZE", 1)
    serial = lib.clean(progress=False)
    parallel = lib.clean(n_cores=2, progress=False)
    assert list(parallel.items()) == list(serial.items())
    assert parallel.get_labels() == serial.get_labels()


def test_combine_and_add(two_sdfs, caplog):
    a, b = two_sdfs
    lib_a = BBLibrary(progress=False).append_sdf(a)
    lib_b = BBLibrary(progress=False).append_sdf(b, "_Name", fallback_prefix="B")
    with caplog.at_level(logging.INFO, logger="rxnpipeline.buildingblock"):
        both = lib_a + lib_b
    assert isinstance(both, BBLibrary)
    assert list(both.items()) == [
        ("CCN", "ethyl"),
        ("Nc1ccccc1", "mol_1"),
        ("C1CCNCC1", "B_1"),
        ("CCN.Cl", "saltB"),
    ]
    assert both.get_labels() == ["amines_A", "amines_A", "amines_B", "amines_B"]
    assert "Combined 2 libraries: 4 molecules (1 duplicates, first kept)" in caplog.text
    assert list(BBLibrary.combine(lib_a, lib_b).items()) == list(both.items())
    plain = lib_a + {"CCO": "ethanol"}
    assert plain.get_labels()[-1] == "library"
    assert len(lib_a) == 2 and lib_a.labels == ["amines_A"]  # inputs unchanged


def test_combine_warns_about_shared_names(two_sdfs, caplog):
    a, b = two_sdfs
    with caplog.at_level(logging.WARNING, logger="rxnpipeline.buildingblock"):
        read_all((a,)) + read_all((b,))  # both have mol_1
    assert "1 molecules share a name" in caplog.text


def test_subset(two_sdfs):
    lib = read_all(two_sdfs)
    sub = lib.subset("amines_B")
    assert list(sub.items()) == [("C1CCNCC1", "mol_2"), ("CCN.Cl", "saltB")]
    assert sub.labels == ["amines_B"]
    assert list(lib.subset("amines_B", "amines_A").items()) == list(lib.items())
    with pytest.raises(ValueError, match="Unknown labels"):
        lib.subset("nope")
    with pytest.raises(ValueError):
        lib.subset()


def test_labels_round_trip_and_repr(two_sdfs, tmp_path):
    lib = read_all(two_sdfs).clean()
    lib.save(tmp_path / "out.smi.gz")
    back = BBLibrary.load(tmp_path / "out.smi.gz")
    assert list(back.items()) == list(lib.items()) and back.get_labels() == lib.get_labels()
    assert repr(back) == "BBLibrary(n=3, labels=['amines_A', 'amines_B'])"


def test_append_smiles_and_from_dict_labels(tmp_path):
    smi = tmp_path / "acids.v2.smi"
    smi.write_text("OC(=O)C a\n", encoding="utf-8")
    assert BBLibrary().append_smiles(smi).labels == ["acids.v2"]
    gz = tmp_path / "amines.smi.gz"
    gz.write_bytes(gzip.compress(b"CCN a\n"))
    assert BBLibrary().append_smiles(gz).labels == ["amines"]
    assert BBLibrary().append_smiles(smi, label="x").labels == ["x"]
    assert BBLibrary.from_dict({"CCN": "a"}).labels == ["library"]
    assert BBLibrary.from_dict({"CCN": "a"}, "amines").labels == ["amines"]
    with pytest.raises(ValueError):
        BBLibrary.from_dict({"CCN": "a"}, "")


# --------------------------------------------------------------------------- #
# spawn safety
# --------------------------------------------------------------------------- #
SCRIPT = """
import multiprocessing
from rxnpipeline import BBLibrary
import rxnpipeline.buildingblock as bb

def main():
    multiprocessing.set_start_method({method!r}, force=True)
    bb.CHUNK_SIZE = 2
    serial = BBLibrary(progress=False).append_sdf({sdf!r})
    parallel = BBLibrary(n_cores=2, progress=False).append_sdf({sdf!r})
    assert list(parallel.items()) == list(serial.items()), (serial, parallel)
    cleaned = serial.clean(progress=False)
    assert list(serial.clean(n_cores=2, progress=False).items()) == list(cleaned.items())
    print("OK", len(serial), len(cleaned))

{entry}
"""


def run_script(tmp_path: Path, method: str, guarded: bool) -> subprocess.CompletedProcess:
    sdf = tmp_path / "bb.sdf"
    sdf.write_text("".join(GOOD))
    entry = 'if __name__ == "__main__":\n    main()' if guarded else "main()"
    script = tmp_path / "script.py"
    script.write_text(textwrap.dedent(SCRIPT.format(method=method, sdf=str(sdf), entry=entry)))
    env = {**os.environ, "PYTHONPATH": os.pathsep.join(p for p in sys.path if p)}
    return subprocess.run(
        [sys.executable, str(script)], capture_output=True, text=True, timeout=120, env=env
    )


@pytest.mark.parametrize("method", ["spawn", "forkserver"])
def test_guarded_script_runs_under_spawn_and_forkserver(tmp_path, method):
    result = run_script(tmp_path, method, guarded=True)
    assert result.returncode == 0, result.stderr
    assert "OK 4 3" in result.stdout  # 5 records, 1 duplicate; the salt cleans to ethylamine


def test_unguarded_spawn_script_fails_with_guard_hint(tmp_path):
    result = run_script(tmp_path, "spawn", guarded=False)
    assert result.returncode != 0
    assert 'if __name__ == "__main__":' in result.stderr


# --------------------------------------------------------------------------- #
# stored functional-group keys
# --------------------------------------------------------------------------- #
KEYED = {
    Chem.CanonSmiles("NCC"): "EtNH2",
    Chem.CanonSmiles("OC(=O)c1cccnc1"): "NicOH",
    Chem.CanonSmiles("CC"): "ethane",  # no keys
}


def smartreact_keys(smiles: list[str]) -> dict[str, list[str]]:
    from smartreact import KeyGenerator, preprocess_smiles

    with KeyGenerator(n_cores=1) as keygen:
        found = preprocess_smiles(smiles, keygen)
    return {s: sorted(found.get(s, ())) for s in smiles}


@pytest.mark.parametrize("n_cores", [1, 2])
def test_compute_keys_matches_smartreact(n_cores):
    lib = BBLibrary.from_dict(KEYED)
    assert not lib.has_keys and lib.get_keys() == {}
    keyed = lib.compute_keys(n_cores=n_cores, progress=False)
    assert keyed.has_keys and not lib.has_keys  # a new library
    assert keyed.get_keys() == smartreact_keys(list(KEYED))
    assert keyed.get_keys()[Chem.CanonSmiles("CC")] == []
    assert dict(keyed) == KEYED


@pytest.mark.parametrize("suffix", [".smi", ".smi.gz"])
def test_save_load_round_trips_keys(tmp_path, suffix):
    keyed = BBLibrary.from_dict(KEYED, "amines").compute_keys(progress=False)
    path = tmp_path / f"lib{suffix}"
    keyed.save(path)
    opener = gzip.open if suffix.endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8") as fh:
        lines = fh.read().splitlines()
    assert lines[0].startswith("# rxnpipeline-bblibrary v2 ")
    assert f"keys={bb.rules_fingerprint()}" in lines[0] and lines[0].endswith(" n=3")
    assert lines[1] == "smiles\tname\tlabel\tkeys"
    assert lines[2] == "CCN\tEtNH2\tamines\tAmine_Primary_SaturatedAliphatic"
    assert lines[4] == "CC\tethane\tamines\t-"
    loaded = BBLibrary.load(path)
    assert loaded.has_keys and loaded.get_keys() == keyed.get_keys()
    assert dict(loaded) == KEYED and loaded.get_labels() == keyed.get_labels()
    assert BBLibrary.load(path, validate=True).get_keys() == keyed.get_keys()


def test_partial_keys_and_libraries_without_keys(tmp_path):
    plain = BBLibrary.from_dict(KEYED)
    plain.save(tmp_path / "v1.smi")
    assert (tmp_path / "v1.smi").read_text().startswith("# rxnpipeline-bblibrary v1 ")
    assert BBLibrary.load(tmp_path / "v1.smi").get_keys() == {}
    partial = plain.compute_keys(progress=False) + {Chem.CanonSmiles("CCO"): "EtOH"}
    assert not partial.has_keys and len(partial.get_keys()) == 3
    partial.save(tmp_path / "partial.smi")
    assert "CCO\tEtOH\tlibrary\t\n" in (tmp_path / "partial.smi").read_text()
    loaded = BBLibrary.load(tmp_path / "partial.smi")
    assert loaded.get_keys() == partial.get_keys() and len(loaded) == 4
    # only the missing molecule is computed
    assert loaded.compute_keys(progress=False).has_keys


def test_derived_libraries_keep_keys(tmp_path):
    keyed = BBLibrary.from_dict(KEYED, "a").compute_keys(progress=False)
    expected = keyed.get_keys()
    assert keyed.label("b").get_keys() == expected
    assert keyed.subset("a").get_keys() == expected
    assert (BBLibrary.from_dict({"CCO": "x"}) + keyed).get_keys() == expected
    salted = BBLibrary.from_dict({"CCN.Cl": "EtNH2.HCl", "CC": "ethane"}).compute_keys(
        progress=False
    )
    cleaned = salted.clean(progress=False)
    # the unchanged structure keeps its keys; the cleaned salt has none yet
    assert cleaned.get_keys() == {"CC": []} and set(cleaned) == {"CCN", "CC"}


def test_load_drops_keys_of_other_rules_and_rejects_unknown_keys(tmp_path, caplog):
    path = tmp_path / "lib.smi"
    BBLibrary.from_dict(KEYED).compute_keys(progress=False).save(path)
    text = path.read_text()
    stale = tmp_path / "stale.smi"
    stale.write_text(text.replace(f"keys={bb.rules_fingerprint()}", "keys=000000000000"))
    with caplog.at_level(logging.WARNING, logger="rxnpipeline.buildingblock"):
        loaded = BBLibrary.load(stale)
    assert loaded.get_keys() == {} and len(loaded) == 3
    assert "stored keys dropped" in caplog.text
    bad = tmp_path / "bad.smi"
    bad.write_text(text.replace("\t-\n", "\tNotAKey\n"))
    with pytest.raises(ValueError, match="unknown keys"):
        BBLibrary.load(bad)
    short = tmp_path / "short.smi"
    short.write_text(text.replace("\t-\n", "\n"))
    with pytest.raises(ValueError, match="line 5"):
        BBLibrary.load(short)


# --------------------------------------------------------------------------- #
# 0.4.0: get_mols, write_polars, _mols cache
# --------------------------------------------------------------------------- #
def test_get_mols_returns_copy_with_valid_mol_objects():
    lib = BBLibrary.from_dict({"CCO": "ethanol", "CCN": "ethylamine"}, label="test")
    mols = lib.get_mols()
    assert set(mols) == {"CCO", "CCN"}
    # Every value is a valid Mol object whose canonical SMILES matches the key.
    for smi, mol in mols.items():
        assert mol is not None
        assert Chem.MolToSmiles(mol) == smi
    # Mutation of the returned dict does not affect the internal cache.
    mols.pop("CCO")
    assert len(lib.get_mols()) == 2  # still 2 inside


def test_get_mols_populated_by_from_dict_and_load(tmp_path):
    lib = BBLibrary.from_dict({"CCO": "ethanol", "c1ccccc1": "benzene"}, label="x")
    assert len(lib.get_mols()) == len(lib)
    path = tmp_path / "lib.smi.gz"
    lib.save(path)
    loaded = BBLibrary.load(path)
    assert set(loaded.get_mols()) == set(lib.get_mols())
    for smi, mol in loaded.get_mols().items():
        assert Chem.MolToSmiles(mol) == smi


def test_get_mols_populated_by_combine():
    a = BBLibrary.from_dict({"CCO": "ethanol"}, label="a")
    b = BBLibrary.from_dict({"CCN": "ethylamine"}, label="b")
    combined = BBLibrary.combine(a, b)
    assert set(combined.get_mols()) == {"CCO", "CCN"}


def test_write_polars_columns_and_values():
    pl = pytest.importorskip("polars")
    lib = BBLibrary.from_dict({"CCO": "ethanol", "CCN": "ethylamine"}, label="vendor")
    df = lib.write_polars()
    assert isinstance(df, pl.DataFrame)
    assert df.columns == ["smiles", "name", "label"]
    assert df.shape == (2, 3)
    assert set(df["smiles"].to_list()) == {"CCO", "CCN"}
    assert set(df["name"].to_list()) == {"ethanol", "ethylamine"}
    assert df["label"].to_list() == ["vendor", "vendor"]


def test_write_polars_preserves_label_per_molecule():
    pl = pytest.importorskip("polars")
    a = BBLibrary.from_dict({"CCO": "ethanol"}, label="a")
    b = BBLibrary.from_dict({"CCN": "ethylamine"}, label="b")
    df = BBLibrary.combine(a, b).write_polars()
    row_a = df.filter(pl.col("smiles") == "CCO")
    row_b = df.filter(pl.col("smiles") == "CCN")
    assert row_a["label"][0] == "a"
    assert row_b["label"][0] == "b"

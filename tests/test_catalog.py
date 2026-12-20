"""Tests for available_reactions() and print_reactions()."""

import csv
import io
import re
from collections import Counter, defaultdict
from importlib.resources import files

import pytest
from smartreact import ReactionEnumerator

from rxnpipeline import available_reactions, print_reactions


@pytest.fixture(scope="module")
def raw_counts() -> Counter:
    """Template counts per reaction, read straight from the bundled TSV."""
    text = (files("smartreact") / "data" / "templates.txt").read_text(encoding="utf-8")
    rows = csv.DictReader(io.StringIO(text), delimiter="\t")
    return Counter(row["reaction_name"] for row in rows)


@pytest.fixture(scope="module")
def raw_categories() -> dict[str, tuple[set[str], set[str]]]:
    """Level 3 categories per reaction and reactant side, from the bundled TSV."""
    text = (files("smartreact") / "data" / "templates.txt").read_text(encoding="utf-8")
    sides: dict[str, tuple[set[str], set[str]]] = defaultdict(lambda: (set(), set()))
    for row in csv.DictReader(io.StringIO(text), delimiter="\t"):
        first, second = row["reactant_categories"].split(".", 1)
        sides[row["reaction_name"]][0].add(first.strip())
        sides[row["reaction_name"]][1].add(second.strip())
    return sides


@pytest.fixture(scope="module")
def level1() -> dict[str, str]:
    """Level 3 -> Level 1 key names, from the bundled keys file."""
    text = (files("smartreact") / "data" / "keys.txt").read_text(encoding="utf-8")
    return {cols[2]: cols[0] for cols in (ln.split(None, 3) for ln in text.splitlines()[1:])}


def test_available_reactions_matches_template_file(raw_counts):
    names = available_reactions()
    assert sorted(names) == sorted(raw_counts)
    assert len(names) == len(set(names)) == 37
    assert names == sorted(names, key=str.lower)
    assert {"amide_coupling", "snar_amine", "suzuki", "B-H"} <= set(names)


def test_available_reactions_usable_as_reaction_list(raw_counts):
    enumerator = ReactionEnumerator(reaction_list=available_reactions())
    assert len(enumerator.templates) == sum(raw_counts.values())


def _print(**kwargs) -> list[str]:
    buf = io.StringIO()
    print_reactions(file=buf, **kwargs)
    return buf.getvalue().splitlines()


def test_print_reactions(raw_counts, raw_categories, level1):
    lines = _print()
    assert re.split(r"\s{2,}", lines[0]) == ["reaction", "templates", "reactant 1", "reactant 2"]
    assert lines[-1] == f"{len(raw_counts)} reactions, {sum(raw_counts.values())} templates"
    rows = [re.split(r"\s{2,}", line) for line in lines[1:-1]]
    assert [r[0] for r in rows] == available_reactions()
    for name, n, first, second in rows:
        assert int(n) == raw_counts[name]
        for shown, side in zip((first, second), raw_categories[name], strict=True):
            assert set(shown.split(", ")) == {level1[c] for c in side}


def test_print_reactions_known_rows():
    rows = {r[0]: r[2:] for r in (re.split(r"\s{2,}", ln) for ln in _print()[1:-1])}
    assert rows["suzuki"] == ["X", "Boronate, Boronic"]
    assert rows["amide_coupling"] == ["Acid, Thioacid", "Amine"]
    assert rows["snar_amine"] == ["X, XF", "Amine"]


def test_print_reactions_detailed(raw_categories):
    lines = _print(detailed=True)
    assert max(len(line) for line in lines if line.startswith(" ")) <= 100
    # Re-join each reaction's wrapped block and compare the exact Level 3 sets.
    blocks: dict[str, str] = {}
    name = ""
    for line in lines[1:-1]:
        if line.startswith(" "):
            blocks[name] += " " + line.strip()
        else:
            name = line.split()[0]
            blocks[name] = ""
    assert list(blocks) == available_reactions()
    for name, block in blocks.items():
        first, second = block.split("reactant 1:")[1].split("reactant 2:")
        shown = [set(re.split(r",\s*", part.strip())) for part in (first, second)]
        assert shown == list(raw_categories[name]), name
    i = next(i for i, ln in enumerate(lines) if ln.startswith("pinacolatoborylation "))
    assert lines[i + 1].split() == ["reactant", "1:", "AliphaticDiboronate"]
    assert lines[i + 2].split() == ["reactant", "2:", "AlkeneTerminal"]


def test_print_reactions_defaults_to_stdout(capsys):
    print_reactions()
    assert "snar_amine" in capsys.readouterr().out

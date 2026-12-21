# Copyright 2026 Sung-Hun Bae
# SPDX-License-Identifier: Apache-2.0
#
# Part of rxnpipeline, an add-on to smartreact (https://github.com/MolecularAI/smartreact).
# See NOTICE.
"""Functional-group keys of molecules, computed only for the rules that are needed.

smartreact's ``KeyGenerator`` tests every molecule against all of its rules
(406 SMARTS patterns).  A template only looks at the Level-3 categories
(``subsubcategory``) of its two reactants, so for a given set of reactions
only the rules of those categories matter: amide coupling needs 44 of them.
:func:`compute_keys` tests only the requested categories, which gives the
same candidate templates (and products) at a fraction of the cost.

The keys of a molecule are the categories of the rules its structure
matches, exactly as ``smartreact.extract_key_strings`` returns them,
restricted to the categories that were checked.
"""

from __future__ import annotations

import functools
import hashlib
from collections.abc import Iterable

from rdkit import Chem
from smartreact.keygen import Rule, load_rules
from smartreact.templates import load_templates
from tqdm.auto import tqdm

from ._utils import _map_in_order, _resolve_n_cores, _task_size

Keys = frozenset[str]

# (SMILES to classify, categories to check) -- one task for a worker process
KeyTask = tuple[list[str], tuple[str, ...]]


@functools.cache
def _rules() -> tuple[Rule, ...]:
    """smartreact's key rules, loaded once per process."""
    return tuple(load_rules())


@functools.cache
def all_categories() -> Keys:
    """Every category smartreact's rules can assign."""
    return frozenset(r.subsubcategory for r in _rules())


@functools.cache
def rules_fingerprint() -> str:
    """Short hash of the rule names and SMARTS; changes when smartreact's rules change."""
    text = "\n".join(f"{r.subsubcategory}\t{Chem.MolToSmarts(r.qmol)}" for r in _rules())
    return hashlib.sha256(text.encode("utf-8")).hexdigest()[:12]


def needed_categories(bundled: str | Iterable[str]) -> Keys:
    """Categories the templates of the bundled reactions *bundled* (or ``"all"``) look at."""
    reaction_list = "all" if bundled == "all" else list(bundled)
    templates = load_templates(reaction_list=reaction_list)
    return frozenset(c for t in templates for c in t.reactant_categories) & all_categories()


def _classify_chunk(task: KeyTask) -> list[Keys]:
    """Keys of each SMILES of *task*, from the rules of its categories (worker function)."""
    smiles, categories = task
    wanted = set(categories)
    rules = [r for r in _rules() if r.subsubcategory in wanted]
    out: list[Keys] = []
    for smi in smiles:
        mol = Chem.MolFromSmiles(smi)
        if mol is None:  # no keys: no template applies, as in smartreact
            out.append(frozenset())
            continue
        out.append(frozenset(r.subsubcategory for r in rules if mol.HasSubstructMatch(r.qmol)))
    return out


def compute_keys(
    smiles: list[str],
    categories: Iterable[str],
    *,
    n_cores: int = 1,
    progress: bool = True,
    desc: str = "keys",
) -> list[Keys]:
    """Keys of each SMILES in *smiles*, checking only the rules of *categories*.

    Unparseable SMILES get no keys.  With ``n_cores > 1`` the molecules are
    split into small tasks for a process pool that receives only SMILES and
    category names (each worker loads the rules itself).
    """
    cats = tuple(sorted(categories))
    n_workers = _resolve_n_cores(n_cores)
    size = _task_size(len(smiles), n_workers)
    tasks: list[KeyTask] = [(smiles[i : i + size], cats) for i in range(0, len(smiles), size)]
    keys: list[Keys] = []
    with tqdm(total=len(smiles), desc=desc, unit="mol", disable=not progress) as bar:
        for (chunk, _), result in zip(
            tasks, _map_in_order(_classify_chunk, tasks, n_workers), strict=True
        ):
            keys.extend(result)
            bar.update(len(chunk))
    return keys

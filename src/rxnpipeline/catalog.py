# Copyright 2026 Sung-Hun Bae
# SPDX-License-Identifier: Apache-2.0
#
# Part of rxnpipeline, an add-on to smartreact (https://github.com/MolecularAI/smartreact).
# See NOTICE.
"""Catalogue of the reactions bundled with smartreact."""

from __future__ import annotations

import sys
import textwrap
from collections.abc import Iterable
from dataclasses import dataclass, field
from functools import cache
from typing import TextIO

from smartreact import load_templates


@dataclass
class _ReactionSummary:
    n_templates: int = 0
    # Level 3 SMARTS-RX keys accepted as the first / second reactant.
    categories: tuple[set[str], set[str]] = field(default_factory=lambda: (set(), set()))


def _sorted(names: Iterable[str]) -> list[str]:
    return sorted(names, key=str.lower)


def _reaction_summaries() -> dict[str, _ReactionSummary]:
    """Summarise the bundled templates per reaction name, sorted by name."""
    summaries: dict[str, _ReactionSummary] = {}
    for t in load_templates(reaction_list="all"):
        s = summaries.setdefault(t.name, _ReactionSummary())
        s.n_templates += 1
        for side, category in zip(s.categories, t.reactant_categories, strict=True):
            side.add(category)
    return {name: summaries[name] for name in _sorted(summaries)}


@cache
def _reaction_names() -> tuple[str, ...]:
    return tuple(_reaction_summaries())


def available_reactions() -> list[str]:
    """Return the names of all bundled reactions, sorted alphabetically (case-insensitive).

    Any subset of these names can be passed as ``reaction_list`` to
    :meth:`~rxnpipeline.ReactionPipeline.react`, :func:`~rxnpipeline.find_reactions`,
    :class:`smartreact.ReactionEnumerator` or :func:`smartreact.load_templates`.
    """
    return list(_reaction_names())


def print_reactions(file: TextIO | None = None, detailed: bool = False) -> None:
    """Print every bundled reaction with its template count and reactant categories.

    By default the reactant columns list the Level 1 SMARTS-RX families (e.g.
    ``X``, ``Amine``, ``Boronate``) the templates accept for each reactant.
    With ``detailed=True`` each reaction is followed by the exact Level 3
    categories (e.g. ``X-Bromide_Het5``) that templates match against.

    Args:
        file: Stream to write to (default: ``sys.stdout``).
        detailed: Also list the Level 3 categories for each reactant.
    """
    from smartreact import load_rules  # deferred: compiles the SMARTS-RX rules

    out = sys.stdout if file is None else file
    family = {rule.subsubcategory: rule.category for rule in load_rules()}
    summaries = _reaction_summaries()

    rows: list[tuple[str, str, str, str]] = [("reaction", "templates", "reactant 1", "reactant 2")]
    for name, s in summaries.items():
        first, second = (
            ", ".join(_sorted({family.get(c, c) for c in side})) for side in s.categories
        )
        rows.append((name, str(s.n_templates), first, second))
    widths = [max(len(row[i]) for row in rows) for i in range(3)]

    for i, (name, n, first, second) in enumerate(rows):
        print(
            f"{name:<{widths[0]}}  {n:>{widths[1]}}  {first:<{widths[2]}}  {second}".rstrip(),
            file=out,
        )
        if detailed and i > 0:
            labels = ("reactant 1", "reactant 2")
            for label, side in zip(labels, summaries[name].categories, strict=True):
                print(
                    textwrap.fill(
                        ", ".join(_sorted(side)),
                        width=100,
                        initial_indent=f"    {label}: ",
                        subsequent_indent=" " * 16,
                        break_on_hyphens=False,
                    ),
                    file=out,
                )
    total = sum(s.n_templates for s in summaries.values())
    print(f"{len(summaries)} reactions, {total} templates", file=out)


__all__ = ["available_reactions", "print_reactions"]

# Copyright 2026 Sung-Hun Bae
# SPDX-License-Identifier: Apache-2.0
#
# Part of rxnpipeline, an add-on to smartreact (https://github.com/MolecularAI/smartreact).
# See NOTICE.
"""Run user-defined two-component reaction SMARTS on reactant pairs.

:class:`CustomReactionEnumerator` complements :class:`smartreact.ReactionEnumerator`
without changing it: custom reactions bypass the functional-group template
index and are tried on every pair in both reactant orders.  Results are
:class:`smartreact.ReactionResult` objects whose ``reactant_a`` and
``reactant_b`` keep the order of the input pair.

With ``parallel=True`` the pairs are processed in a process pool.  Workers
receive only the ``{name: smarts}`` mapping and compile the reactions
themselves.  Under the ``spawn`` and ``forkserver`` start methods (the default
on macOS, Windows and, from Python 3.14, Linux) the calling script must protect
its entry point with ``if __name__ == "__main__":``.
"""

from __future__ import annotations

import logging
import multiprocessing
import os
from collections.abc import Iterable, Mapping, Sequence
from concurrent.futures import BrokenExecutor, ProcessPoolExecutor
from functools import partial

from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem
from smartreact import ReactionResult

from ._utils import _exc_text

RDLogger.DisableLog("rdApp.*")  # type: ignore[attr-defined]

logger = logging.getLogger(__name__)

Pair = tuple[str, str]

# Compiled reactions of a worker process, set by _worker_init.
_WORKER_REACTIONS: list[tuple[str, AllChem.ChemicalReaction]] | None = None


def compile_reactions(
    reactions: Mapping[str, str],
) -> list[tuple[str, AllChem.ChemicalReaction]]:
    """Compile ``{name: smarts}`` into ``[(name, reaction)]``, in mapping order.

    Raises ``ValueError`` if a SMARTS cannot be parsed or does not have exactly
    two reactant templates and at least one product template.
    """
    compiled = []
    for name, smarts in reactions.items():
        try:
            rxn = AllChem.ReactionFromSmarts(smarts)  # type: ignore[attr-defined]
        except Exception as exc:  # RDKit raises ValueError or RuntimeError
            raise ValueError(f"Invalid reaction SMARTS for {name!r}: {smarts!r}") from exc
        if rxn is None:
            raise ValueError(f"Invalid reaction SMARTS for {name!r}: {smarts!r}")
        n_reactants = rxn.GetNumReactantTemplates()
        n_products = rxn.GetNumProductTemplates()
        if n_reactants != 2 or n_products < 1:
            raise ValueError(
                f"Reaction {name!r} must have 2 reactant templates and at least "
                f"1 product template, got {n_reactants} and {n_products}: {smarts!r}"
            )
        rxn.Initialize()
        compiled.append((name, rxn))
    return compiled


def _run_both_orders(
    name: str, rxn: AllChem.ChemicalReaction, a: str, b: str, m1: Chem.Mol, m2: Chem.Mol
) -> set[str]:
    """Canonical isomeric SMILES of every product of *rxn* on (m1, m2) and (m2, m1).

    *a* and *b* are the SMILES of *m1* and *m2*, used in warnings.  An RDKit
    error in one orientation, or a product that cannot be written as SMILES,
    is logged with the reaction name and reactant SMILES and skipped.
    """
    products: set[str] = set()
    for args, smis in (((m1, m2), (a, b)), ((m2, m1), (b, a))):
        try:
            outcomes = rxn.RunReactants(args)
        except Exception as exc:  # RDKit errors are untyped; logged with the SMILES, never silent
            logger.warning(
                "Custom reaction %r failed on %s + %s: %s", name, smis[0], smis[1], _exc_text(exc)
            )
            continue
        for outcome in outcomes or ():
            for pmol in outcome or ():
                if pmol is None:
                    continue
                try:
                    smiles = Chem.MolToSmiles(pmol, canonical=True, isomericSmiles=True)
                    problem = "" if smiles else "empty SMILES"
                except Exception as exc:  # logged with the reactant SMILES below
                    smiles, problem = "", _exc_text(exc)
                if smiles:
                    products.add(smiles)
                else:
                    logger.warning(
                        "Custom reaction %r gave a product that cannot be written as SMILES "
                        "from %s + %s: %s",
                        name,
                        smis[0],
                        smis[1],
                        problem,
                    )
    return products


def _run_pairs(
    reactions: Sequence[tuple[str, AllChem.ChemicalReaction]], pairs: Sequence[Pair]
) -> list[ReactionResult]:
    """Results for *pairs* in input order; within a pair, in reaction order."""
    mols: dict[str, Chem.Mol | None] = {}
    results: list[ReactionResult] = []
    for a, b in pairs:
        for s in (a, b):
            if s not in mols:
                mols[s] = Chem.MolFromSmiles(s)
        m1, m2 = mols[a], mols[b]
        if m1 is None or m2 is None:
            logger.warning("Skipping pair %s + %s: cannot parse %s", a, b, a if m1 is None else b)
            continue
        for name, rxn in reactions:
            products = _run_both_orders(name, rxn, a, b, m1, m2)
            if products:
                results.append(
                    ReactionResult(
                        reactant_a=a,
                        reactant_b=b,
                        reaction_name=name,
                        products=sorted(products),
                    )
                )
    return results


def _worker_init(reactions: tuple[tuple[str, str], ...]) -> None:
    global _WORKER_REACTIONS
    _WORKER_REACTIONS = compile_reactions(dict(reactions))


def _worker_run(pairs: list[Pair]) -> list[ReactionResult]:
    assert _WORKER_REACTIONS is not None, "worker not initialised"
    return _run_pairs(_WORKER_REACTIONS, pairs)


class CustomReactionEnumerator:
    """Enumerate the products of custom reaction SMARTS for reactant pairs.

    Parameters
    ----------
    reactions : Mapping[str, str]
        ``{name: smarts}``; each SMARTS needs two reactant templates and at
        least one product template.
    n_cores : int
        Worker processes for ``parallel=True``; ``0`` or ``-1`` means all cores.

    Use it as a context manager (or call :meth:`close`) so the worker pool,
    if one was started, is shut down.
    """

    def __init__(self, reactions: Mapping[str, str], n_cores: int = 1) -> None:
        if not reactions:
            raise ValueError("reactions must not be empty")
        self.reactions: dict[str, str] = dict(reactions)
        self._compiled = compile_reactions(self.reactions)
        self.n_cores = (os.cpu_count() or 1) if n_cores in (0, -1) else max(1, int(n_cores))
        self._pool: ProcessPoolExecutor | None = None

    def _get_pool(self) -> ProcessPoolExecutor:
        if self._pool is None:
            if getattr(multiprocessing.current_process(), "_inheriting", False):
                # A spawn/forkserver worker is importing an unguarded __main__.
                raise RuntimeError(
                    "rxnpipeline attempted to start worker processes while a worker was "
                    "still importing the main module. With the 'spawn' or 'forkserver' "
                    "start method, protect the entry point of scripts that use "
                    'parallel processing with `if __name__ == "__main__":`.'
                )
            self._pool = ProcessPoolExecutor(
                max_workers=self.n_cores,
                initializer=partial(_worker_init, tuple(self.reactions.items())),
            )
        return self._pool

    def close(self) -> None:
        """Shut down the worker pool, if any.  Safe to call more than once."""
        pool, self._pool = self._pool, None
        if pool is not None:
            pool.shutdown(wait=True, cancel_futures=True)

    def __enter__(self) -> CustomReactionEnumerator:
        return self

    def __exit__(self, *_: object) -> None:
        self.close()

    def __del__(self) -> None:
        try:
            pool = getattr(self, "_pool", None)
            if pool is not None:
                self._pool = None
                pool.shutdown(wait=False, cancel_futures=True)
        except Exception:  # noqa: S110 - interpreter shutdown in __del__; nothing to report to
            pass

    def enumerate_pair(self, a: str, b: str) -> list[ReactionResult]:
        """Results for one pair, one per reaction that gives a product."""
        return _run_pairs(self._compiled, [(a, b)])

    def enumerate_pairs(
        self, pairs: Iterable[Pair], parallel: bool = False
    ) -> list[ReactionResult]:
        """Results for all *pairs*, in input order (within a pair, in reaction order)."""
        pair_list = [(str(a), str(b)) for a, b in pairs]
        if not parallel or self.n_cores == 1 or len(pair_list) < 2:
            return _run_pairs(self._compiled, pair_list)
        n_batches = min(len(pair_list), self.n_cores * 4)
        size = -(-len(pair_list) // n_batches)
        batches = [pair_list[i : i + size] for i in range(0, len(pair_list), size)]
        pool = self._get_pool()
        futures = [pool.submit(_worker_run, batch) for batch in batches]
        results: list[ReactionResult] = []
        try:
            for fut in futures:
                results.extend(fut.result())
        except BrokenExecutor:
            # Drop the broken pool so the next call starts a fresh one.
            broken, self._pool = self._pool, None
            if broken is not None:
                broken.shutdown(wait=False, cancel_futures=True)
            raise
        finally:
            for fut in futures:
                fut.cancel()
        return results


__all__ = ["CustomReactionEnumerator", "compile_reactions"]

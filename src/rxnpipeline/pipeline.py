# Copyright 2026 Sung-Hun Bae
# SPDX-License-Identifier: Apache-2.0
#
# Part of rxnpipeline, an add-on to smartreact (https://github.com/MolecularAI/smartreact).
# See NOTICE.
"""Fluent, multi-step reaction enumeration on named building-block libraries.

This module provides:

* :class:`BBLibrary` -- a read-only ``{canonical_smiles: name}`` mapping of
  building blocks, read from an SDF or SMILES file or wrapped from a dict.
* :class:`ProductRecord` -- the provenance of one enumerated product.
* :class:`Reaction` -- a user-defined two-component reaction SMARTS, used in
  ``reaction_list`` alone or together with bundled reaction names.
* :func:`find_reactions` -- which reactions turn an example pair of reactants
  into a given product.
* :class:`ReactionPipeline` -- a fluent (method-chaining) workflow that runs a
  sequence of reaction, deprotection and filter steps on a library, keeps the
  provenance of every product, and writes the result to CSV, SDF, SMILES,
  HTML or PDF files.

Every pipeline step returns a **new** :class:`ReactionPipeline`; the receiver
and all inputs are never modified, so intermediate states can be reused.

Example
-------
::

    from rxnpipeline import BBLibrary, ReactionPipeline

    if __name__ == "__main__":  # required when n_cores > 1 (spawn/forkserver)
        amines = (
            BBLibrary(n_cores=8)
            .append_sdf("/data/bb/amines.sdf", name_property="ID")
            .label("amines")
            .clean()
            .compute_keys()  # optional: stored by save(), reused by react()
        )

        result = (
            ReactionPipeline({"OC(=O)c1ccc(F)nc1": "core"}, n_cores=8)  # used by every step
            .react(amines, reaction_list=["amide_coupling"])
            .deprotect()
            .unique()  # one record per deprotected structure
            .react(amines, reaction_list=["snar_amine"])
            .deprotect()
            .unique()
            .property()  # populate molecular property columns
            .write_csv("/data/out/products.csv")
            .write_sdf("/data/out/products.sdf")
            .write_smi("/data/out/products.smi")
            .write_html("/data/out/products.html")  # first 50 rows, with structures
            .write_pdf("/data/out/products.pdf", limit=20)
        )
        print(len(result), result.history)

Custom reactions
----------------
``reaction_list`` holds exactly the reactions a :meth:`ReactionPipeline.react`
step runs; custom reactions are :class:`Reaction` objects in the same list::

    from rxnpipeline import Reaction

    n_alk = Reaction("n_alkylation", "[NX3;H1,H2;!$(NC=O):1].[CH2:2][Br,Cl,I]>>[N:1][C:2]")

    p.react(halides, reaction_list="amide_coupling")           # one bundled reaction
    p.react(halides, reaction_list=n_alk)                       # custom only
    p.react(halides, reaction_list=["snar_amine", n_alk])       # bundled + custom
    p.react(halides, reaction_list=["all", n_alk])              # all bundled + custom
    p.react(halides, reaction_list={"n_alkylation": n_alk.smarts})  # dict = custom only

Call :func:`rxnpipeline.setup_logging` in your script or notebook to see the
progress messages with timestamps and function names, or configure the
``rxnpipeline`` logger yourself (logger ``rxnpipeline.pipeline``).
"""

from __future__ import annotations

import contextlib
import csv
import html
import io
import itertools
import logging
import random
import time
import warnings
from collections.abc import Callable, Iterable, Iterator, Mapping
from dataclasses import dataclass, replace
from pathlib import Path
from typing import TYPE_CHECKING, Any, Literal, TypeVar, cast

if TYPE_CHECKING:
    import polars

from rdkit import Chem
from rdkit.Chem import QED, AllChem, Crippen, Descriptors, rdMolDescriptors
from rdkit.Chem.Draw import rdMolDraw2D
from smartreact import ReactionEnumerator, ReactionResult
from tqdm.auto import tqdm

from ._keys import Keys, all_categories, compute_keys, needed_categories
from ._utils import (
    _exc_text,
    _map_in_order,
    _prepare_output,
    _resolve_n_cores,
    _smiles_problem,
    _task_size,
)
from .buildingblock import BBLibrary
from .catalog import available_reactions
from .custom import CustomReactionEnumerator
from .deprotection import (
    _predeprotect_and_cap,
    _uncap_smiles,
    deprotect_smiles,
    get_deprotections,
)

__all__ = [
    "CSV_COLUMNS",
    "PROPERTY_COLUMNS",
    "BBLibrary",
    "ProductRecord",
    "Reaction",
    "ReactionPipeline",
    "compute_properties",
    "find_reactions",
]

logger = logging.getLogger(__name__)

#: Molecular-property columns appended to every CSV row, in this order.
PROPERTY_COLUMNS: tuple[str, ...] = (
    "mw",
    "heavy_atoms",
    "rotatable_bonds",
    "tpsa",
    "qed",
    "logp",
    "hbd",
    "hba",
)

#: Full CSV header written by :meth:`ReactionPipeline.write_csv`.
CSV_COLUMNS: tuple[str, ...] = (
    "name",
    "reactant_a",
    "reactant_a_name",
    "reactant_b",
    "reactant_b_name",
    "reaction_name",
    "product",
    "deprotected",
    *PROPERTY_COLUMNS,
)

# Index of the first property column in a CSV_COLUMNS row.
_FIRST_PROPERTY = len(CSV_COLUMNS) - len(PROPERTY_COLUMNS)

PropertyValues = list[float | int | str]

# Key cache of a pipeline: smiles -> (keys found, categories checked)
_KeyCache = dict[str, tuple[Keys, Keys]]
# Property cache shared by a pipeline and the pipelines derived from it: smiles -> values
_PropertyCache = dict[str, PropertyValues]
# Molblock cache, shared the same way: smiles -> V2000 block without its title line, or
# None if the structure cannot be written (an empty molecule is written instead)
_MolblockCache = dict[str, str | None]
# V2000 block of an empty molecule, without its title line
_EMPTY_MOLBLOCK: str = Chem.MolToMolBlock(Chem.Mol()).split("\n", 1)[1]
_UNCHECKED: tuple[Keys, Keys] = (frozenset(), frozenset())
# SMILES columns of CSV_COLUMNS that write_html() and write_pdf() depict
_STRUCTURE_COLUMNS: tuple[str, ...] = ("reactant_a", "reactant_b", "product", "deprotected")
# Size of one structure depiction: SVG user units in write_html(), points in write_pdf()
_DEPICTION_WIDTH, _DEPICTION_HEIGHT = 240, 180
# write_pdf() renders PNGs at this multiple of the printed size
_PNG_SCALE = 2

R = TypeVar("R")


def compute_properties(smiles: str) -> list[float | int | str]:
    """Compute the :data:`PROPERTY_COLUMNS` descriptors for one SMILES.

    Parameters
    ----------
    smiles : str
        Molecule to describe.

    Returns
    -------
    list
        ``[MW, heavy atoms, rotatable bonds, TPSA, QED, LogP, HBD, HBA]``.
        LogP is Crippen's (``Crippen.MolLogP``); HBD and HBA are RDKit's
        ``CalcNumHBD`` / ``CalcNumHBA`` counts (the same as
        ``Descriptors.NumHDonors`` / ``NumHAcceptors``).  MW, TPSA and LogP
        are rounded to 2 decimals, QED to 3.  If the SMILES cannot be parsed or
        a descriptor fails, a warning is logged and a list of empty strings
        is returned so the caller can still write (and count) the row.
    """
    values, problem = _properties(smiles)
    if problem:
        logger.warning("%s", problem)
    return values


def _properties(smiles: str, mol: Chem.Mol | None = None) -> tuple[PropertyValues, str | None]:
    """Properties of *smiles* and a warning message if they could not be computed."""
    if mol is None:
        mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return [""] * len(PROPERTY_COLUMNS), (
            f"Property calculation skipped (unparseable SMILES): {smiles}"
        )
    try:
        return [
            round(Descriptors.MolWt(mol), 2),  # type: ignore[attr-defined]
            mol.GetNumHeavyAtoms(),
            rdMolDescriptors.CalcNumRotatableBonds(mol),
            round(rdMolDescriptors.CalcTPSA(mol), 2),
            round(QED.qed(mol), 3),
            round(Crippen.MolLogP(mol), 2),  # type: ignore[attr-defined]
            rdMolDescriptors.CalcNumHBD(mol),
            rdMolDescriptors.CalcNumHBA(mol),
        ], None
    except Exception as exc:  # RDKit descriptor errors are untyped; reported, never silent
        return [""] * len(PROPERTY_COLUMNS), f"Property calculation failed for {smiles}: {exc}"


def _properties_chunk(smiles: list[str]) -> list[tuple[PropertyValues, str | None]]:
    """Worker function: :func:`_properties` of each SMILES (warnings go back to the caller)."""
    return [_properties(s) for s in smiles]


def _molblock(smiles: str, mol: Chem.Mol | None = None) -> tuple[str | None, str | None]:
    """V2000 block of *smiles* without its title line, and a warning message if it failed.

    The molecule has no conformer, so ``MolToMolBlock`` computes the same 2D
    layout that ``Chem.SDWriter`` would.  An unparseable SMILES gives
    ``(None, None)``: :meth:`ReactionPipeline.write_sdf` counts those itself.
    """
    if mol is None:
        mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None, None
    try:
        block = Chem.MolToMolBlock(mol)
    except Exception as exc:  # RDKit errors are untyped; reported with the SMILES, never silent
        return (
            None,
            f"Molblock failed for {smiles} (written as an empty molecule): {_exc_text(exc)}",
        )
    return block.split("\n", 1)[1], None


def _molblocks_chunk(smiles: list[str]) -> list[tuple[str | None, str | None]]:
    """Worker function: :func:`_molblock` of each SMILES (warnings go back to the caller)."""
    return [_molblock(s) for s in smiles]


def _draw(drawer: rdMolDraw2D.MolDraw2D, smiles: str, mols: Mapping[str, Chem.Mol]) -> str | None:
    """Draw *smiles* with *drawer*; return a warning message if it failed, else ``None``.

    A cached molecule from *mols* is copied first, so drawing never changes
    the pipeline's cached ``Chem.Mol`` objects.  Set the drawer's options
    before calling.
    """
    cached = mols.get(smiles)
    mol = Chem.Mol(cached) if cached is not None else Chem.MolFromSmiles(smiles)
    if mol is None:
        return f"Depiction skipped (unparseable SMILES): {smiles}"
    try:
        drawer.DrawMolecule(mol)
        drawer.FinishDrawing()
    except Exception as exc:  # RDKit errors are untyped; reported with the SMILES
        return f"Depiction failed for {smiles}: {_exc_text(exc)}"
    return None


def _log_unreacted(
    label: str,
    library_a: Mapping[str, str],
    library_b: Mapping[str, str],
    reacted_a: set[str],
    reacted_b: set[str],
    cap_map_a: Mapping[str, str],
    cap_map_b: Mapping[str, str],
    report: bool,
) -> None:
    """Log how many reactants of each library of a :meth:`ReactionPipeline.react` step reacted.

    *library_a* / *library_b* are the libraries as enumerated (after
    ``limit`` and, when deprotecting, capped); *reacted_a* / *reacted_b*
    hold their SMILES that gave at least one kept product.  With *report*,
    every unreacted reactant is logged with its original SMILES and name.
    """
    for role, library, reacted, cap_map in (
        ("library", library_a, reacted_a, cap_map_a),
        ("partner", library_b, reacted_b, cap_map_b),
    ):
        unreacted = [s for s in library if s not in reacted]
        logger.info(
            "%s: %s reactants: %d total, %d reacted, %d unreacted",
            label,
            role,
            len(library),
            len(library) - len(unreacted),
            len(unreacted),
        )
        if report:
            for smi in unreacted:
                logger.info(
                    "%s: unreacted %s reactant %s %s",
                    label,
                    role,
                    cap_map.get(smi, smi),
                    library[smi],
                )


def _svg_body(smiles: str, mols: Mapping[str, Chem.Mol]) -> tuple[str | None, str | None]:
    """Inner SVG elements of a depiction of *smiles* (no ``<svg>`` wrapper), and a warning.

    The result goes into an SVG ``<symbol>`` with ``viewBox="0 0 W H"``
    (:data:`_DEPICTION_WIDTH` x :data:`_DEPICTION_HEIGHT`).
    """
    drawer = rdMolDraw2D.MolDraw2DSVG(_DEPICTION_WIDTH, _DEPICTION_HEIGHT)
    # no background <rect>: smaller, transparent (RDKit's stubs mistype this attribute)
    drawer.drawOptions().clearBackground = False  # type: ignore[assignment]
    if problem := _draw(drawer, smiles, mols):
        return None, problem
    svg = drawer.GetDrawingText()
    start = svg.find(">", svg.find("<svg")) + 1
    end = svg.rfind("</svg>")
    if start <= 0 or end < start:
        return None, f"Depiction failed for {smiles}: unexpected SVG output from RDKit"
    return svg[start:end].replace("<!-- END OF HEADER -->", "").strip(), None


def _png(smiles: str, mols: Mapping[str, Chem.Mol]) -> tuple[bytes | None, str | None]:
    """PNG depiction of *smiles* (:data:`_PNG_SCALE` x the printed size), and a warning.

    The background is white (no alpha channel), so the PDF stores one image
    object per structure and no soft mask.
    """
    drawer = rdMolDraw2D.MolDraw2DCairo(
        _DEPICTION_WIDTH * _PNG_SCALE, _DEPICTION_HEIGHT * _PNG_SCALE
    )
    if problem := _draw(drawer, smiles, mols):
        return None, problem
    return drawer.GetDrawingText(), None


def _properties_of(
    smiles: list[str],
    *,
    n_cores: int,
    progress: bool,
    desc: str,
    mols: dict[str, Chem.Mol] | None = None,
) -> dict[str, PropertyValues]:
    """``{smiles: properties}`` for unique *smiles*, in a process pool when ``n_cores > 1``.

    Warnings for structures whose properties fail are logged here, in the
    calling process.  When *mols* is given and running serially, cached Mol
    objects are passed to :func:`_properties` to avoid re-parsing SMILES.
    """
    return _per_structure(
        _properties_chunk,
        _properties,
        smiles,
        n_cores=n_cores,
        progress=progress,
        desc=desc,
        mols=mols,
    )


def _molblocks_of(
    smiles: list[str],
    *,
    n_cores: int,
    progress: bool,
    desc: str,
    mols: dict[str, Chem.Mol] | None = None,
) -> dict[str, str | None]:
    """``{smiles: molblock}`` (see :func:`_molblock`), in a process pool when ``n_cores > 1``."""
    return _per_structure(
        _molblocks_chunk,
        _molblock,
        smiles,
        n_cores=n_cores,
        progress=progress,
        desc=desc,
        mols=mols,
    )


def _per_structure(
    chunk_fn: Callable[[list[str]], list[tuple[R, str | None]]],
    item_fn: Callable[[str, Chem.Mol | None], tuple[R, str | None]],
    smiles: list[str],
    *,
    n_cores: int,
    progress: bool,
    desc: str,
    mols: dict[str, Chem.Mol] | None = None,
) -> dict[str, R]:
    """``{smiles: value}`` from *chunk_fn*, run on chunks of *smiles* in order.

    Workers receive only SMILES.  Each result is ``(value, warning or None)``;
    warnings are logged here, in the calling process.  When *mols* is given
    and running serially, *item_fn* is called with the cached Mol object to
    skip the ``Chem.MolFromSmiles`` call.
    """
    n_workers = _resolve_n_cores(n_cores)
    size = _task_size(len(smiles), n_workers, max_size=2000)
    tasks = [smiles[i : i + size] for i in range(0, len(smiles), size)]
    out: dict[str, R] = {}
    start = time.perf_counter()
    use_mols = bool(mols) and n_workers <= 1
    with tqdm(total=len(smiles), desc=desc, unit="mol", disable=not progress) as bar:
        if use_mols:
            assert mols is not None  # for type checker
            for chunk in tasks:
                for smi in chunk:
                    values, problem = item_fn(smi, mols.get(smi))
                    if problem:
                        logger.warning("%s", problem)
                    out[smi] = values
                bar.update(len(chunk))
        else:
            for chunk, results in zip(
                tasks, _map_in_order(chunk_fn, tasks, n_workers), strict=True
            ):
                for smi, (values, problem) in zip(chunk, results, strict=True):
                    if problem:
                        logger.warning("%s", problem)
                    out[smi] = values
                bar.update(len(chunk))
    logger.info(
        "%s: %d structures in %.1f s (n_cores=%d)",
        desc,
        len(smiles),
        time.perf_counter() - start,
        n_cores,
    )
    return out


@dataclass(frozen=True)
class ProductRecord:
    """Provenance of one product from one :meth:`ReactionPipeline.react` step.

    Attributes
    ----------
    name : str
        Compound name, ``f"{reactant_a_name}{sep}{reactant_b_name}"``.
    reactant_a, reactant_a_name : str
        SMILES and name of the reactant from the pipeline's current library.
    reactant_b, reactant_b_name : str
        SMILES and name of the reactant from the partner library.
    reaction_name : str
        Name of the bundled or custom reaction that produced the product.
    product : str
        Product SMILES as returned by the enumerator.
    deprotected : str
        Product SMILES after :meth:`ReactionPipeline.deprotect`, or ``""``
        if no protecting group was removed.
    """

    name: str
    reactant_a: str
    reactant_a_name: str
    reactant_b: str
    reactant_b_name: str
    reaction_name: str
    product: str
    deprotected: str = ""

    @property
    def final(self) -> str:
        """The final structure: ``deprotected`` if set, otherwise ``product``."""
        return self.deprotected or self.product


@dataclass(frozen=True)
class Reaction:
    """A user-defined two-component reaction for :meth:`ReactionPipeline.react`.

    Pass it in ``reaction_list``, alone or mixed with bundled reaction names::

        n_alk = Reaction("n_alkylation", "[NX3;H1,H2:1].[C:2][Br,Cl,I]>>[N:1][C:2]")
        pipeline.react(halides, reaction_list=n_alk)                  # custom only
        pipeline.react(halides, reaction_list=["snar_amine", n_alk])  # bundled + custom

    Parameters
    ----------
    name : str
        Reaction name, used in :attr:`ProductRecord.reaction_name` and in
        :attr:`ReactionPipeline.history`.  It must not be empty and must not
        be the name of a bundled reaction (see
        :func:`~rxnpipeline.available_reactions`).
    smarts : str
        Reaction SMARTS with exactly two reactant templates and at least
        one product template, ``"[A].[B]>>[P]"``.

    Raises
    ------
    ValueError
        If the name is empty or taken by a bundled reaction, or the SMARTS
        cannot be parsed or does not have two reactants and a product.

    Notes
    -----
    Custom reactions bypass the functional-group template index, so they are
    tried on every pair in both orientations.  On large libraries a
    custom-only step can be much slower than a bundled reaction.
    """

    name: str
    smarts: str

    def __post_init__(self) -> None:
        if not isinstance(self.name, str) or not self.name.strip():
            raise ValueError("Reaction name must be a non-empty string")
        if self.name in available_reactions():
            raise ValueError(
                f"Reaction name {self.name!r} is a bundled reaction; choose another name "
                f"or pass {self.name!r} as a plain string to use the bundled templates"
            )
        try:
            rxn = AllChem.ReactionFromSmarts(self.smarts)  # type: ignore[attr-defined]
        except Exception as exc:  # RDKit raises ValueError or RuntimeError
            raise ValueError(f"Invalid reaction SMARTS for {self.name!r}: {self.smarts!r}") from exc
        if rxn is None:
            raise ValueError(f"Invalid reaction SMARTS for {self.name!r}: {self.smarts!r}")
        n_reactants = rxn.GetNumReactantTemplates()
        n_products = rxn.GetNumProductTemplates()
        if n_reactants != 2 or n_products < 1:
            raise ValueError(
                f"Reaction {self.name!r} must have 2 reactant templates and at least "
                f"1 product template, got {n_reactants} and {n_products}: {self.smarts!r}"
            )


def _resolve_reactions(
    reaction_list: str | Reaction | Iterable[str | Reaction] | Mapping[str, str],
    custom_reactions: Mapping[str, str] | None,
) -> tuple[Literal["all"] | tuple[str, ...], dict[str, str]]:
    """Split *reaction_list* into bundled names (or ``"all"``) and custom reactions.

    Returns ``(bundled, custom)`` where *custom* is ``{name: smarts}``.  Raises
    ``ValueError`` for unknown bundled names, conflicting custom names, SMARTS
    passed as a plain string, or an empty selection, and ``TypeError`` for
    items of the wrong type.
    """
    if isinstance(reaction_list, Mapping):
        items: list[object] = [Reaction(n, s) for n, s in reaction_list.items()]
    elif isinstance(reaction_list, (str, Reaction)):
        items = [reaction_list]
    else:
        items = list(reaction_list)
    if custom_reactions:
        items.extend(Reaction(n, s) for n, s in custom_reactions.items())

    use_all = False
    names: list[str] = []
    custom: dict[str, str] = {}
    for item in items:
        if isinstance(item, Reaction):
            if custom.get(item.name, item.smarts) != item.smarts:
                raise ValueError(f"Two custom reactions are named {item.name!r}")
            custom[item.name] = item.smarts
        elif isinstance(item, str):
            if item == "all":
                use_all = True
            elif ">>" in item:
                raise ValueError(
                    f"{item!r} looks like reaction SMARTS; wrap it as "
                    "Reaction(name, smarts) or pass {name: smarts}"
                )
            elif item not in names:
                names.append(item)
        else:
            raise TypeError(
                "reaction_list items must be bundled reaction names (str) or "
                f"Reaction objects, got {type(item).__name__}"
            )
    unknown = sorted(set(names) - set(available_reactions()))
    if unknown:
        raise ValueError(
            f"Unknown reaction name(s): {', '.join(unknown)}.  See "
            "rxnpipeline.available_reactions(), or use Reaction(name, smarts) "
            "for a custom reaction"
        )
    if not use_all and not names and not custom:
        raise ValueError("reaction_list selects no reactions")
    bundled: Literal["all"] | tuple[str, ...] = "all" if use_all else tuple(names)
    return bundled, custom


def _stored_keys(library: Mapping[str, str]) -> dict[str, Keys]:
    """Keys stored on a :class:`BBLibrary` (see :meth:`BBLibrary.compute_keys`), else none."""
    return library._keys if isinstance(library, BBLibrary) else {}


def _stored_mols(library: Mapping[str, str]) -> dict[str, Chem.Mol]:
    """Mol objects cached on a :class:`BBLibrary`, else empty."""
    return library._mols if isinstance(library, BBLibrary) else {}


def _enumeration_error(
    label: str,
    chunk: list[tuple[str, str]],
    exc: BaseException,
    run: Callable[[list[tuple[str, str]], bool], object],
    cap_map_a: Mapping[str, str],
    cap_map_b: Mapping[str, str],
) -> RuntimeError:
    """Error naming the reactant pair of *chunk* that makes *run* fail.

    The pairs are re-run one at a time, serially; when none fails alone (e.g.
    a worker process died), the error names the chunk's first and last pairs.
    Capped SMILES are mapped back to the original building blocks.
    """

    def show(pair: tuple[str, str]) -> str:
        a, b = pair
        return f"{cap_map_a.get(a, a)!r} + {cap_map_b.get(b, b)!r}"

    for pair in chunk:
        try:
            run([pair], False)
        except Exception as pair_exc:  # re-raised below with the reactant SMILES
            return RuntimeError(
                f"{label}: enumeration failed for {show(pair)}: {_exc_text(pair_exc)}"
            )
    return RuntimeError(
        f"{label}: enumeration of {len(chunk)} pairs ({show(chunk[0])} ... {show(chunk[-1])}) "
        f"failed with {_exc_text(exc)}; no single pair fails when run alone"
    )


def _canonical(smiles: str, role: str) -> str:
    """Canonical isomeric SMILES of *smiles*; ``ValueError`` naming *role* if unparseable."""
    mol = Chem.MolFromSmiles(smiles) if smiles else None
    if mol is None:
        raise ValueError(f"Cannot parse {role} SMILES: {smiles!r}")
    return Chem.MolToSmiles(mol)


def find_reactions(
    a: str,
    b: str,
    product: str,
    reaction_list: str | Reaction | Iterable[str | Reaction] | Mapping[str, str] = "all",
) -> list[str]:
    """Return the reactions that turn reactants *a* and *b* into *product*.

    Every selected reaction is run on the pair, in both reactant orders, and
    a reaction matches when one of its products is *product* (compared as
    canonical isomeric SMILES).  Use it to check whether an example reaction
    is covered by the bundled templates, or whether a custom
    :class:`Reaction` reproduces it.

    Parameters
    ----------
    a, b : str
        SMILES of the two reactants, in any order.  They are used as given
        (not cleaned), so pass the neutral parent structures.
    product : str
        SMILES of the expected product.
    reaction_list : str, Reaction, iterable of str/Reaction, or Mapping
        Reactions to test, as in :meth:`ReactionPipeline.react`.  Default:
        all bundled reactions.

    Returns
    -------
    list[str]
        Names of the matching reactions, bundled ones first, each sorted
        alphabetically.  An empty list means no selected reaction gives
        *product* from this pair.

    Raises
    ------
    ValueError
        If a SMILES cannot be parsed or *reaction_list* is invalid.

    Examples
    --------
    >>> find_reactions("OC(=O)c1cccnc1", "NCC", "CCNC(=O)c1cccnc1")  # doctest: +SKIP
    ['amide_coupling']
    >>> find_reactions("NCC", "BrCc1ccccc1", "CCNCc1ccccc1")  # doctest: +SKIP
    []
    >>> n_alk = Reaction("n_alkylation", "[NX3;H1,H2;!$(NC=O):1].[CH2:2][Br,Cl,I]>>[N:1][C:2]")
    >>> find_reactions("NCC", "BrCc1ccccc1", "CCNCc1ccccc1", ["all", n_alk])  # doctest: +SKIP
    ['n_alkylation']

    Notes
    -----
    Bundled templates are only tried when the functional-group keys of the
    reactants fit them, exactly as in enumeration, so a match here means the
    pipeline will make the product.  Stereochemistry must agree: a product
    written with stereocentres does not match an unspecified one.
    """
    a_c = _canonical(a, "reactant a")
    b_c = _canonical(b, "reactant b")
    target = _canonical(product, "product")
    bundled, custom = _resolve_reactions(reaction_list, None)
    found: set[str] = set()
    if bundled:
        with ReactionEnumerator(reaction_list=bundled) as enumerator:
            # enumerate_pair already tries each template in both reactant orders
            for result in enumerator.enumerate_pair(a_c, b_c):
                if target in result.products:
                    found.add(result.reaction_name)
    if custom:
        with CustomReactionEnumerator(custom) as custom_enumerator:
            for result in custom_enumerator.enumerate_pair(a_c, b_c):
                if target in result.products:
                    found.add(result.reaction_name)
    return sorted(found - set(custom)) + sorted(found & set(custom))


class ReactionPipeline:
    """Fluent workflow for a sequence of reactions on a named library.

    The pipeline holds a *library* ``{smiles: name}`` and, after a
    :meth:`react` step, the :class:`ProductRecord` of every product of that
    step.  Each step returns a new pipeline whose library is the output of
    the step, so reactions can be chained: the products of one
    :meth:`react` (after an optional :meth:`deprotect`) are the ``A``
    reactants of the next.  :meth:`write_csv`, :meth:`write_sdf` and
    :meth:`write_smi` return the pipeline itself, so they can sit anywhere
    in a chain.

    Parameters
    ----------
    library : Mapping[str, str]
        Starting ``{smiles: name}`` molecules, e.g. a :class:`BBLibrary` or a
        plain dict.  SMILES are canonicalized; unparseable ones are dropped
        and counted in a warning.  The mapping is copied, never modified.
    n_cores : int, default 1
        Worker processes for every step of this pipeline and of the
        pipelines derived from it: key generation and enumeration in
        :meth:`react`, properties in :meth:`property`, and molblocks in
        :meth:`write_sdf`.  ``0`` or ``-1`` means all CPUs.  Those methods
        accept ``n_cores=`` to override it for one call.  Results do not
        depend on *n_cores*.
    progress : bool, default True
        Show progress bars (``tqdm``) in those steps and in
        :meth:`deprotect` (which runs in this process); each accepts
        ``progress=`` to override it.
    limit : int or None, default None
        Maximum number of partner building blocks to enumerate in
        :meth:`react`.  ``None`` means no limit.  Useful for small-scale
        testing of the pipeline.
    shuffle : bool, default False
        Shuffle the partner library before each :meth:`react` step so that
        the ``limit`` selects a random subset.
    random_seed : int, default 2026
        Seed for the shuffle.
    report_unreacted : bool, default False
        In every :meth:`react` step, also log the SMILES and name of each
        reactant that gave no product.  The numbers of reactants, reacted
        and unreacted reactants are logged either way.  :meth:`react`
        accepts ``report_unreacted=`` to override it for one step.

    Examples
    --------
    >>> p = (
    ...     ReactionPipeline({"OC(=O)c1ccccc1": "BzOH"})
    ...     .react({"NCC": "EtNH2"}, reaction_list=["amide_coupling"])
    ... )  # doctest: +SKIP
    >>> p.to_dict()  # doctest: +SKIP
    {'CCNC(=O)c1ccccc1': 'BzOH_EtNH2'}

    A custom reaction, alone or mixed with bundled ones:

    >>> n_alk = Reaction("n_alkylation", "[NX3;H1,H2;!$(NC=O):1].[CH2:2][Br,Cl,I]>>[N:1][C:2]")
    >>> q = ReactionPipeline({"NCC": "EtNH2"}).react(
    ...     {"BrCc1ccccc1": "BnBr"}, reaction_list=["snar_amine", n_alk]
    ... )  # doctest: +SKIP
    >>> q.history  # doctest: +SKIP
    ['react(snar_amine; custom: n_alkylation)']
    >>> q.to_dict()  # doctest: +SKIP
    {'CCNCc1ccccc1': 'EtNH2_BnBr'}

    Notes
    -----
    With ``n_cores > 1``, :meth:`react`, :meth:`property` and
    :meth:`write_sdf` start process pools.  Under the ``spawn``/``forkserver``
    start methods, run them from a notebook or behind an
    ``if __name__ == "__main__":`` guard.
    """

    def __init__(
        self,
        library: Mapping[str, str],
        *,
        n_cores: int = 1,
        progress: bool = True,
        limit: int | None = None,
        shuffle: bool = False,
        random_seed: int = 2026,
        report_unreacted: bool = False,
    ) -> None:
        if not isinstance(library, Mapping):
            raise TypeError(f"library must be a Mapping[str, str], got {type(library).__name__}")
        stored = _stored_keys(library)
        stored_mol = _stored_mols(library)
        checked = all_categories() if stored else frozenset()
        canonical: dict[str, str] = {}
        keys: _KeyCache = {}
        mol_cache: dict[str, Chem.Mol] = {}
        n_failed = n_dup = 0
        for smi, name in library.items():
            mol = stored_mol.get(smi) or Chem.MolFromSmiles(smi)
            if mol is None:
                n_failed += 1
                logger.warning("Dropped unparseable input '%s': %s", name, smi)
                continue
            can = Chem.MolToSmiles(mol)
            if can in canonical:
                n_dup += 1
                continue
            canonical[can] = str(name)
            mol_cache[can] = mol
            if smi in stored:  # keys depend on the structure only
                keys[can] = (stored[smi], checked)
        if n_failed or n_dup:
            logger.warning(
                "Input library: %d unparseable, %d duplicate SMILES dropped", n_failed, n_dup
            )
        self._library: dict[str, str] = canonical
        self._records: tuple[ProductRecord, ...] = ()
        self._history: tuple[str, ...] = ()
        self._keys: _KeyCache = keys
        # Properties depend on the structure only, so one cache serves this pipeline and
        # every pipeline derived from it; it never changes what any step returns or writes.
        self._properties: _PropertyCache = {}
        # The same for the SDF molblocks (about 1-3 kB per structure).
        self._molblocks: _MolblockCache = {}
        self._mols: dict[str, Chem.Mol] = mol_cache
        self._n_cores = n_cores
        self._progress = progress
        self._limit = limit
        self._shuffle = shuffle
        self._random_seed = random_seed
        self._report_unreacted = report_unreacted

    @property
    def n_cores(self) -> int:
        """Default worker processes of :meth:`react`, :meth:`write_csv` and :meth:`write_sdf`."""
        return self._n_cores

    @property
    def progress(self) -> bool:
        """Whether progress bars are shown by default."""
        return self._progress

    # ------------------------------------------------------------------ #
    # internals
    # ------------------------------------------------------------------ #
    def _next(
        self,
        step: str,
        library: dict[str, str],
        records: tuple[ProductRecord, ...] | None = None,
        keys: _KeyCache | None = None,
    ) -> ReactionPipeline:
        """Return a new pipeline holding *library* with *step* appended to the history.

        If *records* is None, the current records are kept for the products
        whose final structure is still in *library*.  *library* must be a
        fresh dict owned by the new pipeline.
        """
        new = type(self).__new__(type(self))
        new._library = library
        if records is None:
            records = tuple(r for r in self._records if r.final in library)
        new._records = records
        new._history = (*self._history, step)
        new._keys = self._keys if keys is None else keys
        new._properties = self._properties  # shared: values depend on the structure only
        new._molblocks = self._molblocks  # shared for the same reason
        new._mols = self._mols  # shared: Mol depends on the structure only
        new._n_cores = self._n_cores
        new._progress = self._progress
        new._limit = self._limit
        new._shuffle = self._shuffle
        new._random_seed = self._random_seed
        new._report_unreacted = self._report_unreacted
        logger.debug("Step %s: %d molecules, %d records", step, len(library), len(records))
        return new

    # ------------------------------------------------------------------ #
    # steps (each returns a new pipeline)
    # ------------------------------------------------------------------ #
    def filter(
        self, predicate: Callable[[str, str], bool], name: str = "filter"
    ) -> ReactionPipeline:
        """Keep only the molecules for which ``predicate(smiles, name)`` is true.

        Records whose final structure is removed are dropped as well.

        Parameters
        ----------
        predicate : callable
            ``predicate(smiles, name) -> bool``.
        name : str
            Label recorded in :attr:`history`.
        """
        kept: dict[str, str] = {}
        for s, n in self._library.items():
            try:
                keep = predicate(s, n)
            except Exception as exc:  # re-raised with the molecule that caused it
                raise RuntimeError(
                    f"{name}: predicate failed for {n!r} {s!r}: {_exc_text(exc)}"
                ) from exc
            if keep:
                kept[s] = n
        logger.info("%s: kept %d of %d molecules", name, len(kept), len(self._library))
        return self._next(name, kept)

    def unique(self) -> ReactionPipeline:
        """Keep one product record per final structure.

        Records are compared by :attr:`ProductRecord.final` (the deprotected
        SMILES if set, otherwise the product), and the first record of each
        structure is kept.  Use it after :meth:`deprotect`, where products
        that differed only by a protecting group become the same molecule,
        e.g. the products of Boc-piperazine and piperazine.

        The library is already unique by SMILES and is not changed.  Before
        any :meth:`react` step there are no records and nothing is removed.

        Returns
        -------
        ReactionPipeline
            A new pipeline; the number of removed records is logged.
        """
        seen: set[str] = set()
        kept: list[ProductRecord] = []
        for r in self._records:
            if r.final not in seen:
                seen.add(r.final)
                kept.append(r)
        logger.info(
            "unique: kept %d of %d records (%d duplicates removed)",
            len(kept),
            len(self._records),
            len(self._records) - len(kept),
        )
        return self._next("unique", dict(self._library), tuple(kept))

    def deprotect(
        self,
        deprotections: Iterable[object] | None = None,
        *,
        progress: bool | None = None,
    ) -> ReactionPipeline:
        """Remove protecting groups from every molecule and product record.

        Parameters
        ----------
        deprotections : iterable of ``rdDeprotect.DeprotectData``, optional
            Rules to apply.  None (default) uses
            :func:`~rxnpipeline.get_deprotections`: 21 of the 25 RDKit
            built-ins plus rxnpipeline's 22 custom rules.  The N-acetyl,
            N-benzoyl and N-para-methoxyphenyl (PMP) amine rules are left
            out because they would also undo bonds formed by :meth:`react`
            (amides of acetic/benzoic acid, products of p-anisidine), and
            the Acetal/Ketal rule because it gives an alcohol instead of the
            carbonyl and opens permanent ketal rings; pass e.g.
            ``get_deprotections(include_n_acyl=True, include_pmp=True)`` or
            ``get_deprotections(include_acetal_ketal=True)`` to apply them.
        progress : bool, optional
            Show a progress bar over the distinct structures (library
            molecules and record products, each deprotected once).
            Default: the pipeline's :attr:`progress`.

        Notes
        -----
        When the deprotection rules would also undo a bond formed by a
        preceding :meth:`react` step (e.g. ester deprotection after
        ``esterification``), consider using ``react(deprotect=True)``
        instead, which deprotects and caps the building blocks *before*
        enumeration so reaction-formed bonds are never at risk.

        Molecules that RDKit cannot process, or whose deprotected structure
        is not a valid molecule (see :func:`~rxnpipeline.deprotect_smiles`),
        keep their original SMILES; they are counted and logged.  Molecules
        that become identical after deprotection are merged in the library
        (first name kept), while every
        record keeps its own row with the ``deprotected`` field filled in.
        Chain :meth:`unique` to keep one record per deprotected structure.
        """
        rules = get_deprotections() if deprotections is None else list(deprotections)
        progress = self._progress if progress is None else progress
        # Each distinct structure once: library molecules first, then record products.
        structures = list(dict.fromkeys([*self._library, *(r.final for r in self._records)]))
        final: dict[str, str] = {}
        n_failed = 0
        with tqdm(total=len(structures), desc="deprotect", unit="mol", disable=not progress) as bar:
            for smi in structures:
                out = deprotect_smiles(smi, deprotections=rules)  # type: ignore[arg-type]
                if out is None:
                    n_failed += 1
                    logger.warning("Deprotection failed, keeping original: %s", smi)
                final[smi] = out or smi
                bar.update()

        library: dict[str, str] = {}
        n_changed = n_merged = 0
        for smi, name in self._library.items():
            out = final[smi]
            n_changed += out != smi
            if out in library:
                n_merged += 1
                continue
            library[out] = name

        records = []
        for r in self._records:
            out = final[r.final]
            records.append(replace(r, deprotected=out if out != r.product else ""))

        logger.info(
            "deprotect: %d of %d molecules changed, %d merged, %d failed",
            n_changed,
            len(self._library),
            n_merged,
            n_failed,
        )
        return self._next("deprotect", library, tuple(records))

    def react(
        self,
        partner: Mapping[str, str],
        reaction_list: str | Reaction | Iterable[str | Reaction] | Mapping[str, str] = "all",
        *,
        n_cores: int | None = None,
        parallel: bool | None = None,
        chunk_size: int = 1000,
        name_sep: str = "_",
        progress: bool | None = None,
        custom_reactions: Mapping[str, str] | None = None,
        deprotect: bool = False,
        deprotections: Iterable[object] | None = None,
        limit: int | None = None,
        shuffle: bool | None = None,
        random_seed: int | None = None,
        report_unreacted: bool | None = None,
    ) -> ReactionPipeline:
        """Enumerate all ``current library x partner`` pairs.

        The products become the library of the returned pipeline (named
        ``f"{a_name}{name_sep}{b_name}"``) and a :class:`ProductRecord` is
        stored for each product.

        The same product SMILES often comes from more than one route: both
        orientations of a pair when the two libraries overlap (``A_B`` and
        ``B_A``), several reactions for one pair (e.g. ``B-H`` and
        ``snar_amine``), or several templates of one reaction.  A record is
        kept for every route, so :meth:`write_csv` writes every reaction and
        pair that gives a product, and the number of duplicate routes is
        logged; chain :meth:`unique` to keep only the first record of each
        product.  The library always holds each product once, under the name
        of its first record.

        Parameters
        ----------
        partner : Mapping[str, str]
            ``{smiles: name}`` of the second reactant (e.g. a cleaned
            :class:`BBLibrary`).  SMILES are used as given, so they should
            be canonical.  Keys stored on a :class:`BBLibrary` (see
            :meth:`BBLibrary.compute_keys`) are used instead of computing them.
        reaction_list : str, Reaction, iterable of str/Reaction, or Mapping
            Exactly the reactions to run:

            * a bundled reaction name (``"amide_coupling"``), or ``"all"``
              (default) for every bundled reaction;
            * a :class:`Reaction` for a custom reaction only;
            * a list mixing bundled names, ``"all"`` and :class:`Reaction`
              objects, e.g. ``["snar_amine", Reaction(...)]``;
            * a ``{name: smarts}`` dict, shorthand for custom reactions only.

            Unknown names raise ``ValueError`` (see
            :func:`~rxnpipeline.available_reactions`).
        n_cores : int, optional
            Worker processes for key generation and enumeration; ``0`` or
            ``-1`` uses all CPUs.  Default: the pipeline's :attr:`n_cores`.
        parallel : bool, optional
            Use the process pool for enumeration.  Default: ``n_cores != 1``.
        chunk_size : int
            Pairs per enumeration chunk; bounds peak memory.
        name_sep : str
            Separator between the two reactant names in product names.
        progress : bool, optional
            Default: the pipeline's :attr:`progress`.  Show progress bars
            (``tqdm``; a widget in notebooks, text on stderr elsewhere):
            first for computing the functional-group keys
            of molecules not seen before (molecules done, rate, time left),
            then for the pairs (pairs done, rate, time left, products so
            far).  The pair bar advances once per finished chunk of
            *chunk_size* pairs.  False shows no bars; the INFO log still says
            when each stage starts and ends.
        custom_reactions : Mapping[str, str], optional
            Deprecated: pass :class:`Reaction` objects or a ``{name: smarts}``
            dict in *reaction_list* instead.  Still added to *reaction_list*.
        deprotect : bool, default False
            Pre-deprotect both building-block libraries before enumeration.
            Each deprotection site is capped with an inert ``[Xe]`` atom
            so that it cannot participate in the reaction, the capped
            libraries are enumerated as usual, and every product is then
            uncapped (``[Xe]`` removed, hydrogen restored).  This avoids
            the conflict where :meth:`deprotect` would undo a bond that
            the reaction just formed (e.g. esterification products
            hydrolysed back by the methyl-ester deprotection rule).
            When True, a separate :meth:`deprotect` call is unnecessary.

            Building blocks without protecting groups pass through
            unchanged.  Stereochemistry (R/S, E/Z) is preserved.
        deprotections : iterable of ``rdDeprotect.DeprotectData``, optional
            Rules for *deprotect*.  None (default) uses
            :func:`~rxnpipeline.get_deprotections` with its defaults; pass
            e.g. ``get_deprotections(include_aromatic_n_alkyl=True)`` to also
            remove Bn, PMB and MOM from aromatic ring nitrogens.  Because
            the building blocks are deprotected before the reaction, opt-in
            rules cannot undo bonds that the reaction forms.  Raises
            ``ValueError`` when given without ``deprotect=True``.
        limit : int or None, optional
            Maximum building blocks from *partner* to enumerate.  ``None``
            means use the pipeline's default (:attr:`_limit`).  Useful for
            small-scale testing.
        shuffle : bool or None, optional
            Shuffle *partner* before limiting.  ``None`` means use the
            pipeline's :attr:`_shuffle`.
        random_seed : int or None, optional
            Seed for the shuffle.  ``None`` means use the pipeline's
            :attr:`_random_seed`.
        report_unreacted : bool or None, optional
            Also log (INFO) the SMILES and name of every reactant of the
            current library and of *partner* that gave no product, i.e.
            matched no template of *reaction_list* with any reactant of the
            other library, or gave only products that were dropped as
            invalid.  The numbers of reactants, reacted and unreacted
            reactants of both libraries are logged whether or not this is
            set.  ``None`` means use the pipeline's setting (default
            False).

        Notes
        -----
        Products are compared by the SMILES the enumerator returns, which
        are canonical.  Bundled templates are looked up by the
        functional-group keys of both reactants.  Only the key rules that
        the selected reactions' templates use are checked (44 of 406 for
        ``amide_coupling``, 228 for ``"all"``), and the keys are cached on
        the pipeline with the rules checked, so a partner library reused in
        later steps is only checked for rules it has not been checked for.
        A step with only custom reactions computes no keys: custom
        reactions bypass the template index and are tried on every pair
        (see :class:`Reaction`).  Pairs are generated lazily.

        Neither enumerator sanitizes its products, so every new product is
        parsed once with RDKit.  Products RDKit cannot parse (e.g. from a
        custom SMARTS that also matches pyridine nitrogens and makes a
        neutral four-bonded N) are dropped: each is logged with its
        reactants, reaction and the reason, and the number of dropped
        products and records is logged at the end.
        """
        if custom_reactions is not None:
            warnings.warn(
                "react(custom_reactions=...) is deprecated; pass Reaction(name, smarts) "
                "objects or a {name: smarts} dict in reaction_list instead"
                + (
                    " (with the default reaction_list='all', every bundled reaction runs as well)"
                    if isinstance(reaction_list, str) and reaction_list == "all"
                    else ""
                ),
                DeprecationWarning,
                stacklevel=2,
            )
        bundled, custom = _resolve_reactions(reaction_list, custom_reactions)
        parts = [bundled if bundled == "all" else ", ".join(bundled)]
        if custom:
            parts.append(f"custom: {', '.join(custom)}")
        if deprotections is not None and not deprotect:
            raise ValueError("react(): deprotections requires deprotect=True")
        dp_rules = (
            (get_deprotections() if deprotections is None else list(deprotections))
            if deprotect
            else []
        )
        if deprotect:
            parts.append(
                "deprotect" if deprotections is None else f"deprotect: {len(dp_rules)} rules"
            )
        label = f"react({'; '.join(p for p in parts if p)})"
        n_cores = self._n_cores if n_cores is None else n_cores
        progress = self._progress if progress is None else progress
        library_a = self._library
        library_b = dict(partner)

        # -- small-scale testing: shuffle & limit --------------------
        effective_shuffle = self._shuffle if shuffle is None else shuffle
        effective_seed = self._random_seed if random_seed is None else random_seed
        effective_limit = self._limit if limit is None else limit
        if effective_shuffle:
            rng = random.Random(effective_seed)
            items_b = list(library_b.items())
            rng.shuffle(items_b)
            library_b = dict(items_b)
        if effective_limit is not None:
            library_b = dict(list(library_b.items())[:effective_limit])
            logger.info(
                "%s: partner library limited to %d of %d building blocks%s",
                label,
                len(library_b),
                len(partner),
                " (shuffled)" if effective_shuffle else "",
            )

        # -- pre-deprotect & cap -------------------------------------------
        # capped -> original; the original is the first BB that gave the capped
        # SMILES, the same BB whose name the capped molecule keeps, so records
        # pair each name with its own SMILES.
        cap_map_a: dict[str, str] = {}
        cap_map_b: dict[str, str] = {}
        if deprotect:
            capped_a: dict[str, str] = {}  # capped_smi -> name
            n_merged_a = 0
            for smi, name in library_a.items():
                capped = _predeprotect_and_cap(smi, dp_rules)  # type: ignore[arg-type]
                if capped in capped_a:
                    n_merged_a += 1
                    continue
                capped_a[capped] = name
                cap_map_a[capped] = smi
            capped_b: dict[str, str] = {}
            n_merged_b = 0
            for smi, name in library_b.items():
                capped = _predeprotect_and_cap(smi, dp_rules)  # type: ignore[arg-type]
                if capped in capped_b:
                    n_merged_b += 1
                    continue
                capped_b[capped] = name
                cap_map_b[capped] = smi
            if n_merged_a or n_merged_b:
                logger.info(
                    "%s: pre-deprotect merged %d + %d duplicate capped molecules",
                    label,
                    n_merged_a,
                    n_merged_b,
                )
            library_a = capped_a
            library_b = capped_b

        report = self._report_unreacted if report_unreacted is None else report_unreacted
        if parallel is None:
            parallel = n_cores != 1
        if not library_a or not library_b:
            logger.warning(
                "%s: empty input (%d x %d); no products", label, len(library_a), len(library_b)
            )
            _log_unreacted(label, library_a, library_b, set(), set(), cap_map_a, cap_map_b, report)
            return self._next(label, {}, ())

        if chunk_size < 1:
            raise ValueError(f"chunk_size must be >= 1, got {chunk_size}")
        total = len(library_a) * len(library_b)
        logger.info(
            "%s: %d x %d = %s pairs (chunk_size=%d, parallel=%s)",
            label,
            len(library_a),
            len(library_b),
            f"{total:,}",
            chunk_size,
            parallel,
        )
        keys = self._keys
        precomputed: dict[str, set[str]] = {}
        if bundled:
            keys = self._compute_keys(
                [*library_a, *library_b],
                needed_categories(bundled),
                stored=_stored_keys(partner),
                n_cores=n_cores,
                progress=progress,
                label=label,
            )
            # frozensets work like sets for smartreact, which only reads them
            precomputed = cast(
                "dict[str, set[str]]",
                {s: keys[s][0] for s in itertools.chain(library_a, library_b)},
            )
        pairs = ((a, b) for a in library_a for b in library_b)

        records: list[ProductRecord] = []
        products: dict[str, str] = {}
        n_hits = n_dup = 0  # n_dup: records whose product an earlier record already gave
        invalid: set[str] = set()  # products RDKit cannot parse, dropped
        n_invalid_records = 0
        # reactants (as enumerated, i.e. capped when deprotecting) with a kept record
        reacted_a: set[str] = set()
        reacted_b: set[str] = set()
        # Bundled reactions run in smartreact's ReactionEnumerator, custom ones
        # in CustomReactionEnumerator; the results of each chunk are merged in
        # pair order, bundled before custom within a pair.
        with (
            contextlib.ExitStack() as stack,
            tqdm(
                total=total,
                desc=label,
                unit="pair",
                unit_scale=total >= 10_000,  # 1.2M/5.0M for big runs, 15/15 for small
                disable=not progress,
            ) as bar,
        ):
            enumerator = (
                stack.enter_context(ReactionEnumerator(reaction_list=bundled, n_cores=n_cores))
                if bundled
                else None
            )
            custom_enumerator = (
                stack.enter_context(CustomReactionEnumerator(custom, n_cores=n_cores))
                if custom
                else None
            )

            def run_chunk(chunk: list[tuple[str, str]], par: bool) -> list[ReactionResult]:
                results: list[ReactionResult] = []
                if enumerator is not None:
                    results.extend(
                        enumerator.enumerate_pairs_lazy(
                            pairs=chunk,
                            parallel=par,
                            clean_smiles=False,
                            precomputed_keys=precomputed,
                            chunk_size=len(chunk),
                            sort_reactants=False,
                        )
                    )
                if custom_enumerator is not None:
                    results.extend(custom_enumerator.enumerate_pairs(chunk, parallel=par))
                    if enumerator is not None:
                        order = {pair: i for i, pair in enumerate(chunk)}
                        # stable sort: bundled results stay ahead of custom ones
                        results.sort(key=lambda r: order[(r.reactant_a, r.reactant_b)])
                return results

            # Chunks are cut here rather than inside the enumerator so the bar
            # advances only after a chunk's pairs are actually processed.
            while chunk := list(itertools.islice(pairs, chunk_size)):
                try:
                    results = run_chunk(chunk, parallel)
                except Exception as exc:  # re-raised with the failing reactant SMILES
                    raise _enumeration_error(
                        label, chunk, exc, run_chunk, cap_map_a, cap_map_b
                    ) from exc
                for result in results:
                    n_hits += 1
                    a_name = library_a[result.reactant_a]
                    b_name = library_b[result.reactant_b]
                    name = f"{a_name}{name_sep}{b_name}"
                    # Map back to original BB SMILES when deprotecting.
                    orig_a = cap_map_a.get(result.reactant_a, result.reactant_a)
                    orig_b = cap_map_b.get(result.reactant_b, result.reactant_b)
                    for product in result.products:
                        final_product = product
                        uncap_problem: str | None = None
                        if deprotect:
                            try:
                                final_product = _uncap_smiles(product)
                            except ValueError as exc:  # counted and logged as invalid below
                                uncap_problem = str(exc)
                        if final_product in products:
                            n_dup += 1
                        elif final_product in invalid:
                            n_invalid_records += 1
                            continue
                        elif problem := uncap_problem or _smiles_problem(final_product):
                            invalid.add(final_product)
                            n_invalid_records += 1
                            logger.warning(
                                "%s: dropped invalid product %s from %s + %s (%s): %s",
                                label,
                                final_product,
                                orig_a,
                                orig_b,
                                result.reaction_name,
                                problem,
                            )
                            continue
                        else:
                            products[final_product] = name
                        reacted_a.add(result.reactant_a)
                        reacted_b.add(result.reactant_b)
                        records.append(
                            ProductRecord(
                                name=name,
                                reactant_a=orig_a,
                                reactant_a_name=a_name,
                                reactant_b=orig_b,
                                reactant_b_name=b_name,
                                reaction_name=result.reaction_name,
                                product=final_product,
                            )
                        )
                bar.set_postfix(products=len(products), refresh=False)
                bar.update(len(chunk))

        logger.info(
            "%s: %d hits -> %d unique products, %d records (%d duplicate routes kept; "
            "unique() keeps one record per product)",
            label,
            n_hits,
            len(products),
            len(records),
            n_dup,
        )
        if invalid:
            logger.warning(
                "%s: %d invalid products (%d records) dropped; RDKit cannot parse them",
                label,
                len(invalid),
                n_invalid_records,
            )
        _log_unreacted(
            label, library_a, library_b, reacted_a, reacted_b, cap_map_a, cap_map_b, report
        )
        return self._next(label, products, tuple(records), keys)

    def _compute_keys(
        self,
        smiles: list[str],
        needed: Keys,
        *,
        stored: Mapping[str, Keys],
        n_cores: int,
        progress: bool,
        label: str,
    ) -> _KeyCache:
        """The key cache, extended so every molecule of *smiles* is checked for *needed*.

        A molecule is only checked for the categories it has not been checked
        for yet.  Molecules in *stored* (all-rule keys of a
        :class:`BBLibrary`) take those keys instead.  The log says when the
        stage starts and a progress bar shows the molecules done.
        """
        cache = self._keys
        new: _KeyCache | None = None
        groups: dict[Keys, list[str]] = {}  # categories still to check -> molecules
        n_unique = n_stored = 0
        for s in dict.fromkeys(smiles):
            n_unique += 1
            checked = cache.get(s, _UNCHECKED)[1]
            if needed <= checked:
                continue
            if s in stored:
                if new is None:
                    new = dict(cache)
                new[s] = (stored[s], all_categories())
                n_stored += 1
                continue
            groups.setdefault(needed - checked, []).append(s)
        if n_stored:
            logger.info("%s: keys of %d molecules taken from the BBLibrary", label, n_stored)
        n_missing = sum(len(g) for g in groups.values())
        if not n_missing:
            logger.info("%s: keys of all %d molecules available", label, n_unique)
            return cache if new is None else new
        logger.info(
            "%s: computing keys for %d molecules (%d available; %d of %d key rules, n_cores=%d)",
            label,
            n_missing,
            n_unique - n_missing,
            len(needed),
            len(all_categories()),
            n_cores,
        )
        new = dict(cache) if new is None else new
        shared: dict[Keys, Keys] = {}  # one frozenset object per distinct checked set
        start = time.perf_counter()
        for todo, group in groups.items():
            found = compute_keys(
                group, todo, n_cores=n_cores, progress=progress, desc=f"keys {label}"
            )
            for s, k in zip(group, found, strict=True):
                old_keys, old_checked = cache.get(s, _UNCHECKED)
                checked = old_checked | todo
                new[s] = (old_keys | k, shared.setdefault(checked, checked))
        logger.info(
            "%s: computed keys for %d molecules in %.1f s",
            label,
            n_missing,
            time.perf_counter() - start,
        )
        return new

    def pipe(
        self,
        step: Callable[[dict[str, str]], Mapping[str, str]],
        name: str | None = None,
    ) -> ReactionPipeline:
        """Apply a custom function to the library.

        Parameters
        ----------
        step : callable
            ``step(library) -> Mapping[str, str]``.  It receives a copy of the
            library, so modifying the argument does not affect this pipeline.
        name : str, optional
            Label recorded in :attr:`history`; defaults to ``step.__name__``.

        Records whose final structure is not in the returned mapping are dropped.
        """
        label = name or getattr(step, "__name__", "pipe")
        try:
            result = step(dict(self._library))
        except Exception as exc:  # re-raised with the step name and library size
            raise RuntimeError(
                f"pipe step {label!r} failed on a library of {len(self._library)} molecules: "
                f"{_exc_text(exc)}"
            ) from exc
        if not isinstance(result, Mapping):
            raise TypeError(
                f"pipe step {label!r} must return a Mapping[str, str], got {type(result).__name__}"
            )
        return self._next(label, dict(result))

    # ------------------------------------------------------------------ #
    # output (return self, so they can sit anywhere in the chain)
    # ------------------------------------------------------------------ #
    def write_csv(
        self,
        path: str | Path,
    ) -> ReactionPipeline:
        """Write one row per product record (or per molecule) to a CSV file.

        When :meth:`property` has been called (the property cache is
        non-empty), columns are :data:`CSV_COLUMNS` (base columns plus
        :data:`PROPERTY_COLUMNS`).  Otherwise the property columns are
        omitted.  After a :meth:`react` step there is one row per
        :class:`ProductRecord`.  Before any reaction there is one row per
        library molecule, with the SMILES in ``product`` and the
        reactant/reaction columns empty.  :meth:`write_sdf` writes the same
        records and values as an SDF file.

        Parameters
        ----------
        path : str or Path
            Output file.  Prefer an absolute path; parent folders are created
            and an existing file is overwritten.

        Returns
        -------
        ReactionPipeline
            ``self``, unchanged.
        """
        out = _prepare_output(path)
        has_properties = bool(self._properties)
        columns = CSV_COLUMNS if has_properties else CSV_COLUMNS[:_FIRST_PROPERTY]
        n_rows = n_prop_failed = 0
        with out.open("w", newline="", encoding="utf-8") as fh:
            writer = csv.writer(fh)
            writer.writerow(columns)
            for _record, values in self._output_rows():
                writer.writerow(values)
                n_rows += 1
                n_prop_failed += has_properties and values[_FIRST_PROPERTY] == ""
        if n_prop_failed:
            logger.warning("write_csv: properties missing for %d of %d rows", n_prop_failed, n_rows)
        logger.info("write_csv: %d rows -> %s", n_rows, out)
        return self

    def write_sdf(
        self,
        path: str | Path,
        *,
        n_cores: int | None = None,
        progress: bool | None = None,
    ) -> ReactionPipeline:
        """Write one SDF record per product record (or per molecule).

        The records are the same as the rows of :meth:`write_csv`.  Each
        molecule is the final (deprotected) structure with 2D coordinates
        (the layout ``Chem.SDWriter`` gives), its title line is the compound
        name, and it carries every column as an SD property, in that order
        and with the same values as the CSV file (empty columns are written
        as empty properties).  The file is byte-identical to writing the
        records with ``Chem.SDWriter``.

        When :meth:`property` has been called (the property cache is
        non-empty), :data:`PROPERTY_COLUMNS` are included as SD properties.
        Otherwise they are omitted.

        The molblock of each final structure is computed once (in a process
        pool when ``n_cores > 1``) and cached for this pipeline and every
        pipeline derived from the same start, so writing again, also after
        :meth:`filter`, :meth:`unique` or another step, only computes
        structures not seen before.  The cache holds about 1-3 kB per
        structure.

        Parameters
        ----------
        path : str or Path
            Output file.  Prefer an absolute path; parent folders are created
            and an existing file is overwritten.
        n_cores, progress : optional
            Worker processes and progress bars for the molblock computation and
            molblocks; defaults as in :meth:`write_csv`.

        Returns
        -------
        ReactionPipeline
            ``self``, unchanged.

        Notes
        -----
        A final SMILES that RDKit cannot parse is still written, as an empty
        molecule with all its properties, so the SDF and CSV files always
        have the same records; such records are counted in a warning.
        """
        out = _prepare_output(path)
        has_properties = bool(self._properties)
        columns = CSV_COLUMNS if has_properties else CSV_COLUMNS[:_FIRST_PROPERTY]
        n_rows = n_prop_failed = n_bad_mol = 0
        structures = (
            list(dict.fromkeys(r.final for r in self._records))
            if self._records
            else list(self._library)
        )
        blocks = self._molblocks
        missing = [s for s in structures if s not in blocks]
        desc = "write_sdf molblocks"
        if missing:
            logger.info(
                "%s: computing %d structures (%d cached)",
                desc,
                len(missing),
                len(structures) - len(missing),
            )
            blocks.update(
                _molblocks_of(
                    missing,
                    n_cores=self._n_cores if n_cores is None else n_cores,
                    progress=self._progress if progress is None else progress,
                    desc=desc,
                    mols=self._mols,
                )
            )
        else:
            logger.info("%s: all %d structures cached", desc, len(structures))
        # The text Chem.SDWriter writes: title line, molblock, then every column as
        # ">  <column>  (record number) " with its value, and "$$$$".
        with out.open("w", encoding="utf-8", newline="\n") as fh:
            for r, values in self._output_rows():
                n_rows += 1
                block = blocks[r.final]
                if block is None:
                    n_bad_mol += 1
                    block = _EMPTY_MOLBLOCK
                fh.write(f"{r.name}\n{block}")
                fh.writelines(
                    f">  <{column}>  ({n_rows}) \n{value}\n\n"
                    for column, value in zip(columns, values, strict=True)
                )
                fh.write("$$$$\n")
                n_prop_failed += has_properties and values[_FIRST_PROPERTY] == ""
        if n_bad_mol:
            logger.warning(
                "write_sdf: %d of %d records have an unparseable structure "
                "(written as empty molecules)",
                n_bad_mol,
                n_rows,
            )
        if n_prop_failed:
            logger.warning(
                "write_sdf: properties missing for %d of %d records", n_prop_failed, n_rows
            )
        logger.info("write_sdf: %d records -> %s", n_rows, out)
        return self

    def write_html(self, filename: str | Path, *, limit: int | None = 50) -> ReactionPipeline:
        """Write the first *limit* rows of :meth:`write_csv` as one self-contained HTML file.

        The table has the same columns and values as the CSV file.  The
        SMILES columns (``reactant_a``, ``reactant_b``, ``product`` and
        ``deprotected``) also show the structure as an inline SVG drawing
        above the SMILES.  Each distinct structure is drawn once, as an SVG
        ``<symbol>`` at the top of the file, and every cell that shows it
        refers to it with ``<use>``, so building blocks that occur in many
        rows do not make the file larger.  The file needs no images,
        scripts or network access.

        Parameters
        ----------
        filename : str or Path
            Output file.  Prefer an absolute path; parent folders are created
            and an existing file is overwritten.
        limit : int or None, default 50
            Write at most this many rows, from the start of the output.
            ``None`` writes all rows.  When rows are left out, an INFO log
            message and a note in the file say how many.

        Returns
        -------
        ReactionPipeline
            ``self``, unchanged.

        Raises
        ------
        TypeError, ValueError
            If *limit* is not ``None`` or a non-negative ``int``.

        Notes
        -----
        A structure RDKit cannot parse or draw is shown as its SMILES with a
        "no depiction" note; such structures are counted in a warning.
        """
        rows, n_total = self._limited_rows(limit, "write_html")
        out = _prepare_output(filename)
        columns = CSV_COLUMNS if self._properties else CSV_COLUMNS[:_FIRST_PROPERTY]
        structure_idx = {columns.index(c) for c in _STRUCTURE_COLUMNS}
        symbol_ids: dict[str, str | None] = {}  # smiles -> symbol id, None if not drawn
        symbols: list[str] = []
        body: list[str] = []
        n_prop_failed = 0
        w, h = _DEPICTION_WIDTH, _DEPICTION_HEIGHT
        for _record, values in rows:
            cells: list[str] = []
            for i, value in enumerate(values):
                text = html.escape(str(value))
                if i not in structure_idx or value == "":
                    cells.append(f"<td>{text}</td>")
                    continue
                smiles = str(value)
                if smiles not in symbol_ids:
                    inner, problem = _svg_body(smiles, self._mols)
                    if problem:
                        logger.warning("write_html: %s", problem)
                        symbol_ids[smiles] = None
                    else:
                        sid = f"m{len(symbols)}"
                        symbols.append(f'<symbol id="{sid}" viewBox="0 0 {w} {h}">{inner}</symbol>')
                        symbol_ids[smiles] = sid
                ref = symbol_ids[smiles]
                picture = (
                    f'<svg class="mol" viewBox="0 0 {w} {h}" role="img" aria-label="{text}">'
                    f'<use href="#{ref}"/></svg>'
                    if ref
                    else '<p class="err">no depiction</p>'
                )
                cells.append(f'<td class="s">{picture}<p class="smi">{text}</p></td>')
            n_prop_failed += bool(self._properties) and values[_FIRST_PROPERTY] == ""
            body.append(f"<tr>{''.join(cells)}</tr>")
        n_failed = sum(sid is None for sid in symbol_ids.values())
        steps = " -> ".join(self._history) or "start"
        note = f"{len(rows)} of {n_total} rows" + (
            f" (limit={limit}; {n_total - len(rows)} rows not written)"
            if len(rows) < n_total
            else ""
        )
        header = "".join(f"<th>{html.escape(c)}</th>" for c in columns)
        style = (
            "body{font-family:system-ui,sans-serif;font-size:13px;margin:16px}"
            "table{border-collapse:collapse}"
            "th,td{border:1px solid #ccc;padding:4px;vertical-align:top}"
            "th{background:#f2f2f2;position:sticky;top:0}"
            f"td.s{{width:{w}px}}"
            f"svg.mol{{display:block;width:{w}px;height:{h}px}}"
            "p{margin:0}"
            "p.smi{font-family:monospace;font-size:11px;word-break:break-all}"
            "p.err{color:#b00;font-style:italic}"
        )
        with out.open("w", encoding="utf-8", newline="\n") as fh:
            fh.write(
                '<!DOCTYPE html>\n<html lang="en">\n<head>\n<meta charset="utf-8">\n'
                f"<title>{html.escape(out.stem)}</title>\n<style>{style}</style>\n</head>\n<body>\n"
                f"<h1>{html.escape(out.stem)}</h1>\n"
                f"<p>{html.escape(note)}. Steps: {html.escape(steps)}</p>\n"
                '<svg xmlns="http://www.w3.org/2000/svg" style="display:none">\n'
            )
            fh.writelines(f"{s}\n" for s in symbols)
            fh.write(f"</svg>\n<table>\n<thead><tr>{header}</tr></thead>\n<tbody>\n")
            fh.writelines(f"{row}\n" for row in body)
            fh.write("</tbody>\n</table>\n</body>\n</html>\n")
        if n_failed:
            logger.warning(
                "write_html: %d of %d structures could not be drawn (shown as SMILES only)",
                n_failed,
                len(symbol_ids),
            )
        if n_prop_failed:
            logger.warning(
                "write_html: properties missing for %d of %d rows", n_prop_failed, len(rows)
            )
        logger.info("write_html: %d rows, %d structures -> %s", len(rows), len(symbol_ids), out)
        return self

    def write_pdf(self, filename: str | Path, *, limit: int | None = 50) -> ReactionPipeline:
        """Write the first *limit* rows of :meth:`write_csv` as a PDF file with structures.

        Each row is one block on a landscape A4 page: the compound name, the
        structures of ``reactant_a``, ``reactant_b``, ``product`` and
        ``deprotected`` with their SMILES, and a table of the other columns
        (reactant names, reaction name and, after :meth:`property`, the
        :data:`PROPERTY_COLUMNS`).  So the PDF holds the same values as the
        CSV file.  Each distinct structure is rendered once; the PDF stores
        it once however many rows show it.

        Requires ``reportlab`` (``pip install "rxnpipeline[pdf]"``).

        Parameters
        ----------
        filename : str or Path
            Output file.  Prefer an absolute path; parent folders are created
            and an existing file is overwritten.
        limit : int or None, default 50
            Write at most this many rows, from the start of the output.
            ``None`` writes all rows.  When rows are left out, an INFO log
            message and a note on the first page say how many.

        Returns
        -------
        ReactionPipeline
            ``self``, unchanged.

        Raises
        ------
        ImportError
            If ``reportlab`` is not installed.
        TypeError, ValueError
            If *limit* is not ``None`` or a non-negative ``int``.

        Notes
        -----
        A structure RDKit cannot parse or draw is shown as its SMILES with a
        "no depiction" note; such structures are counted in a warning.
        """
        rows, n_total = self._limited_rows(limit, "write_pdf")
        try:
            from reportlab.lib import colors
            from reportlab.lib.pagesizes import A4, landscape
            from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
            from reportlab.lib.units import mm
            from reportlab.platypus import (
                Image,
                KeepTogether,
                Paragraph,
                SimpleDocTemplate,
                Spacer,
                Table,
                TableStyle,
            )
        except ImportError as exc:
            raise ImportError(
                'write_pdf() requires reportlab: pip install "rxnpipeline[pdf]"'
            ) from exc
        out = _prepare_output(filename)
        columns = CSV_COLUMNS if self._properties else CSV_COLUMNS[:_FIRST_PROPERTY]
        structure_idx = [columns.index(c) for c in _STRUCTURE_COLUMNS]
        other_idx = [i for i, c in enumerate(columns) if c != "name" and i not in structure_idx]

        styles = getSampleStyleSheet()
        small = ParagraphStyle("small", parent=styles["BodyText"], fontSize=7, leading=8.5)
        smiles_style = ParagraphStyle(
            "smiles", parent=small, fontName="Courier", wordWrap="CJK", alignment=1
        )
        head_style = ParagraphStyle("head", parent=small, fontName="Helvetica-Bold")
        err_style = ParagraphStyle("err", parent=small, textColor=colors.firebrick, alignment=1)
        grid = TableStyle(
            [
                ("GRID", (0, 0), (-1, -1), 0.4, colors.lightgrey),
                ("BACKGROUND", (0, 0), (-1, 0), colors.whitesmoke),
                ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
                ("ALIGN", (0, 0), (-1, -1), "CENTER"),
                ("TOPPADDING", (0, 0), (-1, -1), 2),
                ("BOTTOMPADDING", (0, 0), (-1, -1), 2),
            ]
        )

        def esc(value: object) -> str:
            return html.escape(str(value), quote=False)

        page_w, _page_h = landscape(A4)
        margin = 12 * mm
        frame_w = page_w - 2 * margin
        img_w = frame_w / len(structure_idx) - 8
        img_h = img_w * _DEPICTION_HEIGHT / _DEPICTION_WIDTH
        pngs: dict[str, bytes | None] = {}  # smiles -> PNG, None if not drawn
        n_prop_failed = 0
        steps = " -> ".join(self._history) or "start"
        note = f"{len(rows)} of {n_total} rows" + (
            f" (limit={limit}; {n_total - len(rows)} rows not written)"
            if len(rows) < n_total
            else ""
        )
        story: list[object] = [
            Paragraph(esc(out.stem), styles["Title"]),
            Paragraph(f"{esc(note)}. Steps: {esc(steps)}", styles["BodyText"]),
            Spacer(1, 4 * mm),
        ]
        for n, (_record, values) in enumerate(rows, start=1):
            pictures: list[object] = []
            smiles_cells: list[object] = []
            for i in structure_idx:
                smiles = str(values[i])
                smiles_cells.append(Paragraph(esc(smiles), smiles_style))
                if not smiles:
                    pictures.append("")
                    continue
                if smiles not in pngs:
                    png, problem = _png(smiles, self._mols)
                    if problem:
                        logger.warning("write_pdf: %s", problem)
                    pngs[smiles] = png
                png = pngs[smiles]
                pictures.append(
                    Image(io.BytesIO(png), width=img_w, height=img_h)
                    if png is not None
                    else Paragraph("no depiction", err_style)
                )
            structures = Table(
                [
                    [Paragraph(esc(columns[i]), head_style) for i in structure_idx],
                    pictures,
                    smiles_cells,
                ],
                colWidths=[frame_w / len(structure_idx)] * len(structure_idx),
                style=grid,
            )
            details = Table(
                [
                    [Paragraph(esc(columns[i]), head_style) for i in other_idx],
                    [Paragraph(esc(values[i]), small) for i in other_idx],
                ],
                colWidths=[frame_w / len(other_idx)] * len(other_idx),
                style=grid,
            )
            story.append(
                KeepTogether(
                    [
                        Paragraph(f"{n}. {esc(values[0])}", styles["Heading4"]),
                        structures,
                        details,
                        Spacer(1, 5 * mm),
                    ]
                )
            )
            n_prop_failed += bool(self._properties) and values[_FIRST_PROPERTY] == ""
        if not rows:
            story.append(Paragraph("No rows.", styles["BodyText"]))

        def page_number(canvas: Any, doc: Any) -> None:
            canvas.setFont("Helvetica", 7)
            canvas.drawRightString(page_w - margin, margin / 2, f"{out.name}  page {doc.page}")

        doc = SimpleDocTemplate(
            str(out),
            pagesize=landscape(A4),
            leftMargin=margin,
            rightMargin=margin,
            topMargin=margin,
            bottomMargin=margin,
            title=out.stem,
            author="rxnpipeline",
        )
        doc.build(story, onFirstPage=page_number, onLaterPages=page_number)
        n_failed = sum(png is None for png in pngs.values())
        if n_failed:
            logger.warning(
                "write_pdf: %d of %d structures could not be drawn (shown as SMILES only)",
                n_failed,
                len(pngs),
            )
        if n_prop_failed:
            logger.warning(
                "write_pdf: properties missing for %d of %d rows", n_prop_failed, len(rows)
            )
        logger.info("write_pdf: %d rows, %d structures -> %s", len(rows), len(pngs), out)
        return self

    def _limited_rows(
        self, limit: int | None, caller: str
    ) -> tuple[list[tuple[ProductRecord, PropertyValues]], int]:
        """The first *limit* rows of :meth:`_output_rows` (all if ``None``) and the row total.

        Raises ``TypeError``/``ValueError`` for a bad *limit* and logs how many
        rows are left out when the limit cuts the output.
        """
        if limit is not None:
            if isinstance(limit, bool) or not isinstance(limit, int):
                raise TypeError(f"{caller}: limit must be an int or None, got {limit!r}")
            if limit < 0:
                raise ValueError(f"{caller}: limit must be >= 0, got {limit}")
        n_total = len(self._records) if self._records else len(self._library)
        rows = list(itertools.islice(self._output_rows(), limit))
        if len(rows) < n_total:
            logger.info(
                "%s: limit=%s, writing the first %d of %d rows (%d not written)",
                caller,
                limit,
                len(rows),
                n_total,
                n_total - len(rows),
            )
        return rows, n_total

    def _output_rows(self) -> Iterator[tuple[ProductRecord, PropertyValues]]:
        """Yield ``(record, values)`` for each row.

        After a :meth:`react` step there is one row per :class:`ProductRecord`;
        before any reaction, one row per library molecule.  When the property
        cache is non-empty (populated by :meth:`property`), the values list
        contains the base columns followed by :data:`PROPERTY_COLUMNS`;
        otherwise only the base columns are included.
        """
        rows: tuple[ProductRecord, ...] | list[ProductRecord] = self._records or [
            ProductRecord(name, "", "", "", "", "", smi) for smi, name in self._library.items()
        ]
        has_properties = bool(self._properties)
        blank: PropertyValues = [""] * len(PROPERTY_COLUMNS)
        for r in rows:
            base: PropertyValues = [
                r.name,
                r.reactant_a,
                r.reactant_a_name,
                r.reactant_b,
                r.reactant_b_name,
                r.reaction_name,
                r.product,
                r.deprotected,
            ]
            if has_properties:
                base.extend(self._properties.get(r.final, blank))
            yield (r, base)

    def write_smi(
        self, path: str | Path, *, delimiter: str = " ", header: bool = False
    ) -> ReactionPipeline:
        """Write the library as a SMILES file, one ``SMILES<delimiter>name`` per line.

        The library holds the unique final structures (deprotected, if
        :meth:`deprotect` was run).  Read the file back with
        :meth:`BBLibrary.append_smiles` (same ``delimiter`` and ``header``) or
        ``rdkit.Chem.SmilesMolSupplier(path, delimiter=delimiter, titleLine=header)``.

        Parameters
        ----------
        path : str or Path
            Output file.  Prefer an absolute path; parent folders are created
            and an existing file is overwritten.
        delimiter : str
            Column separator, a space by default.  Names that contain the
            delimiter are written unchanged and counted in a warning, because
            readers will split them.
        header : bool
            Write a ``SMILES<delimiter>Name`` title line first.

        Returns
        -------
        ReactionPipeline
            ``self``, unchanged.
        """
        if not delimiter or "\n" in delimiter:
            raise ValueError(f"Invalid delimiter: {delimiter!r}")
        out = _prepare_output(path)
        n_ambiguous = 0
        with out.open("w", encoding="utf-8", newline="\n") as fh:
            if header:
                fh.write(f"SMILES{delimiter}Name\n")
            for smi, name in self._library.items():
                if delimiter in name or (delimiter.isspace() and any(c.isspace() for c in name)):
                    n_ambiguous += 1
                fh.write(f"{smi}{delimiter}{name}\n")
        if n_ambiguous:
            logger.warning("write_smi: %d names contain the delimiter or whitespace", n_ambiguous)
        logger.info("write_smi: %d molecules -> %s", len(self._library), out)
        return self

    # ------------------------------------------------------------------ #
    # accessors
    # ------------------------------------------------------------------ #
    def to_dict(self) -> dict[str, str]:
        """Return the current library as a new ``{smiles: name}`` dict.

        The dict is a copy: changing it does not affect the pipeline.
        """
        return dict(self._library)

    @property
    def records(self) -> tuple[ProductRecord, ...]:
        """Product records of the last :meth:`react` step (empty before any reaction)."""
        return self._records

    @property
    def history(self) -> list[str]:
        """Labels of the steps applied so far, in order."""
        return list(self._history)

    def property(
        self,
        *,
        n_cores: int | None = None,
        progress: bool | None = None,
    ) -> ReactionPipeline:
        """Compute and cache :data:`PROPERTY_COLUMNS` for every current structure.

        Values are stored in a cache shared with every pipeline derived from
        the same start, so a later :meth:`write_csv` or :meth:`write_sdf`
        will include the property columns automatically.  Call this method
        before those write methods to include molecular properties in the
        output; without it, those methods omit the property columns.

        Parameters
        ----------
        n_cores : int, optional
            Worker processes for the computation.  Default: the pipeline's
            :attr:`n_cores`.
        progress : bool, optional
            Show a progress bar.  Default: the pipeline's :attr:`progress`.

        Returns
        -------
        ReactionPipeline
            ``self``, unchanged (properties are cached in place).
        """
        rows = self._records or [
            ProductRecord(name, "", "", "", "", "", smi) for smi, name in self._library.items()
        ]
        structures = list(dict.fromkeys(r.final for r in rows))
        missing = [s for s in structures if s not in self._properties]
        if missing:
            logger.info(
                "property: computing %d structures (%d cached)",
                len(missing),
                len(structures) - len(missing),
            )
            self._properties.update(
                _properties_of(
                    missing,
                    n_cores=self._n_cores if n_cores is None else n_cores,
                    progress=self._progress if progress is None else progress,
                    desc="property",
                    mols=self._mols,
                )
            )
        else:
            logger.info("property: all %d structures cached", len(structures))
        return self

    def get_mols(self) -> dict[str, Chem.Mol]:
        """Return a copy of the cached ``{smiles: Mol}`` dictionary."""
        return dict(self._mols)

    def write_polars(self) -> polars.DataFrame:
        """Return a Polars :class:`~polars.DataFrame` of the product records.

        Columns match :meth:`write_csv`: :data:`CSV_COLUMNS` when
        :meth:`property` has been called, the base columns otherwise.
        Requires ``polars`` (``pip install polars``).

        Returns
        -------
        polars.DataFrame
        """
        import polars as pl

        has_properties = bool(self._properties)
        columns = list(CSV_COLUMNS if has_properties else CSV_COLUMNS[:_FIRST_PROPERTY])
        rows = [values for _record, values in self._output_rows()]
        return pl.DataFrame(rows, schema=columns, orient="row")

    def __len__(self) -> int:
        return len(self._library)

    def __repr__(self) -> str:
        steps = " -> ".join(self._history) or "start"
        return f"{type(self).__name__}(n={len(self)}, records={len(self._records)}, steps={steps})"

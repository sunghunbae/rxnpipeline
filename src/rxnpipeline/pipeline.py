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
  provenance of every product, and writes the result to CSV, SDF or SMILES
  files.

Every pipeline step returns a **new** :class:`ReactionPipeline`; the receiver
and all inputs are never modified, so intermediate states can be reused.

Example
-------
::

    from rxnpipeline import BBLibrary, ReactionPipeline

    if __name__ == "__main__":  # required when n_cores > 1 (spawn/forkserver)
        amines = BBLibrary("/data/bb/amines.sdf", name_property="ID").clean("amines")

        result = (
            ReactionPipeline({"OC(=O)c1ccc(F)nc1": "core"})
            .react(amines, reaction_list=["amide_coupling"])
            .deprotect()
            .unique()  # one record per deprotected structure
            .react(amines, reaction_list=["snar_amine"], n_cores=8)
            .deprotect()
            .unique()
            .write_csv("/data/out/products.csv")
            .write_sdf("/data/out/products.sdf")
            .write_smi("/data/out/products.smi")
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

The module does not configure logging; call :func:`logging.basicConfig` in your
script or notebook to see the progress messages (logger ``rxnpipeline.pipeline``).
"""

from __future__ import annotations

import contextlib
import csv
import itertools
import logging
import warnings
from collections.abc import Callable, Iterable, Iterator, Mapping
from dataclasses import dataclass, replace
from pathlib import Path
from typing import Literal

from rdkit import Chem
from rdkit.Chem import QED, AllChem, Descriptors, rdMolDescriptors
from smartreact import KeyGenerator, ReactionEnumerator, ReactionResult, preprocess_smiles
from smartreact.cleaning import clean_smiles
from tqdm.auto import tqdm

from .catalog import available_reactions
from .custom import CustomReactionEnumerator
from .deprotection import deprotect_smiles, get_deprotections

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
PROPERTY_COLUMNS: tuple[str, ...] = ("mw", "heavy_atoms", "rotatable_bonds", "tpsa", "qed")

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


def compute_properties(smiles: str) -> list[float | int | str]:
    """Compute the :data:`PROPERTY_COLUMNS` descriptors for one SMILES.

    Parameters
    ----------
    smiles : str
        Molecule to describe.

    Returns
    -------
    list
        ``[MW, heavy atoms, rotatable bonds, TPSA, QED]``.  MW and TPSA are
        rounded to 2 decimals, QED to 3.  If the SMILES cannot be parsed or
        a descriptor fails, a warning is logged and a list of empty strings
        is returned so the caller can still write (and count) the row.
    """
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        logger.warning("Property calculation skipped (unparseable SMILES): %s", smiles)
        return [""] * len(PROPERTY_COLUMNS)
    try:
        return [
            round(Descriptors.MolWt(mol), 2),  # type: ignore[attr-defined]
            mol.GetNumHeavyAtoms(),
            rdMolDescriptors.CalcNumRotatableBonds(mol),
            round(rdMolDescriptors.CalcTPSA(mol), 2),
            round(QED.qed(mol), 3),
        ]
    except Exception as exc:  # RDKit descriptor errors are untyped; logged, never silent
        logger.warning("Property calculation failed for %s: %s", smiles, exc)
        return [""] * len(PROPERTY_COLUMNS)


def _prepare_output(path: str | Path) -> Path:
    """Resolve *path* to an absolute file path and create its parent folder.

    A relative path is resolved against the current working directory and a
    warning is logged, because that location is rarely the intended one.
    """
    p = Path(path).expanduser()
    if not p.is_absolute():
        logger.warning("Relative output path %r resolved against the working directory", str(path))
    p = p.resolve()
    if p.is_dir():
        raise IsADirectoryError(f"Output path is a directory, expected a file: {p}")
    p.parent.mkdir(parents=True, exist_ok=True)
    return p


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


def _build_library(
    entries: Iterable[tuple[str, Chem.Mol | None, str]],
    source: str,
    fallback_prefix: str,
) -> dict[str, str]:
    """Turn ``(location, mol_or_None, name)`` entries into ``{canonical_smiles: name}``.

    Unparseable or empty molecules are skipped with a warning, missing names
    are generated as ``"{fallback_prefix}_{n}"``, and duplicate SMILES keep
    the first name.  A summary with all counts is logged at INFO level.
    """
    library: dict[str, str] = {}
    auto_idx = n_failed = n_dup = 0
    for where, mol, raw_name in entries:
        smi = Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True) if mol is not None else ""
        if not smi:
            n_failed += 1
            logger.warning("Skipping %s in %s: no valid molecule", where, source)
            continue
        name = raw_name.strip()
        if not name:
            auto_idx += 1
            name = f"{fallback_prefix}_{auto_idx}"
        if smi in library:
            n_dup += 1
            logger.debug(
                "Duplicate SMILES %s: keeping '%s', discarding '%s'", smi, library[smi], name
            )
            continue
        library[smi] = name
    logger.info(
        "Loaded %d molecules from %s (%d failed, %d duplicates, %d auto-named)",
        len(library),
        source,
        n_failed,
        n_dup,
        auto_idx,
    )
    return library


class BBLibrary(Mapping[str, str]):
    """Read-only building-block library mapping ``canonical_smiles -> name``.

    Behaves like a ``dict`` (``len``, iteration, ``lib[smiles]``, ``in``) and
    can be passed directly to :class:`ReactionPipeline` or
    :meth:`ReactionPipeline.react`.

    The constructor reads an SDF file.  Use :meth:`from_smiles` for a SMILES
    (``.smi``) file and :meth:`from_dict` for an existing mapping.

    Parameters
    ----------
    sdf_path : str or Path
        SDF file to read.  Molecules that RDKit cannot parse are skipped,
        each with a warning, and counted in the INFO summary.
    name_property : str, default ``"_Name"``
        SDF property holding the building-block name.  ``"_Name"`` reads the
        title line of each SDF record.
    fallback_prefix : str, default ``"mol"``
        Prefix for generated names when the property is missing or empty:
        ``"{prefix}_1"``, ``"{prefix}_2"``, ...

    Notes
    -----
    SMILES are canonical and isomeric.  When two records give the same
    SMILES, the first name is kept and the duplicate is logged.
    """

    def __init__(
        self,
        sdf_path: str | Path,
        name_property: str = "_Name",
        fallback_prefix: str = "mol",
    ) -> None:
        path = Path(sdf_path).expanduser()
        if not path.is_file():
            raise FileNotFoundError(f"SDF file not found: {path}")
        supplier = Chem.SDMolSupplier(str(path), sanitize=True, removeHs=True)
        entries = (
            (
                f"record {i}",
                mol,
                mol.GetProp(name_property)
                if mol is not None and mol.HasProp(name_property)
                else "",
            )
            for i, mol in enumerate(supplier)
        )
        self._library = _build_library(
            entries, f"{path} (property={name_property!r})", fallback_prefix
        )

    @classmethod
    def from_smiles(
        cls,
        smi_path: str | Path,
        *,
        delimiter: str | None = None,
        smiles_column: int = 0,
        name_column: int | None = 1,
        header: bool = False,
        fallback_prefix: str = "mol",
    ) -> BBLibrary:
        """Read a SMILES (``.smi``) file, one molecule per line.

        Blank lines and lines starting with ``#`` are skipped.  Molecules
        that RDKit cannot parse, and lines without a SMILES column, are
        skipped, each with a warning, and counted in the INFO summary.  Files written by
        :meth:`ReactionPipeline.write_smi` can be read back with the same
        ``delimiter`` and ``header`` settings.

        Parameters
        ----------
        smi_path : str or Path
            SMILES file to read.
        delimiter : str, optional
            Column separator.  None (default) splits on any run of whitespace.
            In that mode, when the name column comes after the SMILES column,
            the name is the rest of the line, so names may contain spaces.
        smiles_column : int, default 0
            Zero-based index of the SMILES column.
        name_column : int or None, default 1
            Zero-based index of the name column.  None, a missing column, or an
            empty value gives a generated name.
        header : bool, default False
            The first non-blank, non-comment line is a title line to skip.
        fallback_prefix : str, default ``"mol"``
            Prefix for generated names: ``"{prefix}_1"``, ``"{prefix}_2"``, ...

        Returns
        -------
        BBLibrary
            ``{canonical_smiles: name}``; when two lines give the same
            molecule, the first name is kept.

        Raises
        ------
        FileNotFoundError
            If *smi_path* is not a file.
        ValueError
            If a column index is negative, both indices are the same, or
            *delimiter* is an empty string.
        """
        if smiles_column < 0 or (name_column is not None and name_column < 0):
            raise ValueError("Column indices must be >= 0")
        if name_column == smiles_column:
            raise ValueError("smiles_column and name_column must differ")
        if delimiter == "":
            raise ValueError("delimiter must be a non-empty string or None")
        path = Path(smi_path).expanduser()
        if not path.is_file():
            raise FileNotFoundError(f"SMILES file not found: {path}")
        n_cols = max(smiles_column, name_column if name_column is not None else 0)

        def _entries() -> Iterator[tuple[str, Chem.Mol | None, str]]:
            skip_header = header
            with path.open(encoding="utf-8") as fh:
                for lineno, raw in enumerate(fh, start=1):
                    line = raw.strip()
                    if not line or line.startswith("#"):
                        continue
                    if skip_header:
                        skip_header = False
                        continue
                    if delimiter is None:
                        parts = line.split(None, n_cols)
                    else:
                        parts = [p.strip() for p in line.split(delimiter)]
                    smi = parts[smiles_column] if smiles_column < len(parts) else ""
                    if delimiter is None and smi:
                        smi = smi.split()[0]  # SMILES column took the rest of the line
                    name = ""
                    if name_column is not None and name_column < len(parts):
                        name = parts[name_column]
                    mol = Chem.MolFromSmiles(smi) if smi else None
                    yield f"line {lineno}", mol, name

        return cls.from_dict(_build_library(_entries(), str(path), fallback_prefix))

    @classmethod
    def from_dict(cls, library: Mapping[str, str]) -> BBLibrary:
        """Build a library from an existing ``{smiles: name}`` mapping (copied as-is)."""
        obj = cls.__new__(cls)
        obj._library = dict(library)
        return obj

    def __getitem__(self, smiles: str) -> str:
        return self._library[smiles]

    def __iter__(self) -> Iterator[str]:
        return iter(self._library)

    def __len__(self) -> int:
        return len(self._library)

    def __repr__(self) -> str:
        return f"{type(self).__name__}(n={len(self)})"

    def get_smiles(self) -> list[str]:
        """Return the SMILES in insertion order."""
        return list(self._library)

    def get_names(self) -> list[str]:
        """Return the names, in the same order as :meth:`get_smiles`."""
        return list(self._library.values())

    def get_library(self) -> dict[str, str]:
        """Return a copy of the ``{smiles: name}`` dictionary."""
        return dict(self._library)

    def clean(self, label: str = "library") -> BBLibrary:
        """Return a new, cleaned library; this one is left unchanged.

        Each SMILES goes through :func:`~smartreact.clean_smiles` (salt
        stripping, normalization, neutralization).  Molecules that fail are
        dropped and counted; when several SMILES clean to the same structure,
        the first name is kept.

        Parameters
        ----------
        label : str
            Name used in log messages.
        """
        cleaned: dict[str, str] = {}
        n_failed = n_dup = 0
        for smi, name in self._library.items():
            c = clean_smiles(smi)
            if c is None:
                n_failed += 1
                logger.warning("Dropped unparseable %s '%s': %s", label, name, smi)
                continue
            if c in cleaned:
                n_dup += 1
                logger.debug(
                    "Duplicate after cleaning in %s: '%s' and '%s'", label, cleaned[c], name
                )
                continue
            cleaned[c] = name
        logger.info(
            "%s: %d -> %d unique after cleaning (%d failed, %d merged)",
            label,
            len(self._library),
            len(cleaned),
            n_failed,
            n_dup,
        )
        return type(self).from_dict(cleaned)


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
    :meth:`react` with ``n_cores > 1`` starts process pools.  Under the
    ``spawn``/``forkserver`` start methods, run it from a notebook or behind
    an ``if __name__ == "__main__":`` guard.
    """

    def __init__(self, library: Mapping[str, str]) -> None:
        if not isinstance(library, Mapping):
            raise TypeError(f"library must be a Mapping[str, str], got {type(library).__name__}")
        canonical: dict[str, str] = {}
        n_failed = n_dup = 0
        for smi, name in library.items():
            mol = Chem.MolFromSmiles(smi)
            if mol is None:
                n_failed += 1
                logger.warning("Dropped unparseable input '%s': %s", name, smi)
                continue
            can = Chem.MolToSmiles(mol)
            if can in canonical:
                n_dup += 1
                continue
            canonical[can] = str(name)
        if n_failed or n_dup:
            logger.warning(
                "Input library: %d unparseable, %d duplicate SMILES dropped", n_failed, n_dup
            )
        self._library: dict[str, str] = canonical
        self._records: tuple[ProductRecord, ...] = ()
        self._history: tuple[str, ...] = ()
        self._keys: dict[str, set[str]] = {}

    # ------------------------------------------------------------------ #
    # internals
    # ------------------------------------------------------------------ #
    def _next(
        self,
        step: str,
        library: dict[str, str],
        records: tuple[ProductRecord, ...] | None = None,
        keys: dict[str, set[str]] | None = None,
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
        kept = {s: n for s, n in self._library.items() if predicate(s, n)}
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

    def deprotect(self, deprotections: Iterable[object] | None = None) -> ReactionPipeline:
        """Remove protecting groups from every molecule and product record.

        Parameters
        ----------
        deprotections : iterable of ``rdDeprotect.DeprotectData``, optional
            Rules to apply.  None (default) uses
            :func:`~rxnpipeline.get_deprotections`: 22 of the 25 RDKit
            built-ins plus rxnpipeline's 13 custom rules.  The N-acetyl,
            N-benzoyl and N-para-methoxyphenyl (PMP) amine rules are left
            out because they would also undo bonds formed by :meth:`react`
            (amides of acetic/benzoic acid, products of p-anisidine); pass
            ``get_deprotections(include_n_acyl=True, include_pmp=True)`` to
            apply them.

        Notes
        -----
        Molecules that RDKit cannot process keep their original SMILES; they
        are counted and logged.  Molecules that become identical after
        deprotection are merged in the library (first name kept), while every
        record keeps its own row with the ``deprotected`` field filled in.
        Chain :meth:`unique` to keep one record per deprotected structure.
        """
        rules = get_deprotections() if deprotections is None else list(deprotections)
        cache: dict[str, str | None] = {}
        n_failed = 0

        def _final(smi: str) -> str:
            nonlocal n_failed
            if smi not in cache:
                out = deprotect_smiles(smi, deprotections=rules)  # type: ignore[arg-type]
                if out is None:
                    n_failed += 1
                    logger.warning("Deprotection failed, keeping original: %s", smi)
                cache[smi] = out
            return cache[smi] or smi

        library: dict[str, str] = {}
        n_changed = n_merged = 0
        for smi, name in self._library.items():
            out = _final(smi)
            n_changed += out != smi
            if out in library:
                n_merged += 1
                continue
            library[out] = name

        records = []
        for r in self._records:
            out = _final(r.final)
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
        n_cores: int = 1,
        parallel: bool | None = None,
        chunk_size: int = 1000,
        name_sep: str = "_",
        unique: bool = True,
        progress: bool = True,
        custom_reactions: Mapping[str, str] | None = None,
    ) -> ReactionPipeline:
        """Enumerate all ``current library x partner`` pairs.

        The products become the library of the returned pipeline (named
        ``f"{a_name}{name_sep}{b_name}"``) and a :class:`ProductRecord` is
        stored for each product.

        The same product SMILES often comes from more than one route: both
        orientations of a pair when the two libraries overlap (``A_B`` and
        ``B_A``), several reactions for one pair (e.g. ``B-H`` and
        ``snar_amine``), or several templates of one reaction.  With
        ``unique=True`` (default) only the first record of each product is
        kept and the number of dropped duplicates is logged.  The library
        always holds each product once, under the name of its first record.

        Parameters
        ----------
        partner : Mapping[str, str]
            ``{smiles: name}`` of the second reactant (e.g. a cleaned
            :class:`BBLibrary`).  SMILES are used as given, so they should
            be canonical.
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
        n_cores : int
            Worker processes for key generation and enumeration; ``0`` or
            ``-1`` uses all CPUs.  Default 1 (no process pool).
        parallel : bool, optional
            Use the process pool for enumeration.  Default: ``n_cores != 1``.
        chunk_size : int
            Pairs per enumeration chunk; bounds peak memory.
        name_sep : str
            Separator between the two reactant names in product names.
        unique : bool, default True
            Keep one record per unique product SMILES, the first one
            enumerated.  False keeps one record per route, so
            :meth:`write_csv` writes every reaction and pair that gives the
            product.
        progress : bool, default True
            Show a progress bar (``tqdm``; a widget in notebooks, text on
            stderr elsewhere) with the pairs done, the rate, the time left
            and the number of products so far.  It advances once per
            finished chunk of *chunk_size* pairs.  False shows nothing.
        custom_reactions : Mapping[str, str], optional
            Deprecated: pass :class:`Reaction` objects or a ``{name: smarts}``
            dict in *reaction_list* instead.  Still added to *reaction_list*.

        Notes
        -----
        Products are compared by the SMILES the enumerator returns, which
        are canonical.  Functional-group keys are computed once per unique
        SMILES and cached on the pipeline, so a partner library reused in
        later steps is not classified again.  Pairs are generated lazily.
        Custom reactions bypass the template index and are tried on every
        pair (see :class:`Reaction`).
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
        label = f"react({'; '.join(p for p in parts if p)})"
        library_a = self._library
        library_b = dict(partner)
        if parallel is None:
            parallel = n_cores != 1
        if not library_a or not library_b:
            logger.warning(
                "%s: empty input (%d x %d); no products", label, len(library_a), len(library_b)
            )
            return self._next(label, {}, ())

        keys = self._keys
        missing = [s for s in dict.fromkeys([*library_a, *library_b]) if s not in keys]
        if missing:
            keys = dict(keys)
            with KeyGenerator(n_cores=n_cores) as keygen:
                keys.update(preprocess_smiles(missing, keygen))
            logger.info(
                "Computed keys for %d new molecules (%d cached)", len(missing), len(self._keys)
            )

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
        if chunk_size < 1:
            raise ValueError(f"chunk_size must be >= 1, got {chunk_size}")
        pairs = ((a, b) for a in library_a for b in library_b)

        records: list[ProductRecord] = []
        products: dict[str, str] = {}
        n_hits = n_dup = 0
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
            # Chunks are cut here rather than inside the enumerator so the bar
            # advances only after a chunk's pairs are actually processed.
            while chunk := list(itertools.islice(pairs, chunk_size)):
                results: list[ReactionResult] = []
                if enumerator is not None:
                    results.extend(
                        enumerator.enumerate_pairs_lazy(
                            pairs=chunk,
                            parallel=parallel,
                            clean_smiles=False,
                            precomputed_keys=keys,
                            chunk_size=len(chunk),
                            sort_reactants=False,
                        )
                    )
                if custom_enumerator is not None:
                    results.extend(custom_enumerator.enumerate_pairs(chunk, parallel=parallel))
                    if enumerator is not None:
                        order = {pair: i for i, pair in enumerate(chunk)}
                        # stable sort: bundled results stay ahead of custom ones
                        results.sort(key=lambda r: order[(r.reactant_a, r.reactant_b)])
                for result in results:
                    n_hits += 1
                    a_name = library_a[result.reactant_a]
                    b_name = library_b[result.reactant_b]
                    name = f"{a_name}{name_sep}{b_name}"
                    for product in result.products:
                        if product in products:
                            n_dup += 1
                            if unique:
                                continue
                        else:
                            products[product] = name
                        records.append(
                            ProductRecord(
                                name=name,
                                reactant_a=result.reactant_a,
                                reactant_a_name=a_name,
                                reactant_b=result.reactant_b,
                                reactant_b_name=b_name,
                                reaction_name=result.reaction_name,
                                product=product,
                            )
                        )
                bar.set_postfix(products=len(products), refresh=False)
                bar.update(len(chunk))

        logger.info(
            "%s: %d hits -> %d unique products, %d duplicate routes %s, %d records",
            label,
            n_hits,
            len(products),
            n_dup,
            "dropped" if unique else "kept",
            len(records),
        )
        return self._next(label, products, tuple(records), keys)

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
        result = step(dict(self._library))
        if not isinstance(result, Mapping):
            raise TypeError(
                f"pipe step {label!r} must return a Mapping[str, str], got {type(result).__name__}"
            )
        return self._next(label, dict(result))

    # ------------------------------------------------------------------ #
    # output (return self, so they can sit anywhere in the chain)
    # ------------------------------------------------------------------ #
    def write_csv(self, path: str | Path, *, properties: bool = True) -> ReactionPipeline:
        """Write one row per product record (or per molecule) to a CSV file.

        Columns are :data:`CSV_COLUMNS`.  After a :meth:`react` step there is
        one row per :class:`ProductRecord`.  Before any reaction there is one
        row per library molecule, with the SMILES in ``product`` and the
        reactant/reaction columns empty.  :meth:`write_sdf` writes the same
        records and values as an SDF file.

        Parameters
        ----------
        path : str or Path
            Output file.  Prefer an absolute path; parent folders are created
            and an existing file is overwritten.
        properties : bool
            Compute :data:`PROPERTY_COLUMNS` on the final (deprotected)
            structure.  If False those columns are left empty.

        Returns
        -------
        ReactionPipeline
            ``self``, unchanged.
        """
        out = _prepare_output(path)
        n_rows = n_prop_failed = 0
        with out.open("w", newline="", encoding="utf-8") as fh:
            writer = csv.writer(fh)
            writer.writerow(CSV_COLUMNS)
            for _record, values in self._output_rows(properties):
                writer.writerow(values)
                n_rows += 1
                n_prop_failed += properties and values[_FIRST_PROPERTY] == ""
        if n_prop_failed:
            logger.warning("write_csv: properties missing for %d of %d rows", n_prop_failed, n_rows)
        logger.info("write_csv: %d rows -> %s", n_rows, out)
        return self

    def write_sdf(self, path: str | Path, *, properties: bool = True) -> ReactionPipeline:
        """Write one SDF record per product record (or per molecule).

        The records are the same as the rows of :meth:`write_csv`.  Each
        molecule is the final (deprotected) structure with 2D coordinates
        (computed by RDKit's SDF writer), its title line is the compound
        name, and it carries every column of :data:`CSV_COLUMNS` as an SD
        property, in that order and with the same values as the CSV file
        (empty columns are written as empty properties).

        Parameters
        ----------
        path : str or Path
            Output file.  Prefer an absolute path; parent folders are created
            and an existing file is overwritten.
        properties : bool
            Compute :data:`PROPERTY_COLUMNS` on the final (deprotected)
            structure.  If False those properties are left empty.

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
        n_rows = n_prop_failed = n_bad_mol = 0
        mol_cache: dict[str, Chem.Mol | None] = {}
        with Chem.SDWriter(str(out)) as writer:
            writer.SetProps(list(CSV_COLUMNS))  # only these SD properties, in this order
            for r, values in self._output_rows(properties):
                if r.final not in mol_cache:
                    mol_cache[r.final] = Chem.MolFromSmiles(r.final)
                cached = mol_cache[r.final]
                if cached is None:
                    n_bad_mol += 1
                mol = Chem.Mol(cached) if cached is not None else Chem.Mol()
                mol.SetProp("_Name", r.name)
                for column, value in zip(CSV_COLUMNS, values, strict=True):
                    mol.SetProp(column, str(value))
                writer.write(mol)
                n_rows += 1
                n_prop_failed += properties and values[_FIRST_PROPERTY] == ""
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

    def _output_rows(
        self, properties: bool
    ) -> Iterator[tuple[ProductRecord, list[float | int | str]]]:
        """Yield ``(record, values)`` with *values* in :data:`CSV_COLUMNS` order.

        After a :meth:`react` step there is one row per :class:`ProductRecord`;
        before any reaction, one row per library molecule.  Properties are
        computed once per final structure.
        """
        rows: Iterable[ProductRecord] = self._records or [
            ProductRecord(name, "", "", "", "", "", smi) for smi, name in self._library.items()
        ]
        blank: list[float | int | str] = [""] * len(PROPERTY_COLUMNS)
        prop_cache: dict[str, list[float | int | str]] = {}
        for r in rows:
            props = blank
            if properties:
                if r.final not in prop_cache:
                    prop_cache[r.final] = compute_properties(r.final)
                props = prop_cache[r.final]
            yield (
                r,
                [
                    r.name,
                    r.reactant_a,
                    r.reactant_a_name,
                    r.reactant_b,
                    r.reactant_b_name,
                    r.reaction_name,
                    r.product,
                    r.deprotected,
                    *props,
                ],
            )

    def write_smi(
        self, path: str | Path, *, delimiter: str = " ", header: bool = False
    ) -> ReactionPipeline:
        """Write the library as a SMILES file, one ``SMILES<delimiter>name`` per line.

        The library holds the unique final structures (deprotected, if
        :meth:`deprotect` was run).  Read the file back with
        :meth:`BBLibrary.from_smiles` (same ``delimiter`` and ``header``) or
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

    def __len__(self) -> int:
        return len(self._library)

    def __repr__(self) -> str:
        steps = " -> ".join(self._history) or "start"
        return f"{type(self).__name__}(n={len(self)}, records={len(self._records)}, steps={steps})"

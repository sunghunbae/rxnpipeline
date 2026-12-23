# Copyright 2026 Sung-Hun Bae
# SPDX-License-Identifier: Apache-2.0
#
# Part of rxnpipeline, an add-on to smartreact (https://github.com/MolecularAI/smartreact).
# See NOTICE.
"""Building-block libraries: :class:`BBLibrary`, a ``{canonical_smiles: name}`` mapping.

A library starts empty, ``BBLibrary(n_cores=..., progress=...)``, and is filled
in a fluent chain with :meth:`BBLibrary.append_sdf` (each SDF file with its own
name property) and :meth:`BBLibrary.append_smiles`; libraries can also be
joined with :meth:`BBLibrary.combine` or ``+``.  Every molecule keeps the label
of the source it came from.  Reading SDF files, :meth:`BBLibrary.clean` and
:meth:`BBLibrary.compute_keys` use the library's ``n_cores`` and ``progress``
settings.  A processed library, optionally with the functional-group keys from
:meth:`BBLibrary.compute_keys`, is saved with :meth:`BBLibrary.save` and read
back with :meth:`BBLibrary.load`; :class:`~rxnpipeline.ReactionPipeline` then
uses the stored keys instead of computing them.
"""

from __future__ import annotations

import gzip
import io
import logging
import mmap
import re
from collections.abc import Iterable, Iterator, Mapping
from pathlib import Path
from typing import IO, TYPE_CHECKING

if TYPE_CHECKING:
    import polars

import rdkit
from rdkit import Chem
from smartreact.cleaning import clean_smiles
from tqdm.auto import tqdm

from ._keys import Keys, all_categories, compute_keys, rules_fingerprint
from ._utils import _exc_text, _map_in_order, _prepare_output, _resolve_n_cores

__all__ = ["BBLibrary"]

logger = logging.getLogger(__name__)

#: Maximum number of molecules per worker task (SDF reading and cleaning).
CHUNK_SIZE = 1000

# First line of a file written by BBLibrary.save, followed by " rdkit=<version> n=<count>".
_FORMAT_TAG = "# rxnpipeline-bblibrary v1"
_COLUMNS = "smiles\tname\tlabel"
# The same with a keys column (" keys=<rules fingerprint>" in the first line).
_FORMAT_TAG_KEYS = "# rxnpipeline-bblibrary v2"
_COLUMNS_KEYS = f"{_COLUMNS}\tkeys"
# Keys column: "" = keys not computed, _NO_KEYS = computed but none found.
_NO_KEYS = "-"
# Characters the saved format cannot hold in a SMILES, name or label.
_UNSTORABLE = "\t\r\n"

#: Label of molecules whose source has no label (e.g. :meth:`BBLibrary.from_dict`).
DEFAULT_LABEL = "library"

# An SDF record terminator: a line starting with $$$$ (rest of the line included).
_TERMINATOR = re.compile(rb"^\$\$\$\$[^\n]*(?:\n|\Z)", re.MULTILINE)

# (location for messages, canonical SMILES or "" if unparseable, raw name)
Entry = tuple[str, str, str]
# (location for messages, canonical SMILES or "" if unparseable, raw name, label)
LabelledEntry = tuple[str, str, str, str]
# (path, first byte, end byte, index of first record, number of records, name property)
SdfTask = tuple[str, int, int, int, int, str]


def _to_smiles(mol: Chem.Mol | None) -> str:
    """Canonical isomeric SMILES of *mol*, or ``""`` when *mol* is None."""
    return Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True) if mol is not None else ""


def _chunk_size(n_items: int, n_workers: int) -> int:
    """Items per task: at most :data:`CHUNK_SIZE`, and about 4 tasks per worker."""
    if n_workers <= 1:
        return CHUNK_SIZE
    return max(1, min(CHUNK_SIZE, -(-n_items // (4 * n_workers))))


def _open_text(path: Path, mode: str) -> IO[str]:
    """Open *path* as UTF-8 text (``"r"`` or ``"w"``); ``*.gz`` files are gzip-compressed.

    Written files use ``\\n`` line endings, and gzip files get a fixed
    timestamp, so saving the same library twice gives identical bytes.
    """
    if path.suffix == ".gz":
        if mode == "w":
            gz = gzip.GzipFile(path, "wb", mtime=0)
            return io.TextIOWrapper(gz, encoding="utf-8", newline="\n")
        return io.TextIOWrapper(gzip.GzipFile(path, "rb"), encoding="utf-8")
    return path.open(mode, encoding="utf-8", newline="\n" if mode == "w" else None)


def _sdf_record_spans(path: Path) -> list[tuple[int, int]]:
    """Byte ranges ``(start, end)`` of the records of an SDF file, in file order.

    A record ends with a line starting with ``$$$$``, as in RDKit.  A final
    record without that line is included when it has non-blank content.
    """
    spans: list[tuple[int, int]] = []
    if path.stat().st_size == 0:
        return spans
    start = 0
    with path.open("rb") as fh, mmap.mmap(fh.fileno(), 0, access=mmap.ACCESS_READ) as mm:
        for match in _TERMINATOR.finditer(mm):
            spans.append((start, match.end()))
            start = match.end()
        if mm[start:].strip():
            spans.append((start, len(mm)))
    return spans


def _parse_sdf_chunk(task: SdfTask) -> tuple[list[Entry], bool]:
    """Parse the records stored in one byte range of an SDF file (worker function).

    Returns the entries and whether the bytes were valid UTF-8 (if not,
    undecodable bytes are replaced and the caller logs a warning).
    """
    path, start, end, first, _, name_property = task
    with open(path, "rb") as fh:
        fh.seek(start)
        data = fh.read(end - start)
    try:
        text, utf8_ok = data.decode("utf-8"), True
    except UnicodeDecodeError:
        text, utf8_ok = data.decode("utf-8", errors="replace"), False
    supplier = Chem.SDMolSupplier()
    supplier.SetData(text, sanitize=True, removeHs=True)
    entries: list[Entry] = []
    for i, mol in enumerate(supplier):
        name = mol.GetProp(name_property) if mol is not None and mol.HasProp(name_property) else ""
        entries.append((f"record {first + i}", _to_smiles(mol), name))
    return entries, utf8_ok


def _read_sdf(
    tasks: list[SdfTask], n_workers: int, progress: bool, desc: str
) -> Iterator[tuple[int, list[Entry]]]:
    """``(task index, entries)`` of all *tasks*, in order, with a progress bar over molecules."""
    with tqdm(total=sum(t[4] for t in tasks), unit="mol", desc=desc, disable=not progress) as bar:
        results = _map_in_order(_parse_sdf_chunk, tasks, n_workers)
        for i, (task, (entries, utf8_ok)) in enumerate(zip(tasks, results, strict=True)):
            path, first, n = task[0], task[3], task[4]
            if len(entries) != n:
                raise RuntimeError(
                    f"Records {first}-{first + n - 1} of {path}: expected {n} molecules, "
                    f"RDKit returned {len(entries)}"
                )
            if not utf8_ok:
                logger.warning(
                    "Records %d-%d of %s are not valid UTF-8; undecodable bytes in names "
                    "were replaced with U+FFFD",
                    first,
                    first + n - 1,
                    path,
                )
            yield i, entries
            bar.update(n)


def _clean_one(smiles: str) -> tuple[str | None, str]:
    """``(cleaned SMILES or None, reason it failed or "")`` of one SMILES."""
    try:
        cleaned = clean_smiles(smiles)
    except Exception as exc:  # returned to the caller, which logs it with the SMILES
        return None, _exc_text(exc)
    if cleaned is None:
        return None, "unparseable"
    # Upstream cleaning (neutralise, strip salts, …) can produce SMILES that
    # RDKit cannot parse back, e.g. neutralising the cyclopentadienide anion
    # [c-]1cccc1 gives c1cccc1 which fails kekulisation.  Reject those.
    if Chem.MolFromSmiles(cleaned) is None:
        return None, "clean_smiles produced an unparseable result"
    return cleaned, ""


def _clean_chunk(smiles: list[str]) -> list[tuple[str | None, str]]:
    """:func:`_clean_one` of every SMILES in *smiles* (worker function)."""
    return [_clean_one(s) for s in smiles]


def _merge_entries(
    library: dict[str, str],
    labels: dict[str, str],
    entries: Iterable[LabelledEntry],
    source: str,
    fallback_prefix: str,
) -> None:
    """Add *entries* read from *source* to *library* and *labels* (fresh copies).

    Entries without a SMILES (unparseable or empty molecules) are skipped
    with a warning.  Missing names are generated as ``"{fallback_prefix}_{n}"``,
    skipping names already in use, so generated names stay unique across
    appends.  A SMILES already present keeps its first name and label.  One
    INFO summary is logged per label, and a warning when the new molecules
    add names shared by more than one molecule.
    """
    used = set(library.values())
    n_shared_before = len(library) - len(used)
    counts: dict[str, list[int]] = {}  # label -> loaded, failed, duplicates, auto-named
    auto_idx = 0
    for where, smi, raw_name, label in entries:
        count = counts.setdefault(label, [0, 0, 0, 0])
        if not smi:
            count[1] += 1
            logger.warning("Skipping %s in %s: no valid molecule", where, source)
            continue
        name = raw_name.strip()
        if not name:
            auto_idx += 1
            while f"{fallback_prefix}_{auto_idx}" in used:
                auto_idx += 1
            count[3] += 1
            name = f"{fallback_prefix}_{auto_idx}"
        if smi in library:
            count[2] += 1
            logger.debug(
                "Duplicate SMILES %s: keeping '%s', discarding '%s'", smi, library[smi], name
            )
            continue
        library[smi] = name
        labels[smi] = label
        used.add(name)
        count[0] += 1
    if not counts:
        logger.info("Loaded 0 molecules from %s", source)
    for label, (n, n_failed, n_dup, n_auto) in counts.items():
        logger.info(
            "Loaded %d molecules from %s as %r (%d failed, %d duplicates, %d auto-named)",
            n,
            source,
            label,
            n_failed,
            n_dup,
            n_auto,
        )
    n_new_shared = len(library) - len(used) - n_shared_before
    if n_new_shared:
        logger.warning(
            "%d molecules from %s share a name with another molecule of the library; "
            "use a different fallback_prefix or name property to tell them apart",
            n_new_shared,
            source,
        )


def _default_label(path: Path) -> str:
    """File name without ``.gz`` and its last extension: ``amines.smi.gz`` -> ``amines``."""
    return Path(path.name.removesuffix(".gz")).stem


def _check_label(label: object) -> str:
    """Return *label* if it is a non-empty string without tabs or line breaks.

    Otherwise raise ValueError: :meth:`BBLibrary.save` cannot store tabs or
    line breaks, so they are refused when a label is set, not when saving.
    """
    if not isinstance(label, str) or not label.strip():
        raise ValueError(f"Labels must be non-empty strings, got {label!r}")
    if any(c in label for c in _UNSTORABLE):
        raise ValueError(f"Labels must not contain tabs or line breaks, got {label!r}")
    return label


class BBLibrary(Mapping[str, str]):
    """Read-only building-block library mapping ``canonical_smiles -> name``.

    Behaves like a ``dict`` (``len``, iteration, ``lib[smiles]``, ``in``) and
    can be passed directly to :class:`ReactionPipeline` or
    :meth:`ReactionPipeline.react`.

    The constructor makes an empty library that holds the *n_cores* and
    *progress* settings; files are added in a fluent chain, each with its own
    options::

        amines = (
            BBLibrary(n_cores=8)
            .append_sdf("amines_A.sdf", name_property="ID")
            .append_sdf("amines_B.sdf", name_property="Catalog_ID")
            .append_smiles("amines_C.smi")
            .clean()
            .compute_keys()  # optional: keys for ReactionPipeline, kept by save()
        )
        amines.save("amines_clean.smi.gz")  # later: BBLibrary.load("amines_clean.smi.gz")

    Every method returns a **new** library with the same settings; this
    one is never modified.  :meth:`from_dict` and :meth:`load` start from a
    single source, and :meth:`combine` (or ``a + b``) joins libraries.

    Every molecule carries a *label* naming its source (see
    :meth:`get_labels`, :attr:`labels` and :meth:`subset`); :meth:`label`
    renames one label or puts all molecules under one shared label.
    :meth:`clean` cleans all molecules together and reports per label.
    :meth:`compute_keys` stores smartreact's functional-group keys of every
    molecule (:attr:`has_keys`, :meth:`get_keys`); derived libraries keep the
    keys of the SMILES they keep, and :meth:`save` / :meth:`load` store them.

    Parameters
    ----------
    n_cores : int, default 1
        Worker processes for :meth:`append_sdf`, :meth:`clean` and
        :meth:`compute_keys`; ``0`` or ``-1`` means all CPUs.  The result is
        identical for every *n_cores*.
    progress : bool, default True
        Show progress bars (``tqdm``; a widget in notebooks, text on stderr
        otherwise).

    Notes
    -----
    SMILES are canonical and isomeric.  When a SMILES is already in the
    library, also from an earlier file, the first name and label are kept and
    the duplicate is counted in the summary of the later file.

    With ``n_cores > 1`` in a script, put the code under
    ``if __name__ == "__main__":`` (needed for the ``spawn`` and
    ``forkserver`` start methods); notebooks need no guard.
    """

    def __init__(self, *, n_cores: int = 1, progress: bool = True) -> None:
        self._library: dict[str, str] = {}
        self._labels: dict[str, str] = {}
        # all-rule functional-group keys of some or all molecules (compute_keys)
        self._keys: dict[str, Keys] = {}
        # Cached RDKit Mol objects: {smiles: Mol}
        self._mols: dict[str, Chem.Mol] = {}
        self._n_cores = n_cores
        self._progress = progress

    @classmethod
    def _from_parts(
        cls,
        library: dict[str, str],
        labels: dict[str, str],
        n_cores: int = 1,
        progress: bool = True,
        keys: dict[str, Keys] | None = None,
        mols: dict[str, Chem.Mol] | None = None,
    ) -> BBLibrary:
        obj = cls(n_cores=n_cores, progress=progress)
        obj._library = library
        obj._labels = labels
        obj._keys = keys or {}
        obj._mols = mols or {}
        return obj

    def _derive(
        self,
        library: dict[str, str],
        labels: dict[str, str],
        keys: dict[str, Keys] | None = None,
    ) -> BBLibrary:
        """A new library with *library* and *labels* and this library's settings.

        Without *keys*, the stored keys of the SMILES still in *library* are
        kept (keys depend on the structure only).  Cached Mol objects for
        SMILES still in the library are carried forward; new SMILES are parsed.
        """
        if keys is None:
            keys = {s: self._keys[s] for s in library if s in self._keys} if self._keys else {}
        mols = {s: self._mols[s] for s in library if s in self._mols} if self._mols else {}
        # Build Mol objects for any SMILES not in the existing cache.
        for s in library:
            if s not in mols:
                mol = Chem.MolFromSmiles(s)
                if mol is not None:
                    mols[s] = mol
        return type(self)._from_parts(library, labels, self._n_cores, self._progress, keys, mols)

    @property
    def n_cores(self) -> int:
        """Worker processes used by :meth:`append_sdf` and :meth:`clean`."""
        return self._n_cores

    @property
    def progress(self) -> bool:
        """Whether progress bars are shown."""
        return self._progress

    def append_sdf(
        self,
        sdf_path: str | Path,
        name_property: str = "_Name",
        *,
        label: str | None = None,
        fallback_prefix: str = "mol",
    ) -> BBLibrary:
        """Return a new library with the molecules of an SDF file appended.

        The file is split into chunks of at most :data:`CHUNK_SIZE` records
        and read by :attr:`n_cores` workers, each reading only its own byte
        range, so no molecule data is sent to them.  Molecules that RDKit
        cannot parse are skipped, each with a warning, and counted in the
        INFO summary.

        Parameters
        ----------
        sdf_path : str or Path
            SDF file to read.
        name_property : str, default ``"_Name"``
            SDF property holding the building-block name in this file.
            ``"_Name"`` reads the title line of each SDF record.
        label : str, optional
            Label of the molecules; default the file name without extension
            (``amines_A.sdf`` -> ``"amines_A"``).
        fallback_prefix : str, default ``"mol"``
            Prefix for generated names when the property is missing or empty:
            ``"{prefix}_1"``, ``"{prefix}_2"``, ..., skipping names already
            in the library.

        Raises
        ------
        FileNotFoundError
            If *sdf_path* is not a file.
        ValueError
            If the label is empty or contains a tab or a line break.
        """
        path = Path(sdf_path).expanduser().resolve()
        if not path.is_file():
            raise FileNotFoundError(f"SDF file not found: {path}")
        lab = _check_label(_default_label(path) if label is None else label)
        spans = _sdf_record_spans(path)
        n_workers = _resolve_n_cores(self._n_cores)
        size = _chunk_size(len(spans), n_workers)
        tasks: list[SdfTask] = []
        for i in range(0, len(spans), size):
            chunk = spans[i : i + size]
            tasks.append((str(path), chunk[0][0], chunk[-1][1], i, len(chunk), name_property))
        entries = (
            (where, smi, name, lab)
            for _, chunk_entries in _read_sdf(
                tasks, n_workers, self._progress, f"Reading {path.name}"
            )
            for where, smi, name in chunk_entries
        )
        library, labels = dict(self._library), dict(self._labels)
        _merge_entries(
            library, labels, entries, f"{path} (property={name_property!r})", fallback_prefix
        )
        return self._derive(library, labels)

    def append_smiles(
        self,
        smi_path: str | Path,
        *,
        delimiter: str | None = None,
        smiles_column: int = 0,
        name_column: int | None = 1,
        header: bool = False,
        fallback_prefix: str = "mol",
        label: str | None = None,
    ) -> BBLibrary:
        """Return a new library with the molecules of a SMILES file appended.

        One molecule per line.  Blank lines and lines starting with ``#`` are
        skipped.  Molecules that RDKit cannot parse, and lines without a
        SMILES column, are skipped, each with a warning, and counted in the
        INFO summary.  Files written by :meth:`ReactionPipeline.write_smi` can
        be read back with the same ``delimiter`` and ``header`` settings.

        Parameters
        ----------
        smi_path : str or Path
            SMILES file to read; a ``.gz`` file is decompressed on the fly.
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
            Prefix for generated names: ``"{prefix}_1"``, ``"{prefix}_2"``,
            ..., skipping names already in the library.
        label : str, optional
            Label of the molecules; default the file name without ``.gz`` and
            extension (``amines.smi.gz`` -> ``"amines"``).

        Returns
        -------
        BBLibrary
            A new library; a molecule already present keeps its first name
            and label.

        Raises
        ------
        FileNotFoundError
            If *smi_path* is not a file.
        ValueError
            If a column index is negative, both indices are the same,
            *delimiter* is an empty string, or the label is empty or contains
            a tab or a line break.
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

        def _entries() -> Iterator[LabelledEntry]:
            skip_header = header
            with _open_text(path, "r") as fh:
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
                    where = f"line {lineno}" if mol is not None else f"line {lineno} ({smi!r})"
                    yield where, _to_smiles(mol), name, lab

        lab = _check_label(_default_label(path) if label is None else label)
        library, labels = dict(self._library), dict(self._labels)
        _merge_entries(library, labels, _entries(), str(path), fallback_prefix)
        return self._derive(library, labels)

    @classmethod
    def from_dict(
        cls,
        library: Mapping[str, str],
        label: str = DEFAULT_LABEL,
        *,
        n_cores: int = 1,
        progress: bool = True,
    ) -> BBLibrary:
        """Build a library from an existing ``{smiles: name}`` mapping (copied as-is).

        All molecules get *label*.
        """
        lab = _check_label(label)
        lib_dict = dict(library)
        mol_cache: dict[str, Chem.Mol] = {}
        for smi in lib_dict:
            mol = Chem.MolFromSmiles(smi)
            if mol is not None:
                mol_cache[smi] = mol
        return cls._from_parts(
            lib_dict,
            dict.fromkeys(library, lab),
            n_cores,
            progress,
            mols=mol_cache,
        )

    @classmethod
    def combine(cls, *libraries: Mapping[str, str]) -> BBLibrary:
        """Join libraries in order into a new one; the inputs are left unchanged.

        ``a + b`` is the same as ``BBLibrary.combine(a, b)``.  The result
        has the settings of the first :class:`BBLibrary` given.  Molecules keep
        their labels (plain mappings get ``"library"``).  A SMILES found in
        several libraries keeps its first name and label; these duplicates
        are counted in the INFO summary.  Names used by more than one
        molecule (e.g. generated ``mol_1`` in two libraries) are reported with
        a warning, since they make product names ambiguous; give the
        libraries different ``fallback_prefix`` values to avoid them.
        """
        library: dict[str, str] = {}
        labels: dict[str, str] = {}
        keys: dict[str, Keys] = {}
        n_dup = 0
        for lib in libraries:
            lib_labels = lib._labels if isinstance(lib, BBLibrary) else {}
            if isinstance(lib, BBLibrary):
                for smi, k in lib._keys.items():
                    keys.setdefault(smi, k)
            for smi, name in lib.items():
                if smi in library:
                    n_dup += 1
                    logger.debug(
                        "Duplicate SMILES %s: keeping '%s', discarding '%s'",
                        smi,
                        library[smi],
                        name,
                    )
                    continue
                library[smi] = name
                labels[smi] = lib_labels.get(smi, DEFAULT_LABEL)
        n_shared = len(library) - len(set(library.values()))
        if n_shared:
            logger.warning(
                "%d molecules share a name with another molecule of the combined library; "
                "use different fallback_prefix values or name properties to tell them apart",
                n_shared,
            )
        logger.info(
            "Combined %d libraries: %d molecules (%d duplicates, first kept)",
            len(libraries),
            len(library),
            n_dup,
        )
        # Merge cached Mol objects from all libraries.
        all_mols: dict[str, Chem.Mol] = {}
        for lib in libraries:
            if isinstance(lib, BBLibrary):
                for smi, mol in lib._mols.items():
                    all_mols.setdefault(smi, mol)
        mol_cache = {s: all_mols[s] for s in library if s in all_mols}
        for s in library:
            if s not in mol_cache:
                mol = Chem.MolFromSmiles(s)
                if mol is not None:
                    mol_cache[s] = mol
        first = next((lib for lib in libraries if isinstance(lib, BBLibrary)), None)
        keys = {s: k for s, k in keys.items() if s in library}
        if first is None:
            return cls._from_parts(library, labels, keys=keys, mols=mol_cache)
        return cls._from_parts(library, labels, first._n_cores, first._progress, keys, mol_cache)

    def __add__(self, other: object) -> BBLibrary:
        if not isinstance(other, Mapping):
            return NotImplemented
        return type(self).combine(self, other)

    def __getitem__(self, smiles: str) -> str:
        return self._library[smiles]

    def __iter__(self) -> Iterator[str]:
        return iter(self._library)

    def __len__(self) -> int:
        return len(self._library)

    def __repr__(self) -> str:
        return f"{type(self).__name__}(n={len(self)}, labels={self.labels!r})"

    @property
    def labels(self) -> list[str]:
        """Distinct labels, in order of first appearance."""
        return list(dict.fromkeys(self._labels.values()))

    def get_labels(self) -> list[str]:
        """Return the label of each molecule, in the same order as :meth:`get_smiles`."""
        return list(self._labels.values())

    def label_counts(self) -> dict[str, int]:
        """Return ``{label: number of molecules}``, in order of first appearance."""
        counts: dict[str, int] = {}
        for lab in self._labels.values():
            counts[lab] = counts.get(lab, 0) + 1
        return counts

    def subset(self, *labels: str) -> BBLibrary:
        """Return a new library with only the molecules of the given labels.

        Raises
        ------
        ValueError
            If no label is given or a label is not in the library.
        """
        if not labels:
            raise ValueError("Give at least one label")
        present = set(self._labels.values())
        unknown = [lab for lab in labels if lab not in present]
        if unknown:
            raise ValueError(f"Unknown labels {unknown}; the library has {self.labels}")
        keep = set(labels)
        smiles = [s for s, lab in self._labels.items() if lab in keep]
        return self._derive(
            {s: self._library[s] for s in smiles}, {s: self._labels[s] for s in smiles}
        )

    def label(self, label: str, new_label: str | None = None, /) -> BBLibrary:
        """Return a new library with changed labels; this one is left unchanged.

        ``lib.label("amines")`` puts every molecule under the label
        ``"amines"``.  ``lib.label("amines_B", "amines")`` renames only the
        label ``"amines_B"``; molecules with other labels keep theirs.
        Renaming to a label already in the library joins the two groups.
        Names and the order of the molecules do not change.

        Parameters
        ----------
        label : str
            With one argument, the new label of all molecules.  With two, the
            label to rename.
        new_label : str, optional
            The new name of *label*.

        Raises
        ------
        ValueError
            If the new label is not a non-empty string, contains a tab or a
            line break, or the label to rename is not in the library.
        """
        if new_label is None:
            new = _check_label(label)
            return self._derive(dict(self._library), dict.fromkeys(self._library, new))
        new = _check_label(new_label)
        if label not in set(self._labels.values()):
            raise ValueError(f"Unknown label {label!r}; the library has {self.labels}")
        return self._derive(
            dict(self._library),
            {s: new if lab == label else lab for s, lab in self._labels.items()},
        )

    def get_smiles(self) -> list[str]:
        """Return the SMILES in insertion order."""
        return list(self._library)

    def get_names(self) -> list[str]:
        """Return the names, in the same order as :meth:`get_smiles`."""
        return list(self._library.values())

    def get_library(self) -> dict[str, str]:
        """Return a copy of the ``{smiles: name}`` dictionary."""
        return dict(self._library)

    def get_mols(self) -> dict[str, Chem.Mol]:
        """Return a copy of the cached ``{smiles: Mol}`` dictionary."""
        return dict(self._mols)

    def write_polars(self) -> polars.DataFrame:
        """Return a Polars :class:`~polars.DataFrame` of the library.

        Columns: ``smiles``, ``name``, ``label``.
        Requires ``polars`` (``pip install polars``).

        Returns
        -------
        polars.DataFrame
        """
        import polars as pl

        return pl.DataFrame(
            {
                "smiles": list(self._library.keys()),
                "name": list(self._library.values()),
                "label": list(self._labels.values()),
            }
        )

    @property
    def has_keys(self) -> bool:
        """Whether every molecule has stored keys (see :meth:`compute_keys`)."""
        return len(self._keys) == len(self._library)

    def get_keys(self) -> dict[str, list[str]]:
        """Return ``{smiles: sorted keys}`` for the molecules with stored keys."""
        return {s: sorted(self._keys[s]) for s in self._library if s in self._keys}

    def compute_keys(
        self,
        *,
        n_cores: int | None = None,
        progress: bool | None = None,
    ) -> BBLibrary:
        """Return a new library that stores the functional-group keys of every molecule.

        The keys are smartreact's Level-3 categories that bundled templates
        are looked up by, computed with **all** key rules, so they serve
        every reaction.  :meth:`ReactionPipeline.react` uses stored keys
        instead of computing them, and :meth:`save` writes them, so a
        library loaded with :meth:`load` needs no key computation.  Only
        molecules without stored keys are computed.  Methods that return a
        new library keep the keys of the SMILES they keep (:meth:`clean`
        keeps them for structures it does not change); molecules added
        later have none until ``compute_keys()`` is called again.

        Parameters
        ----------
        n_cores : int, optional
            Worker processes; ``0`` or ``-1`` means all CPUs.  Default: the
            library's :attr:`n_cores`.  The keys are identical for every
            *n_cores*.
        progress : bool, optional
            Show a progress bar.  Default: the library's :attr:`progress`.
        """
        n_cores = self._n_cores if n_cores is None else n_cores
        progress = self._progress if progress is None else progress
        missing = [s for s in self._library if s not in self._keys]
        keys = dict(self._keys)
        if missing:
            found = compute_keys(
                missing, all_categories(), n_cores=n_cores, progress=progress, desc="keys"
            )
            keys.update(zip(missing, found, strict=True))
        logger.info(
            "Keys: computed for %d molecules, %d already stored",
            len(missing),
            len(self._library) - len(missing),
        )
        return self._derive(dict(self._library), dict(self._labels), keys)

    def save(self, path: str | Path) -> BBLibrary:
        """Write the library to a tab-separated SMILES file; read it back with :meth:`load`.

        The file is plain UTF-8 text, gzip-compressed when *path* ends in
        ``.gz`` (recommended, e.g. ``amines.smi.gz``)::

            # rxnpipeline-bblibrary v1 rdkit=2025.09.1 n=2
            smiles\tname\tlabel
            CCN\tethylamine\tamines_A
            NCc1ccccc1\tbenzylamine\tamines_B

        When molecules have stored keys (:meth:`compute_keys`), the format is
        ``v2``: the first line also records a fingerprint of smartreact's key
        rules and a fourth ``keys`` column holds the comma-separated keys
        (``-`` for none found, empty for not computed)::

            # rxnpipeline-bblibrary v2 rdkit=2025.09.1 keys=c526c4a457a7 n=2
            smiles\tname\tlabel\tkeys
            CCN\tethylamine\tamines_A\tAmine_Primary_SaturatedAliphatic
            CC\tethane\tamines_B\t-

        Molecules keep their order.  Besides :meth:`load`, the file can be
        read by :meth:`append_smiles` (``delimiter="\\t", header=True``), RDKit
        ``SmilesMolSupplier`` or ``pandas.read_csv(path, sep="\\t",
        skiprows=1)``.  (Do not use ``comment="#"``: ``#`` is a triple bond
        in SMILES.)

        Parameters
        ----------
        path : str or Path
            Output file.  Missing parent folders are created; a relative path
            is resolved against the working directory with a warning.

        Returns
        -------
        BBLibrary
            This library, so the call can end a chain.

        Raises
        ------
        ValueError
            If a SMILES is empty or a SMILES, name or label contains a tab or
            a line break, which the format cannot store.  Nothing is written
            then.
        """
        rows = [(smi, name, self._labels[smi]) for smi, name in self._library.items()]
        bad = [r for r in rows if not r[0] or any(c in s for s in r for c in _UNSTORABLE)]
        if bad:
            raise ValueError(
                f"{len(bad)} entries cannot be saved (empty SMILES, or a tab or line break "
                f"in the SMILES, name or label), e.g. {bad[:3]!r}"
            )
        out = _prepare_output(path)
        with _open_text(out, "w") as fh:
            if not self._keys:
                fh.write(f"{_FORMAT_TAG} rdkit={rdkit.__version__} n={len(self._library)}\n")
                fh.write(f"{_COLUMNS}\n")
                for smi, name, label in rows:
                    fh.write(f"{smi}\t{name}\t{label}\n")
            else:
                fh.write(
                    f"{_FORMAT_TAG_KEYS} rdkit={rdkit.__version__} keys={rules_fingerprint()} "
                    f"n={len(self._library)}\n"
                )
                fh.write(f"{_COLUMNS_KEYS}\n")
                for smi, name, label in rows:
                    k = self._keys.get(smi)
                    field = "" if k is None else (",".join(sorted(k)) or _NO_KEYS)
                    fh.write(f"{smi}\t{name}\t{label}\t{field}\n")
        logger.info(
            "Saved %d molecules (labels %s, keys for %d) to %s",
            len(rows),
            self.labels,
            len(self._keys),
            out,
        )
        return self

    @classmethod
    def load(
        cls,
        path: str | Path,
        *,
        validate: bool = False,
        n_cores: int = 1,
        progress: bool = True,
    ) -> BBLibrary:
        """Read a library written by :meth:`save`.

        Parameters
        ----------
        path : str or Path
            File written by :meth:`save` (``.gz`` is decompressed).
        validate : bool, default False
            False reads the SMILES, names and labels exactly as saved, without RDKit,
            which is fast.  True parses every SMILES again and re-canonicalizes
            it with the installed RDKit, as :meth:`append_smiles` does:
            unparseable SMILES are dropped with a warning, molecules that now
            give the same SMILES are merged, and names are stripped.  Use it
            when the file was saved with a different RDKit version (a warning
            says so), because canonical SMILES can change between versions.
        n_cores, progress
            Settings of the returned library, as in the constructor.

        Stored keys (``v2`` files) are loaded too, unless smartreact's key
        rules changed since the file was saved: then they are dropped with a
        warning (call :meth:`compute_keys` and :meth:`save` again).  With
        ``validate=True``, keys are kept for the SMILES that do not change.

        Raises
        ------
        FileNotFoundError
            If *path* is not a file.
        ValueError
            If the file was not written by :meth:`save`, a line does not have
            exactly three (``v1``) or four (``v2``) tab-separated columns, a
            stored key is not a smartreact key, a SMILES is empty or repeated
            (``validate=False``), or the number of molecules differs from the
            count in the first line (truncated or edited file).
        """
        p = Path(path).expanduser()
        if not p.is_file():
            raise FileNotFoundError(f"Library file not found: {p}")
        rows: list[tuple[int, str, str, str]] = []
        key_fields: dict[str, str] = {}
        with _open_text(p, "r") as fh:
            tag = fh.readline().rstrip("\n")
            with_keys = tag.startswith(_FORMAT_TAG_KEYS)
            if not with_keys and not tag.startswith(_FORMAT_TAG):
                raise ValueError(
                    f"{p} was not written by BBLibrary.save (first line {tag[:60]!r}); "
                    "use BBLibrary().append_smiles(path) for other SMILES files"
                )
            meta = dict(f.split("=", 1) for f in tag[len(_FORMAT_TAG) :].split() if "=" in f)
            columns = _COLUMNS_KEYS if with_keys else _COLUMNS
            n_columns = columns.count("\t") + 1
            if fh.readline().rstrip("\n") != columns:
                raise ValueError(f"{p}, line 2: expected the column header {columns!r}")
            for lineno, line in enumerate(fh, start=3):
                line = line.rstrip("\n")
                if not line:
                    continue
                parts = line.split("\t")
                if len(parts) != n_columns or not parts[0] or not parts[2]:
                    raise ValueError(
                        f"{p}, line {lineno}: expected {columns.replace(chr(9), '<TAB>')!r}, "
                        f"got {line[:80]!r}"
                    )
                rows.append((lineno, parts[0], parts[1], parts[2]))
                if with_keys and parts[3]:
                    key_fields[parts[0]] = parts[3]
        if "n" in meta and int(meta["n"]) != len(rows):
            raise ValueError(
                f"{p}: the header says n={meta['n']} but {len(rows)} molecules were read; "
                "the file is truncated or was edited"
            )
        keys: dict[str, Keys] = {}
        if key_fields and meta.get("keys") != rules_fingerprint():
            logger.warning(
                "%s: stored keys dropped, smartreact's key rules changed since the file was "
                "saved (fingerprint %s, now %s); call compute_keys() and save() again",
                p,
                meta.get("keys"),
                rules_fingerprint(),
            )
        elif key_fields:
            known = all_categories()
            for smi, field in key_fields.items():
                k = frozenset() if field == _NO_KEYS else frozenset(field.split(","))
                if not k <= known:
                    raise ValueError(f"{p}: unknown keys {sorted(k - known)} for {smi!r}")
                keys[smi] = k
        if validate:
            entries = (
                (f"line {ln}", _to_smiles(Chem.MolFromSmiles(smi)), name, lab)
                for ln, smi, name, lab in rows
            )
            new_library: dict[str, str] = {}
            new_labels: dict[str, str] = {}
            _merge_entries(new_library, new_labels, entries, str(p), "mol")
            kept = {s: k for s, k in keys.items() if s in new_library}
            mol_cache: dict[str, Chem.Mol] = {}
            for smi in new_library:
                mol = Chem.MolFromSmiles(smi)
                if mol is not None:
                    mol_cache[smi] = mol
            return cls._from_parts(new_library, new_labels, n_cores, progress, kept, mol_cache)
        saved_rdkit = meta.get("rdkit")
        if saved_rdkit and saved_rdkit != rdkit.__version__:
            logger.warning(
                "%s was saved with RDKit %s but RDKit %s is installed; canonical SMILES can "
                "differ between versions, use load(..., validate=True) to re-canonicalize",
                p,
                saved_rdkit,
                rdkit.__version__,
            )
        library: dict[str, str] = {}
        labels: dict[str, str] = {}
        for ln, smi, name, lab in rows:
            if smi in library:
                raise ValueError(f"{p}, line {ln}: duplicate SMILES {smi!r}")
            library[smi] = name
            labels[smi] = lab
        mol_cache_load: dict[str, Chem.Mol] = {}
        for smi in library:
            mol = Chem.MolFromSmiles(smi)
            if mol is not None:
                mol_cache_load[smi] = mol
        obj = cls._from_parts(library, labels, n_cores, progress, keys, mol_cache_load)
        logger.info(
            "Loaded %d molecules (labels %s, keys for %d) from %s",
            len(library),
            obj.labels,
            len(keys),
            p,
        )
        return obj

    def clean(
        self,
        *,
        n_cores: int | None = None,
        progress: bool | None = None,
    ) -> BBLibrary:
        """Return a new, cleaned library; this one is left unchanged.

        Each SMILES goes through :func:`~smartreact.clean_smiles` (salt
        stripping, normalization, neutralization).  Molecules that fail are
        dropped and counted.  All molecules are cleaned together, so when
        several SMILES clean to the same structure, also across labels, the
        first name and label are kept.  Each molecule keeps its label, and one
        summary per label is logged (``"amines_B: 120 -> 98 unique ... (3
        failed, 19 merged)"``; *merged* counts molecules that cleaned to a
        structure already kept, possibly from an earlier label).  For one
        shared label, use :meth:`label` first: ``lib.label("amines").clean()``.

        Parameters
        ----------
        n_cores : int, optional
            Worker processes; ``0`` or ``-1`` means all CPUs.  Default: the
            library's :attr:`n_cores`.  The result is identical for every
            *n_cores*.
        progress : bool, optional
            Show a progress bar.  Default: the library's :attr:`progress`.
        """
        n_cores = self._n_cores if n_cores is None else n_cores
        progress = self._progress if progress is None else progress
        labels = self._labels
        smiles = list(self._library)
        n_workers = _resolve_n_cores(n_cores)
        size = _chunk_size(len(smiles), n_workers)
        chunks = [smiles[i : i + size] for i in range(0, len(smiles), size)]
        cleaned: dict[str, str] = {}
        cleaned_labels: dict[str, str] = {}
        # per label: molecules in, kept, failed, merged
        counts = {lab: [0, 0, 0, 0] for lab in dict.fromkeys(labels.values())}
        all_labels = list(counts)
        desc = f"Cleaning {all_labels[0]}" if len(all_labels) == 1 else "Cleaning"
        if len(all_labels) > 1:
            desc += f" {len(all_labels)} labels"
        with tqdm(total=len(smiles), unit="mol", desc=desc, disable=not progress) as bar:
            results = _map_in_order(_clean_chunk, chunks, n_workers)
            for chunk, cleaned_chunk in zip(chunks, results, strict=True):
                for smi, (c, why) in zip(chunk, cleaned_chunk, strict=True):
                    name, lab = self._library[smi], labels[smi]
                    count = counts[lab]
                    count[0] += 1
                    if c is None:
                        count[2] += 1
                        if why == "unparseable":
                            logger.warning("Dropped unparseable %s '%s': %s", lab, name, smi)
                        else:
                            logger.warning(
                                "Dropped %s '%s' (clean_smiles failed: %s): %s", lab, name, why, smi
                            )
                        continue
                    if c in cleaned:
                        count[3] += 1
                        logger.debug(
                            "Duplicate after cleaning: '%s' (%s) and '%s' (%s)",
                            cleaned[c],
                            cleaned_labels[c],
                            name,
                            lab,
                        )
                        continue
                    cleaned[c] = name
                    cleaned_labels[c] = lab
                    count[1] += 1
                bar.update(len(chunk))
        for lab, (n_in, n_kept, n_failed, n_dup) in counts.items():
            logger.info(
                "%s: %d -> %d unique after cleaning (%d failed, %d merged)",
                lab,
                n_in,
                n_kept,
                n_failed,
                n_dup,
            )
        if len(counts) > 1:
            logger.info(
                "All labels: %d -> %d unique after cleaning", len(self._library), len(cleaned)
            )
        return self._derive(cleaned, cleaned_labels)

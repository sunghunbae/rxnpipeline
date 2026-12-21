# Copyright 2026 Sung-Hun Bae
# SPDX-License-Identifier: Apache-2.0
#
# Part of rxnpipeline, an add-on to smartreact (https://github.com/MolecularAI/smartreact).
# See NOTICE.
"""Building-block libraries: :class:`BBLibrary`, a ``{canonical_smiles: name}`` mapping.

A library can combine several SDF files (or libraries, with
:meth:`BBLibrary.combine` or ``+``); every molecule keeps the label of the
source it came from.  Reading SDF files and :meth:`BBLibrary.clean` can use
several processes (``n_cores``) and show a progress bar (``progress``).  A
processed library is saved with :meth:`BBLibrary.save` and read back with
:meth:`BBLibrary.load`.
"""

from __future__ import annotations

import gzip
import io
import logging
import mmap
import re
from collections.abc import Iterable, Iterator, Mapping, Sequence
from pathlib import Path
from typing import IO

import rdkit
from rdkit import Chem
from smartreact.cleaning import clean_smiles
from tqdm.auto import tqdm

from ._utils import _map_in_order, _prepare_output, _resolve_n_cores

__all__ = ["BBLibrary"]

logger = logging.getLogger(__name__)

#: Maximum number of molecules per worker task (SDF reading and cleaning).
CHUNK_SIZE = 1000

# First line of a file written by BBLibrary.save, followed by " rdkit=<version> n=<count>".
_FORMAT_TAG = "# rxnpipeline-bblibrary v1"
_COLUMNS = "smiles\tname\tlabel"

#: Label of molecules whose source has no label (e.g. :meth:`BBLibrary.from_dict`).
DEFAULT_LABEL = "library"

# An SDF record terminator: a line starting with $$$$ (rest of the line included).
_TERMINATOR = re.compile(rb"^\$\$\$\$[^\n]*(?:\n|\Z)", re.MULTILINE)

# (location for messages, canonical SMILES or "" if unparseable, raw name)
Entry = tuple[str, str, str]
# (index into the list of sources, location, canonical SMILES or "", raw name)
SourcedEntry = tuple[int, str, str, str]
# (description for messages, label)
Source = tuple[str, str]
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


def _clean_chunk(smiles: list[str]) -> list[str | None]:
    """:func:`clean_smiles` of every SMILES in *smiles* (worker function)."""
    return [clean_smiles(s) for s in smiles]


def _build_library(
    entries: Iterable[SourcedEntry],
    sources: Sequence[Source],
    fallback_prefix: str,
) -> tuple[dict[str, str], dict[str, str]]:
    """Turn entries from one or more *sources* into ``({smiles: name}, {smiles: label})``.

    Entries without a SMILES (unparseable or empty molecules) are skipped
    with a warning, missing names are generated as
    ``"{fallback_prefix}_{n}"`` with one counter over all sources, and
    duplicate SMILES keep the first name and label.  One summary per source
    is logged at INFO level.
    """
    library: dict[str, str] = {}
    labels: dict[str, str] = {}
    counts = [[0, 0, 0, 0] for _ in sources]  # loaded, failed, duplicates, auto-named
    auto_idx = 0
    for src, where, smi, raw_name in entries:
        count = counts[src]
        if not smi:
            count[1] += 1
            logger.warning("Skipping %s in %s: no valid molecule", where, sources[src][0])
            continue
        name = raw_name.strip()
        if not name:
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
        labels[smi] = sources[src][1]
        count[0] += 1
    for (desc, label), (n, n_failed, n_dup, n_auto) in zip(sources, counts, strict=True):
        logger.info(
            "Loaded %d molecules from %s as %r (%d failed, %d duplicates, %d auto-named)",
            n,
            desc,
            label,
            n_failed,
            n_dup,
            n_auto,
        )
    if len(sources) > 1:
        logger.info("Combined %d sources: %d molecules", len(sources), len(library))
    return library, labels


def _resolve_sources(
    sdf_path: str | Path | Sequence[str | Path] | Mapping[str, str | Path],
    label: str | None,
) -> list[tuple[str, Path]]:
    """``(label, resolved path)`` of every SDF file; labels default to the file stem."""
    items: list[tuple[str | None, str | Path]]
    if isinstance(sdf_path, (str, Path)):
        items = [(label, sdf_path)]
    elif isinstance(sdf_path, Mapping):
        if label is not None:
            raise ValueError("label cannot be used with a {label: path} mapping")
        items = list(sdf_path.items())
    else:
        items = [(label, p) for p in sdf_path]
    if not items:
        raise ValueError("No SDF files given")
    sources: list[tuple[str, Path]] = []
    for lab, p in items:
        path = Path(p).expanduser().resolve()
        if not path.is_file():
            raise FileNotFoundError(f"SDF file not found: {path}")
        lab = _default_label(path) if lab is None else lab
        if not isinstance(lab, str) or not lab.strip():
            raise ValueError(f"Labels must be non-empty strings, got {lab!r} for {path}")
        sources.append((lab, path))
    return sources


def _default_label(path: Path) -> str:
    """File name without ``.gz`` and its last extension: ``amines.smi.gz`` -> ``amines``."""
    return Path(path.name.removesuffix(".gz")).stem


def _check_label(label: object) -> str:
    """Return *label* if it is a non-empty string, else raise ValueError."""
    if not isinstance(label, str) or not label.strip():
        raise ValueError(f"Labels must be non-empty strings, got {label!r}")
    return label


class BBLibrary(Mapping[str, str]):
    """Read-only building-block library mapping ``canonical_smiles -> name``.

    Behaves like a ``dict`` (``len``, iteration, ``lib[smiles]``, ``in``) and
    can be passed directly to :class:`ReactionPipeline` or
    :meth:`ReactionPipeline.react`.

    The constructor reads one or more SDF files.  Use :meth:`from_smiles`
    for a SMILES (``.smi``) file, :meth:`from_dict` for an existing mapping,
    :meth:`load` for a file written by :meth:`save`, and :meth:`combine` (or
    ``a + b``) to join libraries, e.g. SDF files with different name
    properties.

    Every molecule carries a *label* naming its source (see
    :meth:`get_labels`, :attr:`labels` and :meth:`subset`).
    :meth:`clean` cleans all molecules together and reports per label, or
    puts them all under one shared label.

    Parameters
    ----------
    sdf_path : str, Path, sequence of them, or mapping of label to path
        SDF file(s) to read, in order.  A mapping ``{label: path}`` gives
        each file its own label; otherwise a file's label is *label* or, if
        that is None, the file name without extension (``amines_A.sdf`` ->
        ``"amines_A"``).  Molecules that RDKit cannot parse are skipped,
        each with a warning, and counted in the INFO summary of their file.
    name_property : str, default ``"_Name"``
        SDF property holding the building-block name.  ``"_Name"`` reads the
        title line of each SDF record.
    fallback_prefix : str, default ``"mol"``
        Prefix for generated names when the property is missing or empty:
        ``"{prefix}_1"``, ``"{prefix}_2"``, ...  The counter runs over all
        files, so generated names are unique.
    label : str, optional
        Shared label for all files (not allowed with a mapping).
    n_cores : int, default 1
        Worker processes for parsing; ``0`` or ``-1`` means all CPUs.  The
        file is split into chunks of at most :data:`CHUNK_SIZE` records and
        each worker reads only its own byte range, so no molecule data is
        sent to the workers.  The result is identical for every *n_cores*.
    progress : bool, default True
        Show a progress bar (``tqdm``; a widget in notebooks, text on stderr
        otherwise).

    Notes
    -----
    SMILES are canonical and isomeric.  When two records give the same
    SMILES, also in different files, the first name and label are kept and
    the duplicate is counted in the summary of the later file.

    With ``n_cores > 1`` in a script, put the code under
    ``if __name__ == "__main__":`` (needed for the ``spawn`` and
    ``forkserver`` start methods); notebooks need no guard.
    """

    def __init__(
        self,
        sdf_path: str | Path | Sequence[str | Path] | Mapping[str, str | Path],
        name_property: str = "_Name",
        fallback_prefix: str = "mol",
        *,
        label: str | None = None,
        n_cores: int = 1,
        progress: bool = True,
    ) -> None:
        files = _resolve_sources(sdf_path, label)
        spans = [_sdf_record_spans(path) for _, path in files]
        n_workers = _resolve_n_cores(n_cores)
        size = _chunk_size(sum(map(len, spans)), n_workers)
        tasks: list[SdfTask] = []
        task_file: list[int] = []
        for f, ((_, path), file_spans) in enumerate(zip(files, spans, strict=True)):
            for i in range(0, len(file_spans), size):
                chunk = file_spans[i : i + size]
                tasks.append((str(path), chunk[0][0], chunk[-1][1], i, len(chunk), name_property))
                task_file.append(f)
        desc = f"Reading {files[0][1].name}" if len(files) == 1 else f"Reading {len(files)} files"
        entries = (
            (task_file[t], where, smi, name)
            for t, chunk_entries in _read_sdf(tasks, n_workers, progress, desc)
            for where, smi, name in chunk_entries
        )
        sources = [(f"{path} (property={name_property!r})", lab) for lab, path in files]
        self._library, self._labels = _build_library(entries, sources, fallback_prefix)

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
        label: str | None = None,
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
            Prefix for generated names: ``"{prefix}_1"``, ``"{prefix}_2"``, ...
        label : str, optional
            Label of the molecules; default the file name without ``.gz`` and
            extension (``amines.smi.gz`` -> ``"amines"``).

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

        def _entries() -> Iterator[SourcedEntry]:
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
                    yield 0, f"line {lineno}", _to_smiles(mol), name

        lab = _check_label(_default_label(path) if label is None else label)
        return cls._from_parts(*_build_library(_entries(), [(str(path), lab)], fallback_prefix))

    @classmethod
    def from_dict(cls, library: Mapping[str, str], label: str = DEFAULT_LABEL) -> BBLibrary:
        """Build a library from an existing ``{smiles: name}`` mapping (copied as-is).

        All molecules get *label*.
        """
        lab = _check_label(label)
        return cls._from_parts(dict(library), dict.fromkeys(library, lab))

    @classmethod
    def _from_parts(cls, library: dict[str, str], labels: dict[str, str]) -> BBLibrary:
        obj = cls.__new__(cls)
        obj._library = library
        obj._labels = labels
        return obj

    @classmethod
    def combine(cls, *libraries: Mapping[str, str]) -> BBLibrary:
        """Join libraries in order into a new one; the inputs are left unchanged.

        ``a + b`` is the same as ``BBLibrary.combine(a, b)``.  Molecules keep
        their labels (plain mappings get ``"library"``).  A SMILES found in
        several libraries keeps its first name and label; these duplicates
        are counted in the INFO summary.  Names used by more than one
        molecule (e.g. generated ``mol_1`` in two libraries) are reported with
        a warning, since they make product names ambiguous; give the
        libraries different ``fallback_prefix`` values to avoid them.
        """
        library: dict[str, str] = {}
        labels: dict[str, str] = {}
        n_dup = 0
        for lib in libraries:
            lib_labels = lib._labels if isinstance(lib, BBLibrary) else {}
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
        return cls._from_parts(library, labels)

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
        return type(self)._from_parts(
            {s: self._library[s] for s in smiles}, {s: self._labels[s] for s in smiles}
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

    def save(self, path: str | Path) -> BBLibrary:
        """Write the library to a tab-separated SMILES file; read it back with :meth:`load`.

        The file is plain UTF-8 text, gzip-compressed when *path* ends in
        ``.gz`` (recommended, e.g. ``amines.smi.gz``)::

            # rxnpipeline-bblibrary v1 rdkit=2025.09.1 n=2
            smiles\tname\tlabel
            CCN\tethylamine\tamines_A
            NCc1ccccc1\tbenzylamine\tamines_B

        Molecules keep their order.  Besides :meth:`load`, the file can be
        read by :meth:`from_smiles` (``delimiter="\\t", header=True``), RDKit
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
        bad = [r for r in rows if not r[0] or any(c in s for s in r for c in "\t\r\n")]
        if bad:
            raise ValueError(
                f"{len(bad)} entries cannot be saved (empty SMILES, or a tab or line break "
                f"in the SMILES, name or label), e.g. {bad[:3]!r}"
            )
        out = _prepare_output(path)
        with _open_text(out, "w") as fh:
            fh.write(f"{_FORMAT_TAG} rdkit={rdkit.__version__} n={len(self._library)}\n")
            fh.write(f"{_COLUMNS}\n")
            for smi, name, label in rows:
                fh.write(f"{smi}\t{name}\t{label}\n")
        logger.info("Saved %d molecules (labels %s) to %s", len(rows), self.labels, out)
        return self

    @classmethod
    def load(cls, path: str | Path, *, validate: bool = False) -> BBLibrary:
        """Read a library written by :meth:`save`.

        Parameters
        ----------
        path : str or Path
            File written by :meth:`save` (``.gz`` is decompressed).
        validate : bool, default False
            False reads the SMILES, names and labels exactly as saved, without RDKit,
            which is fast.  True parses every SMILES again and re-canonicalizes
            it with the installed RDKit, as :meth:`from_smiles` does:
            unparseable SMILES are dropped with a warning, molecules that now
            give the same SMILES are merged, and names are stripped.  Use it
            when the file was saved with a different RDKit version (a warning
            says so), because canonical SMILES can change between versions.

        Raises
        ------
        FileNotFoundError
            If *path* is not a file.
        ValueError
            If the file was not written by :meth:`save`, a line does not have
            exactly three tab-separated columns, a SMILES is empty or repeated
            (``validate=False``), or the number of molecules differs from the
            count in the first line (truncated or edited file).
        """
        p = Path(path).expanduser()
        if not p.is_file():
            raise FileNotFoundError(f"Library file not found: {p}")
        rows: list[tuple[int, str, str, str]] = []
        with _open_text(p, "r") as fh:
            tag = fh.readline().rstrip("\n")
            if not tag.startswith(_FORMAT_TAG):
                raise ValueError(
                    f"{p} was not written by BBLibrary.save (first line {tag[:60]!r}); "
                    "use BBLibrary.from_smiles for other SMILES files"
                )
            meta = dict(f.split("=", 1) for f in tag[len(_FORMAT_TAG) :].split() if "=" in f)
            if fh.readline().rstrip("\n") != _COLUMNS:
                raise ValueError(f"{p}, line 2: expected the column header {_COLUMNS!r}")
            for lineno, line in enumerate(fh, start=3):
                line = line.rstrip("\n")
                if not line:
                    continue
                parts = line.split("\t")
                if len(parts) != 3 or not parts[0] or not parts[2]:
                    raise ValueError(
                        f"{p}, line {lineno}: expected 'smiles<TAB>name<TAB>label', "
                        f"got {line[:80]!r}"
                    )
                rows.append((lineno, parts[0], parts[1], parts[2]))
        if "n" in meta and int(meta["n"]) != len(rows):
            raise ValueError(
                f"{p}: the header says n={meta['n']} but {len(rows)} molecules were read; "
                "the file is truncated or was edited"
            )
        if validate:
            label_index = {lab: i for i, lab in enumerate(dict.fromkeys(r[3] for r in rows))}
            entries = (
                (label_index[lab], f"line {ln}", _to_smiles(Chem.MolFromSmiles(smi)), name)
                for ln, smi, name, lab in rows
            )
            sources = [(f"{p} [{lab}]", lab) for lab in label_index]
            return cls._from_parts(*_build_library(entries, sources, "mol"))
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
        obj = cls._from_parts(library, labels)
        logger.info("Loaded %d molecules (labels %s) from %s", len(library), obj.labels, p)
        return obj

    def clean(
        self, label: str | None = None, *, n_cores: int = 1, progress: bool = True
    ) -> BBLibrary:
        """Return a new, cleaned library; this one is left unchanged.

        Each SMILES goes through :func:`~smartreact.clean_smiles` (salt
        stripping, normalization, neutralization).  Molecules that fail are
        dropped and counted.  All molecules are cleaned together, so when
        several SMILES clean to the same structure, also across labels, the
        first name and label are kept.

        Parameters
        ----------
        label : str, optional
            None (default) keeps each molecule's own label and logs one
            summary per label (``"amines_B: 120 -> 98 unique ... (3 failed, 19
            merged)"``; *merged* counts molecules that cleaned to a structure
            already kept, possibly from an earlier label).  A string puts all
            molecules under this shared label, with one summary.
        n_cores : int, default 1
            Worker processes; ``0`` or ``-1`` means all CPUs.  The result is
            identical for every *n_cores*.
        progress : bool, default True
            Show a progress bar.
        """
        labels = (
            self._labels if label is None else dict.fromkeys(self._library, _check_label(label))
        )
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
                for smi, c in zip(chunk, cleaned_chunk, strict=True):
                    name, lab = self._library[smi], labels[smi]
                    count = counts[lab]
                    count[0] += 1
                    if c is None:
                        count[2] += 1
                        logger.warning("Dropped unparseable %s '%s': %s", lab, name, smi)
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
        return type(self)._from_parts(cleaned, cleaned_labels)

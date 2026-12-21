import logging

from collections.abc import Callable, Iterable, Iterator, Mapping
from pathlib import Path
from rdkit import Chem


logger = logging.getLogger(__name__)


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


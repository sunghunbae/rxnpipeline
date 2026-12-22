# Copyright 2026 Sung-Hun Bae
# SPDX-License-Identifier: Apache-2.0
#
# Part of rxnpipeline, an add-on to smartreact (https://github.com/MolecularAI/smartreact).
# See NOTICE.
"""In-silico removal of common protecting groups from SMILES.

Use :func:`deprotect_smiles` as a **post-enumeration** step: enumerate
reactions with the protected building blocks (the protecting groups survive
the reaction conditions), then strip the protecting groups from the products.

The default rule set combines 21 of the 25 built-in RDKit ``rdDeprotect``
rules with 22 custom rules for thiol, carboxylic-acid ester, additional amine
(including SEM, Boc, Cbz, Ts, Fmoc, Alloc, Troc, Trt and THP on aromatic ring
nitrogens, which get their N-H back) and additional alcohol protecting groups
that are common in vendor catalogues.  Bn, PMB and MOM on aromatic ring
nitrogens are opt-in (``get_deprotections(include_aromatic_n_alkyl=True)``)
because the ``sn2_nheterocycle`` reaction forms the same N-alkyl azoles.

Four built-in rules are left out by default.  Three amine rules cannot,
after enumeration, tell a protecting group from a bond that the reaction has
just formed, and the Acetal/Ketal rule does not give back the carbonyl:

* N-acetyl (``Ac``) and N-benzoyl (``Bz``) would undo ``amide_coupling``
  products made from acetic or benzoic acids (``CCNC(C)=O`` would become
  ``CCN``).  Use ``get_deprotections(include_n_acyl=True)`` to get them back.
* N-para-methoxyphenyl (``PMP``) would strip the aryl group from products of
  p-anisidine and other N-(4-methoxyphenyl) amines, e.g. after ``snar_amine``
  or Buchwald-Hartwig amination (``COc1ccc(Nc2ccccn2)cc1`` would become
  ``Nc1ccccn1``).  Use ``get_deprotections(include_pmp=True)`` to get it back.
* Acetal/Ketal (``carbonyl`` class) turns a ketal into an alcohol, not a
  ketone, keeps whichever fragment its SMARTS maps, and also opens ketals
  that are permanent ring systems: ``O=C(O)C1CCC2(CC1)OCCO2`` becomes
  ``O=C(O)C1CCC(O)CC1``, and 2,2-dimethyl-1,3-benzodioxole and acetonide
  acids become ``CC(C)O``, losing the acid.  Use
  ``get_deprotections(include_acetal_ketal=True)`` to get it back.

In building blocks the amine groups are also usually permanent substituents
rather than protecting groups.

Example::

    from rxnpipeline import deprotect_smiles

    # Post-enumeration: deprotect the product SMILES
    deprotect_smiles("O=C(OC(C)(C)C)Nc1ccc(-c2ccccc2)nc1")  # Boc → free amine
"""

from __future__ import annotations

import logging
from collections.abc import Sequence

from rdkit import Chem, RDLogger
from rdkit.Chem import rdDeprotect

from ._utils import _exc_text, _smiles_problem

RDLogger.DisableLog("rdApp.*")  # type: ignore[attr-defined]

logger = logging.getLogger(__name__)

# ---------------------------------------------------------------------------
# Custom deprotection rules – protecting groups common in vendor building-
# block catalogues that RDKit's built-in rdDeprotect does not cover.
# ---------------------------------------------------------------------------

# DeprotectData positional args: (class, reaction_smarts, abbreviation, full_name)
_CUSTOM_DEPROTECTIONS: tuple[rdDeprotect.DeprotectData, ...] = (
    # ── Thiol (rdDeprotect has none) ──
    rdDeprotect.DeprotectData(
        "thiol",
        "c1ccc(C([S;H0:1])(c2ccccc2)c2ccccc2)cc1>>[S;H1:1]",
        "Trt",
        "trityl_thiol",
    ),
    rdDeprotect.DeprotectData(
        "thiol",
        "[S;H0:1][C;H2]NC(=O)[C;H3]>>[S;H1:1]",
        "Acm",
        "acetamidomethyl_thiol",
    ),
    rdDeprotect.DeprotectData(
        "thiol",
        "[S;H0:1]SC(C)(C)C>>[S;H1:1]",
        "StBu",
        "tert-butylthio",
    ),
    rdDeprotect.DeprotectData(
        "thiol",
        "COc1ccc(C[S;H0:1])cc1>>[S;H1:1]",
        "PMB",
        "para-methoxybenzyl_thiol",
    ),
    # ── Carboxylic acid (ester-as-protection, rdDeprotect has none) ──
    # The carbonyl C must carry a carbon, so carbamates (Boc/Cbz, also on
    # aromatic N) and carbonates are not turned into N-COOH / carbonic acid.
    rdDeprotect.DeprotectData(
        "acid",
        "[C;$(C(=O)[#6]):2][O;H0;R0:1][C;R0]([C;H3])([C;H3])[C;H3]>>[C:2][O;H1:1]",
        "tBu",
        "tert-butyl_ester",
    ),
    rdDeprotect.DeprotectData(
        "acid",
        "[C;$(C(=O)[#6]):2][O;H0;R0:1][C;H3;R0]>>[C:2][O;H1:1]",
        "Me",
        "methyl_ester",
    ),
    rdDeprotect.DeprotectData(
        "acid",
        "[C;$(C(=O)[#6]):2][O;H0;R0:1][C;H2;R0][C;H3]>>[C:2][O;H1:1]",
        "Et",
        "ethyl_ester",
    ),
    rdDeprotect.DeprotectData(
        "acid",
        "[C;$(C(=O)[#6]):2][O;H0;R0:1][C;H2;R0]c1[c;H1][c;H1][c;H1][c;H1][c;H1]1>>[C:2][O;H1:1]",
        "Bn",
        "benzyl_ester",
    ),
    # ── Amine (additional, rdDeprotect already covers Boc/Fmoc/Cbz/Bn/…) ──
    rdDeprotect.DeprotectData(
        "amine",
        "[NX3;H0,H1:1]C(=O)OCC=C>>[N:1]",
        "Alloc",
        "allyloxycarbonyl",
    ),
    rdDeprotect.DeprotectData(
        "amine",
        "[O-][N+](=O)c1ccccc1S(=O)(=O)[NX3;H0,H1:1]>>[N:1]",
        "Ns",
        "2-nitrobenzenesulfonyl",
    ),
    rdDeprotect.DeprotectData(
        "amine",
        "[NX3;H0,H1:1]C(=O)OCC(Cl)(Cl)Cl>>[N:1]",
        "Troc",
        "2,2,2-trichloroethoxycarbonyl",
    ),
    # ── Aromatic ring N (azoles, indoles): restore the N-H ──
    # RDKit's SEM rule ([#7:1]...>>[#7:1]) leaves the ring N without its H
    # (c1cnnc1, not a valid molecule), and its Boc/Cbz/Ts/Fmoc rules only
    # match aliphatic N; these run first and give the [nH] heterocycle.
    rdDeprotect.DeprotectData(
        "amine",
        "[n:1][C;H2]O[C;H2][C;H2][Si]([C;H3])([C;H3])[C;H3]>>[nH:1]",
        "SEM",
        "trimethylsilylethoxymethyl_aromatic_N",
    ),
    rdDeprotect.DeprotectData(
        "amine",
        "[n:1]C(=O)OC([C;H3])([C;H3])[C;H3]>>[nH:1]",
        "Boc",
        "tert-butyloxycarbonyl_aromatic_N",
    ),
    rdDeprotect.DeprotectData(
        "amine",
        "[n:1]C(=O)O[C;H2]c1[c;H1][c;H1][c;H1][c;H1][c;H1]1>>[nH:1]",
        "Cbz",
        "carbobenzyloxy_aromatic_N",
    ),
    rdDeprotect.DeprotectData(
        "amine",
        "[n:1]S(=O)(=O)c1[c;H1][c;H1]c([C;H3])[c;H1][c;H1]1>>[nH:1]",
        "Ts",
        "tosyl_aromatic_N",
    ),
    rdDeprotect.DeprotectData(
        "amine",
        "[n:1]C(=O)O[C;H2][C;H1]1c2ccccc2-c2ccccc21>>[nH:1]",
        "Fmoc",
        "9-fluorenylmethyloxycarbonyl_aromatic_N",
    ),
    rdDeprotect.DeprotectData(
        "amine",
        "[n:1]C(=O)O[C;H2]C=C>>[nH:1]",
        "Alloc",
        "allyloxycarbonyl_aromatic_N",
    ),
    rdDeprotect.DeprotectData(
        "amine",
        "[n:1]C(=O)O[C;H2]C(Cl)(Cl)Cl>>[nH:1]",
        "Troc",
        "2,2,2-trichloroethoxycarbonyl_aromatic_N",
    ),
    rdDeprotect.DeprotectData(
        "amine",
        "[n:1]C(c1ccccc1)(c1ccccc1)c1ccccc1>>[nH:1]",
        "Trt",
        "trityl_aromatic_N",
    ),
    # Neutral ring N not next to a C=O/C=S (so N-substituted pyridones,
    # uracils and quinazolinediones are kept).
    rdDeprotect.DeprotectData(
        "amine",
        "[n;+0;!$(n:c=[O,S]):1][C;H1;R1]1[C;H2][C;H2][C;H2][C;H2]O1>>[nH:1]",
        "THP",
        "tetrahydropyranyl_aromatic_N",
    ),
    # ── Alcohol (additional) ──
    rdDeprotect.DeprotectData(
        "alcohol",
        "CC(C)([Si](c1ccccc1)(c1ccccc1)[O;H0:1])C>>[O;H1:1]",
        "TBDPS",
        "tert-butyldiphenylsilyl",
    ),
    # Skips allyl carbamates, so Alloc on aromatic N does not become N-COOH.
    rdDeprotect.DeprotectData(
        "alcohol",
        "[O;H0;R0;!$(OC(=O)[#7]):1][C;H2;R0]C=C>>[O;H1:1]",
        "Allyl",
        "allyl_ether",
    ),
)

# Opt-in custom rules (``include_aromatic_n_alkyl=True``): N-benzyl,
# N-para-methoxybenzyl and N-methoxymethyl on aromatic ring N.  Off by default
# because the bundled ``sn2_nheterocycle`` reaction makes exactly these
# N-alkyl azoles from benzyl, PMB and MOM halides, and in building blocks an
# N-benzyl azole is often a permanent substituent.
_AROMATIC_N_ALKYL_DEPROTECTIONS: tuple[rdDeprotect.DeprotectData, ...] = (
    rdDeprotect.DeprotectData(
        "amine",
        "[n;+0;!$(n:c=[O,S]):1][C;H2]c1[c;H1][c;H1]c(O[C;H3])[c;H1][c;H1]1>>[nH:1]",
        "PMB",
        "para-methoxybenzyl_aromatic_N",
    ),
    rdDeprotect.DeprotectData(
        "amine",
        "[n;+0;!$(n:c=[O,S]):1][C;H2]c1[c;H1][c;H1][c;H1][c;H1][c;H1]1>>[nH:1]",
        "Bn",
        "benzyl_aromatic_N",
    ),
    rdDeprotect.DeprotectData(
        "amine",
        "[n;+0;!$(n:c=[O,S]):1][C;H2]O[C;H3]>>[nH:1]",
        "MOM",
        "methoxymethyl_aromatic_N",
    ),
)

#: Full names of the opt-in aromatic-N alkyl rules (``include_aromatic_n_alkyl``).
AROMATIC_N_ALKYL_RULES: frozenset[str] = frozenset(
    d.full_name for d in _AROMATIC_N_ALKYL_DEPROTECTIONS
)

# Built-in rules, as (deprotection_class, abbreviation), whose "protecting group"
# is an ordinary amide: N-acetyl and N-benzoyl.  Applied after enumeration they
# would cleave amide bonds that the reaction has just formed.
N_ACYL_RULES: frozenset[tuple[str, str]] = frozenset({("amine", "Ac"), ("amine", "Bz")})

# Built-in N-para-methoxyphenyl (PMP) amine rule.  Applied after enumeration it
# would remove the 4-methoxyphenyl group of p-anisidine products (C-N bonds
# formed by SNAr, Buchwald-Hartwig, reductive amination, ...).
PMP_RULES: frozenset[tuple[str, str]] = frozenset({("amine", "PMP")})

# Built-in Acetal/Ketal rule (RDKit's abbreviation is spelled "Acetyl/Ketal").
# Its product keeps one C-O single bond, so it gives an alcohol instead of the
# carbonyl, and it opens permanent ketal rings (benzodioxoles, spiroketals,
# acetonides), sometimes keeping the wrong fragment.
ACETAL_KETAL_RULES: frozenset[tuple[str, str]] = frozenset({("carbonyl", "Acetyl/Ketal")})


def get_deprotections(
    include_custom: bool = True,
    include_n_acyl: bool = False,
    include_pmp: bool = False,
    include_aromatic_n_alkyl: bool = False,
    include_acetal_ketal: bool = False,
) -> list[rdDeprotect.DeprotectData]:
    """Return the deprotection rules used by :func:`deprotect_smiles`.

    The list starts with the 22 rxnpipeline custom rules (when
    *include_custom* is True), then the 3 opt-in aromatic-N alkyl rules
    (when *include_aromatic_n_alkyl* is True), then the RDKit built-in rules.
    Custom rules run first so that multi-step protecting groups (e.g. Acm)
    are removed before a built-in rule can partially match them.

    Parameters
    ----------
    include_custom : bool, default True
        Prepend the rxnpipeline custom rules.
    include_n_acyl : bool, default False
        Keep RDKit's N-acetyl and N-benzoyl amine rules (:data:`N_ACYL_RULES`).
        They are off by default because they also remove amides formed by
        the enumerated reaction, e.g. ``amide_coupling`` with acetic or
        benzoic acids.  Turn them on only when such groups really are
        protecting groups to remove.
    include_pmp : bool, default False
        Keep RDKit's N-para-methoxyphenyl amine rule (:data:`PMP_RULES`).
        It is off by default because it also removes the 4-methoxyphenyl
        group of products made from p-anisidine and other
        N-(4-methoxyphenyl) amines.  Turn it on only when PMP really is a
        protecting group to remove.
    include_aromatic_n_alkyl : bool, default False
        Add the rxnpipeline rules that remove benzyl (Bn),
        para-methoxybenzyl (PMB) and methoxymethyl (MOM) from aromatic ring
        nitrogens (:data:`AROMATIC_N_ALKYL_RULES`).  They are off by default
        because they also undo ``sn2_nheterocycle`` products made from
        benzyl, PMB and MOM halides, and N-benzyl azoles in building blocks
        are often permanent.  Ignored when *include_custom* is False.
    include_acetal_ketal : bool, default False
        Keep RDKit's Acetal/Ketal rule (:data:`ACETAL_KETAL_RULES`).  It is
        off by default because it gives an alcohol instead of the carbonyl
        and opens ketals that are permanent ring systems, e.g.
        2,2-dimethyl-1,3-benzodioxole and acetonide acids become
        ``CC(C)O``.

    Returns
    -------
    list[rdDeprotect.DeprotectData]
        21 built-in rules by default, plus 2 with ``include_n_acyl=True``,
        1 with ``include_pmp=True`` and 1 with ``include_acetal_ketal=True``
        (25 with all three); plus 22 custom rules when *include_custom* is
        True, and 3 more with ``include_aromatic_n_alkyl=True``.
    """
    excluded: set[tuple[str, str]] = set()
    if not include_n_acyl:
        excluded |= N_ACYL_RULES
    if not include_pmp:
        excluded |= PMP_RULES
    if not include_acetal_ketal:
        excluded |= ACETAL_KETAL_RULES
    builtin = [
        d
        for d in rdDeprotect.GetDeprotections()
        if (d.deprotection_class, d.abbreviation) not in excluded
    ]
    if not include_custom:
        return builtin
    # Custom rules first: e.g. Acm (thiol) must fire before the built-in Ac
    # (acetamide amine) rule, when that rule is enabled, which would strip the
    # NHC(=O)CH3 part of the Acm group and leave an unrecognised S-CH2-NH2
    # fragment.
    optional = list(_AROMATIC_N_ALKYL_DEPROTECTIONS) if include_aromatic_n_alkyl else []
    return list(_CUSTOM_DEPROTECTIONS) + optional + builtin


def deprotect_smiles(
    smiles: str,
    deprotections: Sequence[rdDeprotect.DeprotectData] | None = None,
) -> str | None:
    """Remove protecting groups from a SMILES string.

    Intended as a **post-enumeration** step: run reactions on the protected
    building blocks, then call this on each product SMILES to unmask the
    functional groups.

    Uses the RDKit ``rdDeprotect`` module with the built-in rules plus
    rxnpipeline's custom rules for thiol, carboxylic-acid ester, additional
    amine and additional alcohol protecting groups.  By default, N-acetyl
    and N-benzoyl amides and N-para-methoxyphenyl (PMP) amines are not
    cleaved (see :func:`get_deprotections`).

    Parameters
    ----------
    smiles : str
        Input SMILES string.
    deprotections : sequence of DeprotectData, optional
        Rule set to apply.  *None* (default) uses :func:`get_deprotections`
        with its defaults.

    Returns
    -------
    str or None
        Canonical SMILES with protecting groups removed, or None (with a
        warning) if the input cannot be parsed or the deprotected structure
        is not a valid molecule, e.g. a ring nitrogen left without its
        hydrogen by RDKit's SEM rule (``c1cnnc1`` from SEM-pyrazole).
    """
    if not smiles:
        return None
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        logger.warning("Could not parse SMILES for deprotection: %s", smiles)
        return None
    if deprotections is None:
        deprotections = get_deprotections()
    try:
        mol = rdDeprotect.Deprotect(mol, deprotections)
        out = Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True)
    except Exception as exc:  # RDKit errors are untyped; logged with the SMILES, never silent
        logger.warning("Deprotection of %s failed: %s", smiles, _exc_text(exc))
        return None
    problem = _smiles_problem(out)
    if problem:
        logger.warning("Deprotection of %s gave an invalid molecule %s (%s)", smiles, out, problem)
        return None
    return out


# ---------------------------------------------------------------------------
# Pre-deprotection capping helpers for ``react(deprotect=True)``
# ---------------------------------------------------------------------------
# Atomic number of the inert cap atom.  Xe is a noble gas that never appears
# in organic reaction SMARTS, so it blocks the capped site from reacting.
_CAP_Z = 54  # Xe


def _predeprotect_and_cap(
    smiles: str,
    rules: Sequence[rdDeprotect.DeprotectData],
) -> str:
    """Deprotect *smiles* and cap every freed site with ``[Xe]``.

    Uses isotope tags to track atoms through ``rdDeprotect.Deprotect``:
    atoms whose total-H count increases are deprotection sites, and one
    hydrogen on each site is replaced by a single-bonded xenon.

    Returns the original *smiles* unchanged when no rule fires, or (with a
    warning) when the deprotected structure is not a valid molecule, e.g.
    RDKit's opt-in Acetal/Ketal rule opening a 2-alkoxychromane breaks the benzene
    ring (``non-ring atom marked aromatic``); :func:`deprotect_smiles`
    rejects the same structures.  An unparseable *smiles*, or an RDKit error
    while deprotecting or capping, is logged with the SMILES and *smiles* is
    returned unchanged.  Stereochemistry (R/S and E/Z) is preserved.
    """
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        logger.warning("Could not parse SMILES for pre-deprotection, kept as is: %s", smiles)
        return smiles
    try:
        return _deprotect_and_cap_mol(smiles, mol, rules)
    except Exception as exc:  # RDKit errors are untyped; logged with the SMILES, never silent
        logger.warning(
            "Pre-deprotection of %s failed (%s); kept it protected", smiles, _exc_text(exc)
        )
        return smiles


def _deprotect_and_cap_mol(
    smiles: str, mol: Chem.Mol, rules: Sequence[rdDeprotect.DeprotectData]
) -> str:
    """Body of :func:`_predeprotect_and_cap` for the parsed *mol* of *smiles*."""
    # Tag every heavy atom so we can compare H counts after deprotection.
    rw = Chem.RWMol(mol)
    for atom in rw.GetAtoms():
        atom.SetIsotope(atom.GetIdx() + 1)
    Chem.SanitizeMol(rw)

    dp = rdDeprotect.Deprotect(rw, rules)

    orig_h: dict[int, int] = {
        a.GetIsotope(): a.GetTotalNumHs() for a in rw.GetAtoms() if a.GetIsotope()
    }
    dp_h: dict[int, int] = {
        a.GetIsotope(): a.GetTotalNumHs() for a in dp.GetAtoms() if a.GetIsotope()
    }

    # Collect sites BEFORE mutating the molecule (avoid size-changed errors).
    sites: list[tuple[int, int]] = []  # (atom_idx_in_dp, n_gained)
    for atom in dp.GetAtoms():
        iso = atom.GetIsotope()
        if iso and dp_h.get(iso, 0) > orig_h.get(iso, 0):
            sites.append((atom.GetIdx(), dp_h[iso] - orig_h[iso]))

    if not sites:
        return smiles  # nothing was deprotected

    problem = _smiles_problem(Chem.MolToSmiles(dp))
    if problem:
        logger.warning(
            "Deprotection of %s gave an invalid molecule (%s); kept it protected",
            smiles,
            problem,
        )
        return smiles

    rw2 = Chem.RWMol(dp)
    for idx, n_gained in sites:
        atom = rw2.GetAtomWithIdx(idx)
        for _ in range(n_gained):
            expl = atom.GetNumExplicitHs()
            impl = atom.GetTotalNumHs() - expl
            if impl > 0:
                atom.SetNoImplicit(True)
                atom.SetNumExplicitHs(expl + impl - 1)
            else:
                atom.SetNumExplicitHs(max(0, expl - 1))
            xe_idx = rw2.AddAtom(Chem.Atom(_CAP_Z))
            rw2.AddBond(idx, xe_idx, Chem.BondType.SINGLE)

    # Strip isotope tags.
    for atom in rw2.GetAtoms():
        atom.SetIsotope(0)

    Chem.SanitizeMol(rw2)
    return Chem.MolToSmiles(rw2, canonical=True, isomericSmiles=True)


def _uncap_smiles(smiles: str) -> str:
    """Remove every ``[Xe]`` cap atom and restore the hydrogen it replaced.

    Raises ``ValueError`` naming *smiles* when it cannot be parsed or the
    uncapped structure is not a valid molecule.
    """
    if "Xe" not in smiles:
        return smiles  # nothing capped
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"cannot uncap {smiles!r}: {_smiles_problem(smiles)}")
    try:
        return _uncap_mol(mol)
    except Exception as exc:  # RDKit errors are untyped; re-raised with the SMILES
        raise ValueError(f"cannot uncap {smiles!r}: {_exc_text(exc)}") from exc


def _uncap_mol(mol: Chem.Mol) -> str:
    """Body of :func:`_uncap_smiles` for a parsed molecule."""
    rw = Chem.RWMol(mol)
    to_remove: list[int] = []
    for atom in rw.GetAtoms():
        if atom.GetAtomicNum() == _CAP_Z:
            to_remove.append(atom.GetIdx())
            for nbr in atom.GetNeighbors():
                nbr.SetNumExplicitHs(nbr.GetNumExplicitHs() + 1)
    for idx in sorted(to_remove, reverse=True):
        rw.RemoveAtom(idx)
    Chem.SanitizeMol(rw)
    return Chem.MolToSmiles(rw, canonical=True, isomericSmiles=True)


__all__ = [
    "AROMATIC_N_ALKYL_RULES",
    "N_ACYL_RULES",
    "PMP_RULES",
    "ACETAL_KETAL_RULES",
    "deprotect_smiles",
    "get_deprotections",
]

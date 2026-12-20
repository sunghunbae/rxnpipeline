# Copyright 2026 Sung-Hun Bae
# SPDX-License-Identifier: Apache-2.0
#
# Part of rxnpipeline, an add-on to smartreact (https://github.com/MolecularAI/smartreact).
# See NOTICE.
"""In-silico removal of common protecting groups from SMILES.

Use :func:`deprotect_smiles` as a **post-enumeration** step: enumerate
reactions with the protected building blocks (the protecting groups survive
the reaction conditions), then strip the protecting groups from the products.

The default rule set combines 22 of the 25 built-in RDKit ``rdDeprotect``
rules with 13 custom rules for thiol, carboxylic-acid ester, additional amine
and additional alcohol protecting groups that are common in vendor catalogues.

Three built-in amine rules are left out by default because, after
enumeration, they cannot tell a protecting group from a bond that the
reaction has just formed:

* N-acetyl (``Ac``) and N-benzoyl (``Bz``) would undo ``amide_coupling``
  products made from acetic or benzoic acids (``CCNC(C)=O`` would become
  ``CCN``).  Use ``get_deprotections(include_n_acyl=True)`` to get them back.
* N-para-methoxyphenyl (``PMP``) would strip the aryl group from products of
  p-anisidine and other N-(4-methoxyphenyl) amines, e.g. after ``snar_amine``
  or Buchwald-Hartwig amination (``COc1ccc(Nc2ccccn2)cc1`` would become
  ``Nc1ccccn1``).  Use ``get_deprotections(include_pmp=True)`` to get it back.

In building blocks these groups are also usually permanent substituents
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
    rdDeprotect.DeprotectData(
        "acid",
        "[C;$(C=O);!$(C(=O)N):2][O;H0;R0:1][C;R0]([C;H3])([C;H3])[C;H3]>>[C:2][O;H1:1]",
        "tBu",
        "tert-butyl_ester",
    ),
    rdDeprotect.DeprotectData(
        "acid",
        "[C;$(C=O);!$(C(=O)N):2][O;H0;R0:1][C;H3;R0]>>[C:2][O;H1:1]",
        "Me",
        "methyl_ester",
    ),
    rdDeprotect.DeprotectData(
        "acid",
        "[C;$(C=O);!$(C(=O)N):2][O;H0;R0:1][C;H2;R0][C;H3]>>[C:2][O;H1:1]",
        "Et",
        "ethyl_ester",
    ),
    rdDeprotect.DeprotectData(
        "acid",
        "[C;$(C=O);!$(C(=O)N):2][O;H0;R0:1][C;H2;R0]c1[c;H1][c;H1][c;H1][c;H1][c;H1]1>>[C:2][O;H1:1]",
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
    # ── Alcohol (additional) ──
    rdDeprotect.DeprotectData(
        "alcohol",
        "CC(C)([Si](c1ccccc1)(c1ccccc1)[O;H0:1])C>>[O;H1:1]",
        "TBDPS",
        "tert-butyldiphenylsilyl",
    ),
    rdDeprotect.DeprotectData(
        "alcohol",
        "[O;H0;R0:1][C;H2;R0]C=C>>[O;H1:1]",
        "Allyl",
        "allyl_ether",
    ),
)

# Built-in rules, as (deprotection_class, abbreviation), whose "protecting group"
# is an ordinary amide: N-acetyl and N-benzoyl.  Applied after enumeration they
# would cleave amide bonds that the reaction has just formed.
N_ACYL_RULES: frozenset[tuple[str, str]] = frozenset({("amine", "Ac"), ("amine", "Bz")})

# Built-in N-para-methoxyphenyl (PMP) amine rule.  Applied after enumeration it
# would remove the 4-methoxyphenyl group of p-anisidine products (C-N bonds
# formed by SNAr, Buchwald-Hartwig, reductive amination, ...).
PMP_RULES: frozenset[tuple[str, str]] = frozenset({("amine", "PMP")})


def get_deprotections(
    include_custom: bool = True,
    include_n_acyl: bool = False,
    include_pmp: bool = False,
) -> list[rdDeprotect.DeprotectData]:
    """Return the deprotection rules used by :func:`deprotect_smiles`.

    The list starts with the 13 rxnpipeline custom rules (when
    *include_custom* is True), followed by the RDKit built-in rules.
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

    Returns
    -------
    list[rdDeprotect.DeprotectData]
        22 built-in rules by default, plus 2 with ``include_n_acyl=True``
        and 1 with ``include_pmp=True`` (25 with both); plus 13 custom rules
        when *include_custom* is True.
    """
    excluded: set[tuple[str, str]] = set()
    if not include_n_acyl:
        excluded |= N_ACYL_RULES
    if not include_pmp:
        excluded |= PMP_RULES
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
    return list(_CUSTOM_DEPROTECTIONS) + builtin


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
        Canonical SMILES with protecting groups removed,
        or None if the input cannot be parsed.
    """
    if not smiles:
        return None
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        logger.warning("Could not parse SMILES for deprotection: %s", smiles)
        return None
    if deprotections is None:
        deprotections = get_deprotections()
    mol = rdDeprotect.Deprotect(mol, deprotections)
    return Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True)


__all__ = ["N_ACYL_RULES", "PMP_RULES", "deprotect_smiles", "get_deprotections"]

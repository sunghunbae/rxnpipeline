"""Tests for rxnpipeline.deprotection (post-enumeration protecting-group removal)."""

import pytest
from rdkit import Chem
from smartreact import ReactionEnumerator

from rxnpipeline import deprotect_smiles, get_deprotections


def canon(smi: str) -> str:
    return Chem.CanonSmiles(smi)


# ── get_deprotections ──────────────────────────────────────────────────────


def test_get_deprotections_includes_builtin_and_custom():
    full = get_deprotections(include_custom=True)
    builtin_only = get_deprotections(include_custom=False)
    assert len(builtin_only) == 21  # 25 built-in minus N-Ac, N-Bz, N-PMP and Acetal/Ketal
    assert len(full) == 22 + 21
    # Custom rules first (for ordering), built-in after.
    for a, b in zip(full[22:], builtin_only, strict=True):
        assert a.abbreviation == b.abbreviation


# Ketals the built-in Acetal/Ketal rule damages: an alcohol instead of the
# ketone, or the wrong fragment kept (the acid is lost).
KETAL_CASES = [
    ("O=C(O)C1CCC2(CC1)OCCO2", "O=C(O)C1CCC(O)CC1"),  # ethylene ketal -> alcohol
    ("CC1(C)Oc2ccc(C(=O)O)cc2O1", "CC(C)O"),  # 2,2-dimethylbenzodioxole acid
    ("CC1(C)OCC(CC(=O)O)O1", "CC(C)O"),  # acetonide acid
]


@pytest.mark.parametrize(("ketal", "damaged"), KETAL_CASES)
def test_acetal_ketal_rule_is_opt_in(ketal, damaged):
    from rxnpipeline import ACETAL_KETAL_RULES

    def keys(rules):
        return {(d.deprotection_class, d.abbreviation) for d in rules}

    assert {("carbonyl", "Acetyl/Ketal")} == ACETAL_KETAL_RULES  # RDKit's spelling
    assert not keys(get_deprotections()) & ACETAL_KETAL_RULES
    assert not keys(get_deprotections(include_custom=False)) & ACETAL_KETAL_RULES
    opted_in = get_deprotections(include_acetal_ketal=True)
    assert keys(opted_in) >= ACETAL_KETAL_RULES
    assert len(opted_in) == len(get_deprotections()) + 1
    # default: the ketal is left alone; opted in: RDKit's rule damages it
    assert deprotect_smiles(ketal) == canon(ketal)
    assert deprotect_smiles(ketal, opted_in) == canon(damaged)


def test_n_acyl_rules_excluded_by_default_and_opt_in():
    from rdkit.Chem import rdDeprotect

    from rxnpipeline.deprotection import N_ACYL_RULES

    def keys(rules):
        return {(d.deprotection_class, d.abbreviation) for d in rules}

    assert {("amine", "Ac"), ("amine", "Bz")} == N_ACYL_RULES
    assert not keys(get_deprotections()) & N_ACYL_RULES
    with_acyl = get_deprotections(include_custom=False, include_n_acyl=True)
    assert len(with_acyl) == 23
    assert keys(with_acyl) >= N_ACYL_RULES
    everything = get_deprotections(
        include_custom=False, include_n_acyl=True, include_pmp=True, include_acetal_ketal=True
    )
    assert len(everything) == len(rdDeprotect.GetDeprotections()) == 25
    # O-acyl (ester) rules with the same abbreviations are kept
    assert {("alcohol", "Ac"), ("alcohol", "Bz")} <= keys(get_deprotections())


@pytest.mark.parametrize(
    "amide",
    [
        "CCNC(C)=O",  # N-ethylacetamide
        "CCNC(=O)c1ccccc1",  # N-ethylbenzamide
        "CC(=O)N1CCNCC1",  # tertiary acetamide
        "O=C(c1ccccc1)N1CCCC1",  # tertiary benzamide
    ],
)
def test_default_rules_keep_n_acyl_amides(amide):
    assert canon(deprotect_smiles(amide)) == canon(amide)
    # still cleaved when explicitly requested
    assert canon(deprotect_smiles(amide, get_deprotections(include_n_acyl=True))) != canon(amide)


def test_pmp_rule_excluded_by_default_and_opt_in():
    from rxnpipeline.deprotection import N_ACYL_RULES, PMP_RULES

    def keys(rules):
        return {(d.deprotection_class, d.abbreviation) for d in rules}

    assert {("amine", "PMP")} == PMP_RULES
    assert not keys(get_deprotections()) & PMP_RULES
    with_pmp = get_deprotections(include_custom=False, include_pmp=True)
    assert len(with_pmp) == 22
    assert keys(with_pmp) >= PMP_RULES
    assert not keys(with_pmp) & N_ACYL_RULES  # the two flags are independent
    # PMB (4-methoxybenzyl) rules are not affected
    assert {("thiol", "PMB"), ("alcohol", "PMB")} <= keys(get_deprotections())


@pytest.mark.parametrize(
    ("smiles", "cleaved"),
    [
        ("COc1ccc(Nc2ccccn2)cc1", "Nc1ccccn1"),  # SNAr / Buchwald product of p-anisidine
        ("COc1ccc(NCC2CCCCC2)cc1", "NCC1CCCCC1"),  # reductive amination product
        ("COc1ccc(N2CCCC2)cc1", "C1CCNC1"),  # tertiary N-aryl amine
    ],
)
def test_default_rules_keep_n_pmp_amines(smiles, cleaved):
    assert canon(deprotect_smiles(smiles)) == canon(smiles)
    # still cleaved when explicitly requested
    assert canon(deprotect_smiles(smiles, get_deprotections(include_pmp=True))) == canon(cleaved)


def test_boc_removed_next_to_pmp_amine():
    """A real protecting group is still removed while the PMP amine is kept."""
    assert canon(deprotect_smiles("COc1ccc(N2CCN(C(=O)OC(C)(C)C)CC2)cc1")) == canon(
        "COc1ccc(N2CCNCC2)cc1"
    )


def test_boc_removed_next_to_acetamide():
    """A real protecting group is still removed while the amide is kept."""
    assert canon(deprotect_smiles("CC(=O)N1CCN(C(=O)OC(C)(C)C)CC1")) == canon("CC(=O)N1CCNCC1")


def test_post_enumeration_amide_coupling_keeps_amide():
    with ReactionEnumerator(reaction_list=["amide_coupling"], n_cores=1) as enumerator:
        results = enumerator.enumerate_pair("CC(=O)O", "CC(C)(C)OC(=O)N1CCNCC1")
    products = {p for r in results for p in r.products}
    assert products
    assert {canon(deprotect_smiles(p)) for p in products} == {canon("CC(=O)N1CCNCC1")}


def test_custom_classes_cover_thiol_acid_amine_alcohol():
    custom = get_deprotections(include_custom=True)[:22]
    classes = {d.deprotection_class for d in custom}
    assert classes == {"thiol", "acid", "amine", "alcohol"}


# ── Built-in deprotections (rdDeprotect) ───────────────────────────────────


@pytest.mark.parametrize(
    "protected, expected",
    [
        ("O=C(OC(C)(C)C)Nc1ccc(Br)nc1", "Nc1ccc(Br)nc1"),  # Boc
        ("O=C(O)CNC(=O)OCC1c2ccccc2-c2ccccc21", "NCC(=O)O"),  # Fmoc
        ("O=C(O)C(C)NC(=O)OCc1ccccc1", "CC(N)C(=O)O"),  # Cbz
        ("CC(C)([Si](C)(C)Oc1ccccc1)C", "Oc1ccccc1"),  # TBDMS
    ],
)
def test_builtin_deprotections(protected, expected):
    assert canon(deprotect_smiles(protected)) == canon(expected)


# ── Custom thiol rules ─────────────────────────────────────────────────────


@pytest.mark.parametrize(
    "label, protected, expected",
    [
        ("Trt", "NC(CSC(c1ccccc1)(c1ccccc1)c1ccccc1)C(=O)O", "NC(CS)C(=O)O"),
        ("Acm", "NC(CSCNC(C)=O)C(=O)O", "NC(CS)C(=O)O"),
        ("StBu", "NC(CSSC(C)(C)C)C(=O)O", "NC(CS)C(=O)O"),
        ("PMB", "NC(CSCc1ccc(OC)cc1)C(=O)O", "NC(CS)C(=O)O"),
    ],
)
def test_thiol_deprotections(label, protected, expected):
    assert canon(deprotect_smiles(protected)) == canon(expected), label


# ── Custom carboxylic acid rules ───────────────────────────────────────────


@pytest.mark.parametrize(
    "label, protected, expected",
    [
        ("tBu", "CC(C)(C)OC(=O)c1ccc(Br)cc1", "O=C(O)c1ccc(Br)cc1"),
        ("Me", "COC(=O)c1ccc(N)cc1", "Nc1ccc(C(=O)O)cc1"),
        ("Et", "CCOC(=O)c1ccc(Br)cc1", "O=C(O)c1ccc(Br)cc1"),
        ("Bn", "O=C(OCc1ccccc1)c1ccc(Br)cc1", "O=C(O)c1ccc(Br)cc1"),
    ],
)
def test_acid_deprotections(label, protected, expected):
    assert canon(deprotect_smiles(protected)) == canon(expected), label


# ── Custom additional amine / alcohol rules ────────────────────────────────


@pytest.mark.parametrize(
    "label, protected, expected",
    [
        ("Alloc", "C=CCOC(=O)Nc1ccc(Br)cc1", "Nc1ccc(Br)cc1"),
        ("Ns", "O=[N+]([O-])c1ccccc1S(=O)(=O)Nc1ccc(Br)cc1", "Nc1ccc(Br)cc1"),
        ("Troc", "O=C(Nc1ccc(Br)cc1)OCC(Cl)(Cl)Cl", "Nc1ccc(Br)cc1"),
        ("TBDPS", "CC(C)(C)[Si](Oc1ccc(Br)cc1)(c1ccccc1)c1ccccc1", "Oc1ccc(Br)cc1"),
        ("Allyl", "C=CCOc1ccc(Br)cc1", "Oc1ccc(Br)cc1"),
    ],
)
def test_additional_amine_alcohol(label, protected, expected):
    assert canon(deprotect_smiles(protected)) == canon(expected), label


# ── Edge cases ─────────────────────────────────────────────────────────────


def test_deprotect_smiles_no_groups():
    """Molecule without protecting groups passes through unchanged."""
    smi = "c1ccc(Br)cc1"
    assert canon(deprotect_smiles(smi)) == canon(smi)


def test_deprotect_smiles_bad_input():
    assert deprotect_smiles("") is None
    assert deprotect_smiles("NOT_A_SMILES") is None


def test_deprotect_smiles_custom_rules_only():
    """Pass only the built-in rules → thiol Trt is NOT removed."""
    protected = "NC(CSC(c1ccccc1)(c1ccccc1)c1ccccc1)C(=O)O"
    result = deprotect_smiles(protected, deprotections=get_deprotections(include_custom=False))
    assert canon(result) == canon(protected)  # unchanged


# ── Post-enumeration workflow ─────────────────────────────────────────


def test_post_enumeration_deprotect():
    """Suzuki on a Boc-protected amine; deprotect the product afterwards."""
    boc_bromine = "O=C(OC(C)(C)C)Nc1ccc(Br)nc1"
    boronic_acid = "c1ccc(B(O)O)cc1"
    with ReactionEnumerator(n_cores=1) as enumerator:
        results = enumerator.enumerate_pair(boc_bromine, boronic_acid)
    # At least one product from suzuki (Boc stays on during reaction)
    assert results, "Expected at least one enumeration product"
    product_smi = results[0].products[0]
    # Post-enumeration deprotection strips the Boc
    deprotected = deprotect_smiles(product_smi)
    assert deprotected is not None
    mol = Chem.MolFromSmiles(deprotected)
    # Free amine should be present, Boc tert-butyl should be gone
    assert mol.HasSubstructMatch(Chem.MolFromSmarts("[NH2]"))
    assert not mol.HasSubstructMatch(Chem.MolFromSmarts("C(=O)OC(C)(C)C")), (
        "Boc should be removed post-enumeration"
    )


@pytest.mark.parametrize(
    "protected, expected",
    [
        ("C[Si](C)(C)CCOCn1cccn1", "c1cn[nH]c1"),  # SEM-pyrazole
        ("C[Si](C)(C)CCOCn1ncc2ccccc21", "c1ccc2[nH]ncc2c1"),  # SEM-indazole
        ("C[Si](C)(C)CCOCn1ccc2cccnc21", "c1cnc2[nH]ccc2c1"),  # SEM-7-azaindole
        ("CC(C)(C)OC(=O)n1ccc2ccccc21", "c1ccc2[nH]ccc2c1"),  # Boc-indole
        ("CC(C)(C)OC(=O)n1ccnc1", "c1c[nH]cn1"),  # Boc-imidazole
        ("CC(C)(C)OC(=O)n1cccn1", "c1cn[nH]c1"),  # Boc-pyrazole
        ("CC(C)(C)OC(=O)n1cnc2ccccc21", "c1ccc2[nH]cnc2c1"),  # Boc-benzimidazole
        ("O=C(OCc1ccccc1)n1ccc2ccccc21", "c1ccc2[nH]ccc2c1"),  # Cbz-indole
        ("O=C(OCc1ccccc1)n1cccn1", "c1cn[nH]c1"),  # Cbz-pyrazole
        ("Cc1ccc(S(=O)(=O)n2ccc3ccccc32)cc1", "c1ccc2[nH]ccc2c1"),  # Ts-indole
        ("Cc1ccc(S(=O)(=O)n2cccc2)cc1", "c1cc[nH]c1"),  # Ts-pyrrole
        ("Cc1ccc(S(=O)(=O)n2ccnc2)cc1", "c1c[nH]cn1"),  # Ts-imidazole
        ("Cc1ccc(S(=O)(=O)n2ccc3cccnc32)cc1", "c1cnc2[nH]ccc2c1"),  # Ts-7-azaindole
        ("O=C(OCC1c2ccccc2-c2ccccc21)n1ccc2ccccc21", "c1ccc2[nH]ccc2c1"),  # Fmoc-indole
        ("O=C(OCC1c2ccccc2-c2ccccc21)n1cccn1", "c1cn[nH]c1"),  # Fmoc-pyrazole
        # Ts on ring N and a methyl ester in one molecule
        ("COC(=O)c1ccc2c(c1)ccn2S(=O)(=O)c1ccc(C)cc1", "O=C(O)c1ccc2[nH]ccc2c1"),
        # phenylsulfonyl (not tosyl) on ring N is kept
        ("O=S(=O)(c1ccccc1)n1cccc1", "O=S(=O)(c1ccccc1)n1cccc1"),
        # Alloc on ring N is now removed by the aromatic-N Alloc rule
        ("C=CCOC(=O)n1ccc2ccccc21", "c1ccc2[nH]ccc2c1"),  # Alloc-indole
        ("C=CCOC(=O)n1cccn1", "c1cn[nH]c1"),  # Alloc-pyrazole
        ("C=CCOC(=O)n1ccnc1", "c1c[nH]cn1"),  # Alloc-imidazole
        # Troc on ring N removed by aromatic-N Troc rule
        ("O=C(OCC(Cl)(Cl)Cl)n1ccc2ccccc21", "c1ccc2[nH]ccc2c1"),  # Troc-indole
        ("O=C(OCC(Cl)(Cl)Cl)n1cccn1", "c1cn[nH]c1"),  # Troc-pyrazole
        # Trt on ring N removed by aromatic-N Trt rule
        ("c1ccc(C(c2ccccc2)(c2ccccc2)n2ccc3ccccc32)cc1", "c1ccc2[nH]ccc2c1"),  # Trt-indole
        ("c1ccc(C(c2ccccc2)(c2ccccc2)n2cccn2)cc1", "c1cn[nH]c1"),  # Trt-pyrazole
        ("c1ccc(C(c2ccccc2)(c2ccccc2)n2ccnc2)cc1", "c1c[nH]cn1"),  # Trt-imidazole
        ("c1ccc(C(c2ccccc2)(c2ccccc2)n2ccnn2)cc1", "c1c[nH]nn1"),  # Trt-triazole
        # THP on ring N removed by aromatic-N THP rule (on by default)
        ("c1cnn(C2CCCCO2)c1", "c1cn[nH]c1"),  # THP-pyrazole
        ("c1ccc2c(c1)cnn2C1CCCCO1", "c1ccc2[nH]ncc2c1"),  # THP-indazole
        ("c1ccc2c(c1)ncn2C1CCCCO1", "c1ccc2[nH]cnc2c1"),  # THP-benzimidazole
        ("c1nnn(C2CCCCO2)n1", "c1nn[nH]n1"),  # THP-tetrazole
        # Bn, PMB and MOM on ring N are opt-in: kept by default
        ("c1ccc(Cn2cccn2)cc1", "c1ccc(Cn2cccn2)cc1"),
        ("COc1ccc(Cn2cccn2)cc1", "COc1ccc(Cn2cccn2)cc1"),
        ("COCn1cccn1", "COCn1cccn1"),
        # carbonates are not esters of a carboxylic acid: kept
        ("COC(=O)OC", "COC(=O)OC"),
        ("CCOC(=O)OCC", "CCOC(=O)OCC"),
        # Boc on ring N and a tBu ester in one molecule
        ("CC(C)(C)OC(=O)c1ccc2c(c1)ccn2C(=O)OC(C)(C)C", "O=C(O)c1ccc2[nH]ccc2c1"),
        # methyl carbamate on ring N is not a protecting group here: kept, not N-COOH
        ("COC(=O)n1ccc2ccccc21", "COC(=O)n1ccc2ccccc21"),
        # aliphatic SEM, Boc and Cbz are unchanged by the new rules
        ("C[Si](C)(C)CCOCN1CCCCC1", "C1CCNCC1"),
        ("CC(C)(C)OC(=O)N1CCNCC1", "C1CNCCN1"),
        ("O=C(OCc1ccccc1)N1CCCCC1", "C1CCNCC1"),
        # aliphatic Ts and Fmoc are still removed by the RDKit rules
        ("Cc1ccc(S(=O)(=O)N2CCCC2)cc1", "C1CCNC1"),
        ("O=C(NCCO)OCC1c2ccccc2-c2ccccc21", "NCCO"),
    ],
)
def test_aromatic_n_protecting_groups_restore_nh(protected, expected):
    out = deprotect_smiles(protected)
    assert out is not None
    assert Chem.MolFromSmiles(out) is not None
    assert canon(out) == canon(expected)


@pytest.mark.parametrize(
    ("protected", "expected"),
    [
        ("c1ccc(Cn2cccn2)cc1", "c1cn[nH]c1"),  # Bn-pyrazole
        ("c1ccc(Cn2ccc3ccccc32)cc1", "c1ccc2[nH]ccc2c1"),  # Bn-indole
        ("c1ccc(Cn2ccnc2)cc1", "c1c[nH]cn1"),  # Bn-imidazole
        ("COc1ccc(Cn2cccn2)cc1", "c1cn[nH]c1"),  # PMB-pyrazole
        ("COc1ccc(Cn2nnc(-c3ccccc3)n2)cc1", "c1ccc(-c2nn[nH]n2)cc1"),  # PMB-tetrazole
        ("COc1ccc(Cn2ncc3ccccc32)cc1", "c1ccc2[nH]ncc2c1"),  # PMB-indazole
        ("COCn1cccn1", "c1cn[nH]c1"),  # MOM-pyrazole
        ("COCn1cnc2ccccc21", "c1ccc2[nH]cnc2c1"),  # MOM-benzimidazole
        # not matched: ring N next to C=O (pyridone, quinazolinedione), other
        # benzyl substitution, N-alkyl that is not a protecting group
        ("O=c1ccccn1Cc1ccccc1", "O=c1ccccn1Cc1ccccc1"),
        ("O=c1[nH]c2ccccc2c(=O)n1Cc1ccccc1", "O=c1[nH]c2ccccc2c(=O)n1Cc1ccccc1"),
        ("Cc1ccc(Cn2cccn2)cc1", "Cc1ccc(Cn2cccn2)cc1"),
        ("CCn1cccn1", "CCn1cccn1"),
        # aliphatic N-benzyl is still removed by the RDKit rule
        ("c1ccc(CN2CCCC2)cc1", "C1CCNC1"),
    ],
)
def test_aromatic_n_alkyl_rules_opt_in(protected, expected):
    from rxnpipeline import AROMATIC_N_ALKYL_RULES

    rules = get_deprotections(include_aromatic_n_alkyl=True)
    assert len(rules) == 22 + 3 + 21
    assert {d.full_name for d in rules[22:25]} == AROMATIC_N_ALKYL_RULES
    # ignored without the custom rules
    assert len(get_deprotections(include_custom=False, include_aromatic_n_alkyl=True)) == 21
    out = deprotect_smiles(protected, rules)
    assert out is not None
    assert canon(out) == canon(expected)


@pytest.mark.parametrize(
    "halide", ["BrCc1ccccc1", "COc1ccc(CCl)cc1", "COCCl"], ids=["BnBr", "PMBCl", "MOMCl"]
)
def test_default_rules_keep_sn2_nheterocycle_products(halide):
    """N-alkyl azoles made by sn2_nheterocycle survive default deprotection."""
    with ReactionEnumerator(reaction_list=["sn2_nheterocycle"], n_cores=1) as enumerator:
        results = enumerator.enumerate_pair("c1cc[nH]n1", halide)
    products = {p for r in results for p in r.products}
    assert products
    for p in products:
        assert canon(deprotect_smiles(p)) == canon(p)
        assert canon(
            deprotect_smiles(p, get_deprotections(include_aromatic_n_alkyl=True))
        ) == canon("c1cc[nH]n1")


def test_module_import_standalone():
    """deprotection module can be imported independently."""
    from rxnpipeline.deprotection import deprotect_smiles as dp

    assert dp("c1ccccc1") is not None

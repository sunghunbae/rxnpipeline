## rxnpipeline

[![CI](https://github.com/sunghunbae/rxnpipeline/actions/workflows/ci.yml/badge.svg)](https://github.com/sunghunbae/rxnpipeline/actions/workflows/ci.yml)
[![Docs](https://github.com/sunghunbae/rxnpipeline/actions/workflows/docs.yml/badge.svg)](https://sunghunbae.github.io/rxnpipeline/)

`rxnpipeline` is an add-on package for
[smartreact](https://github.com/MolecularAI/smartreact). It uses smartreact's
public API, without changing it, to add:

* **Reaction catalogue**: `available_reactions()` and `print_reactions()` list
  the reactions bundled with smartreact.
* **Reaction lookup**: `find_reactions(a, b, product)` tells which reactions
  turn an example pair into a given product.
* **Custom reactions**: `Reaction(name, smarts)` and
  `CustomReactionEnumerator` run your own two-component reaction SMARTS,
  alone or together with the bundled reactions.
* **Post-enumeration deprotection**: `deprotect_smiles()` and
  `get_deprotections()` remove common protecting groups from products.
* **Building block library**: `BBLibrary` reads, labels, combines, cleans and
  saves building blocks from one or more SDF or SMILES files.
* **Multi-step pipelines**: `ReactionPipeline` chains reaction, deprotection
  and filter steps on building-block libraries, keeps the provenance of every
  product, and writes CSV, SDF, SMILES, HTML, PDF or Polars DataFrame output.
* **Structure reports**: `write_html()` and `write_pdf()` write the
  `write_csv()` table with a drawing of every structure, as one
  self-contained HTML file (inline SVG) or a PDF file.
* **Logging**: `setup_logging()` configures the `rxnpipeline` logger with
  timestamps and function names.
* **Mol caching**: both `BBLibrary` and `ReactionPipeline` cache
  `Chem.Mol` objects for every molecule, speeding up property computation and
  SDF molblock generation.
* **Small-scale testing**: `ReactionPipeline(limit=N, shuffle=True)` randomly
  samples *N* building blocks from each partner library so you can test a
  pipeline on a subset before running the full enumeration.

This repository holds only rxnpipeline. smartreact is not included or
modified; it is installed as a dependency from upstream commit `a87275a`
(see [Dependency on smartreact](#dependency-on-smartreact)).

### Installation

```bash
pip install "rxnpipeline @ git+https://github.com/sunghunbae/rxnpipeline"
pip install "rxnpipeline[polars] @ git+https://github.com/sunghunbae/rxnpipeline"  # with Polars support
pip install "rxnpipeline[pdf] @ git+https://github.com/sunghunbae/rxnpipeline"     # with write_pdf() (ReportLab)
```

This also installs smartreact from upstream commit
[`a87275a`](https://github.com/MolecularAI/smartreact/commit/a87275ab83f7d0726d1c0756369ea99dcb84b71b).
rxnpipeline needs `ReactionEnumerator(sort_reactants=...)`, which is not in
smartreact 2.0.1 on PyPI.

#### With pixi

[pixi](https://pixi.sh) installs Python (3.10 to 3.14), RDKit and tqdm from
conda-forge, smartreact from the pinned upstream commit, and rxnpipeline in
editable mode.
The settings are in the `[tool.pixi]` tables of `pyproject.toml`.

1. Install pixi (see the [pixi installation guide](https://pixi.sh/latest/installation/)
   for other options):

   ```bash
   curl -fsSL https://pixi.sh/install.sh | sh          # Linux, macOS
   # or: winget install prefix-dev.pixi                 # Windows
   ```

2. Clone the repository and create an environment:

   ```bash
   git clone https://github.com/sunghunbae/rxnpipeline.git
   cd rxnpipeline
   pixi install              # default environment: runtime dependencies only
   pixi install -e dev       # adds pytest, ruff and mypy
   ```

3. Use it:

   ```bash
   pixi run python my_script.py   # run a script in the default environment
   pixi shell                     # or open a shell with the environment active
   pixi run -e notebook jupyter lab
   ```

| Environment | Contents |
| --- | --- |
| `default` | Python, RDKit, tqdm, smartreact, rxnpipeline |
| `dev` | `default` + pytest, ruff, mypy (the `dev` extra, from PyPI) |
| `notebook` | `dev` + Jupyter, ipywidgets |

All environments share one solve group, so they get the same versions of the
shared packages.

### Dependency on smartreact

rxnpipeline is an add-on, not a fork. It depends on
[smartreact](https://github.com/MolecularAI/smartreact) (Fabian Krüger and
Thierry Kogej) and calls only its public API:

| smartreact API | Used for |
| --- | --- |
| `ReactionEnumerator`, `ReactionResult` | Bundled reactions in `ReactionPipeline.react()` and the result type of `CustomReactionEnumerator` |
| `load_templates`, `load_rules` | The reaction catalogue (`available_reactions()`, `print_reactions()`) and the functional-group key rules: `react()` checks each molecule only against the rules the selected reactions' templates use, caches the keys across steps, and `BBLibrary.compute_keys()` stores all-rule keys that `save()` writes |
| `smartreact.cleaning.clean_smiles` | `BBLibrary.clean()` |

* **Version.** `pyproject.toml` pins smartreact to upstream commit
  [`a87275a`](https://github.com/MolecularAI/smartreact/commit/a87275ab83f7d0726d1c0756369ea99dcb84b71b),
  installed from git. rxnpipeline needs `ReactionEnumerator(sort_reactants=...)`,
  which smartreact 2.0.1 on PyPI does not have, so a plain
  `pip install smartreact` is not enough.
* **What stays upstream.** The bundled reaction templates, their SMARTS-RX
  categories, reactant classification and the enumeration engine are
  smartreact's; rxnpipeline neither copies nor patches them. Deprotection
  uses RDKit's `rdDeprotect` plus rxnpipeline's own rules.
* **What rxnpipeline adds.** Custom reactions, reaction lookup, deprotection,
  building-block libraries and multi-step pipelines, all built on the API
  above.
* **Upstream fixes.** A fix for parallel runs under `spawn`/`forkserver` is
  offered to smartreact as a patch in `patches/` (see
  [Parallel runs](#parallel-runs-and-the-spawn-start-method)); rxnpipeline
  does not apply it.
* **Tests.** `tests/test_upstream_smartreact.py` checks the smartreact
  behaviour rxnpipeline relies on, so a change of the pin that breaks it fails
  the tests.
* **Licence and citation.** Both packages are Apache-2.0; see
  [License](#license) and [Citation](#citation).

### Logging

`setup_logging()` configures the `rxnpipeline` logger with timestamps and
function names. Call it once at the top of a script or notebook:

```python
import rxnpipeline
rxnpipeline.setup_logging()           # INFO level, prints to stderr
rxnpipeline.setup_logging(logging.DEBUG)  # more detail
```

Log messages then look like:

```text
2026-12-23 10:30:00 [INFO] rxnpipeline.pipeline.react: react(amide_coupling; deprotect): 3 x 5 = 15 pairs ...
```

Without `setup_logging()`, configure the `rxnpipeline` logger yourself, e.g.
with `logging.basicConfig(level=logging.INFO)`.

### Reaction catalogue

```python
from rxnpipeline import available_reactions, print_reactions

available_reactions()          # sorted names, usable as reaction_list
print_reactions()              # name, template count, reactant families
print_reactions(detailed=True) # also the Level 3 SMARTS-RX categories
```

### Reaction lookup

`find_reactions(a, b, product)` returns the names of the reactions that make
`product` from `a` and `b` (in either order); an empty list means none does.
Its `reaction_list` argument works as in `react()` and may include
[custom reactions](#custom-reactions):

```python
from rxnpipeline import Reaction, find_reactions

n_alk = Reaction("n_alkylation", "[NX3;H1,H2;!$(NC=O):1].[CH2:2][Br,Cl,I]>>[N:1][C:2]")

find_reactions("OC(=O)c1cccnc1", "NCC", "CCNC(=O)c1cccnc1")           # ['amide_coupling']
find_reactions("NCC", "BrCc1ccccc1", "CCNCc1ccccc1")                  # []
find_reactions("NCC", "BrCc1ccccc1", "CCNCc1ccccc1", ["all", n_alk])  # ['n_alkylation']
```

### Custom reactions

Custom reactions go into the `reaction_list` of `ReactionPipeline.react()`
(see [Multi-step pipelines](#multi-step-pipelines)) as `Reaction(name, smarts)`
objects. Whatever `reaction_list` holds is exactly what runs:

```python
from rxnpipeline import Reaction, ReactionPipeline

n_alk = Reaction("n_alkylation", "[NX3;H1,H2;!$(NC=O):1].[CH2:2][Br,Cl,I]>>[N:1][C:2]")

amines = {"NCC": "ethylamine", "C1CCNCC1": "piperidine"}  # or a BBLibrary
halides = {"BrCc1ccccc1": "benzyl_bromide", "Fc1ccc([N+](=O)[O-])cc1": "4F_nitrobenzene"}
p = ReactionPipeline(amines)

p.react(halides, reaction_list=n_alk)                   # custom only
p.react(halides, reaction_list=["snar_amine", n_alk])   # bundled + custom
p.react(halides, reaction_list=["all", n_alk])          # every bundled reaction + custom
p.react(halides, reaction_list={"n_alkylation": n_alk.smarts})  # dict shorthand, custom only
```

`Reaction` checks its SMARTS when it is created (it must parse and have two
reactants and a product) and refuses names of bundled reactions. Unknown
reaction names and SMARTS passed as plain strings raise `ValueError`. Custom
reactions skip smartreact's functional-group index and are tried on every pair
in both orientations, so a custom-only step on large libraries is slower than
a bundled reaction. The old `react(custom_reactions=...)` keyword still works
but is deprecated.

Outside a pipeline, `CustomReactionEnumerator` runs custom SMARTS on pairs and
returns smartreact `ReactionResult` objects:

```python
from rxnpipeline import CustomReactionEnumerator

custom = {"n_alkylation": "[NX3;H1,H2:1].[C:2][Br,Cl,I]>>[N:1][C:2]"}

if __name__ == "__main__":  # required in scripts with parallel=True
    with CustomReactionEnumerator(custom, n_cores=4) as enumerator:
        results = enumerator.enumerate_pairs(
            [("NC1=CC=C(P(C)(C)=O)C=C1OC", "BrCC#C")], parallel=True
        )
```

Starter recipes for reactions not in the bundled set:

| Name | SMARTS | Description |
| --- | --- | --- |
| n_alkylation | `[NX3;H1,H2:1].[C:2][Br,Cl,I]>>[N:1][C:2]` | Amine + alkyl halide → N-alkylated |
| s_alkylation | `[SX2;H1:1].[C:2][Br,Cl,I]>>[S:1][C:2]` | Thiol + alkyl halide → thioether |
| epoxide_aminolysis | `[NX3;H1,H2:1].[C:2]1[O:3][C:4]1>>[N:1][C:2][C:4][O;H1:3]` | Amine + epoxide → amino alcohol |
| carbamate_formation | `[O;H1:1].[N:2]=[C:3]=[O:4]>>[O:1][C:3](=[O:4])[N:2]` | Alcohol + isocyanate → carbamate |
| thiourea_formation | `[NX3;H1,H2:1].[N:2]=[C:3]=[S:4]>>[N:1][C:3](=[S:4])[N:2]` | Amine + isothiocyanate → thiourea |
| grignard_aldehyde | `[C;H1:1]=O.[Mg][C:2]>>[C:1]([OH])[C:2]` | Aldehyde + RMgX → secondary alcohol |
| thiol_michael | `[SX2;H1:1].[C:2]=[C:3][C:4]=[O:5]>>[S:1][C:2][C:3][C:4]=[O:5]` | Thiol + enone → 1,4-addition |
| wittig | `[C;H1:1]=[O:2].[C:3]=[P]>>[C:1]=[C:3]` | Aldehyde + ylide → alkene |
| knoevenagel | `[C;H1:1]=O.[C;H2:2]([C:3]=[O:4])[C:5]=[O:6]>>[C:1]=[C:2]([C:3]=[O:4])[C:5]=[O:6]` | Aldehyde + active methylene |
| schiff_base | `[NX3;H2:1].[C;H1:2]=O>>[N:1]=[C:2]` | Primary amine + aldehyde → imine |
| hydrazone | `[NH2:1][N:2].[CH1:3]=O>>[N:1](/[N:2])=[C:3]` | Hydrazine/hydrazide + aldehyde |
| oxime | `[NH2:1][OH:2].[C:3]=O>>[N:1]([OH:2])=[C:3]` | Hydroxylamine + carbonyl → oxime |
| paal_knorr_pyrrole | `[C:1](=O)[C:2][C:3][C:4](=O).[NH2:5]>>[C:1]1=[C:2][C:3]=[C:4][N:5]1` | 1,4-Diketone + amine → pyrrole |
| benzimidazole | `[NH2:1]c1ccccc1[NH2:2].[C;H1:3]=O>>[N:1]1c2ccccc2[N:2]=[C:3]1` | *o*-Phenylenediamine + aldehyde |
| pyrazole | `[C:1](=O)[CH2:2][C:3](=O).[NH2:4][NH2:5]>>[C:1]1=[C:2][C:3]=[N:4][N:5]1` | 1,3-Diketone + hydrazine → pyrazole |
| acyl_chloride_ester | `[O;H1:1].[C:2](=[O:3])Cl>>[O:1][C:2]=[O:3]` | Alcohol + acyl chloride → ester |
| sulfonate_ester | `[O;H1:1].[S:2](=[O:3])(=[O:4])Cl>>[O:1][S:2](=[O:3])=[O:4]` | Alcohol + sulfonyl chloride → sulfonate |
| sufex_sulfonamide | `[NX3;H1,H2:1].[S:2](=[O:3])(=[O:4])F>>[N:1][S:2](=[O:3])=[O:4]` | Amine + sulfonyl fluoride (SuFEx) |

### Building block library

`BBLibrary` is a read-only `{canonical_smiles: name}` mapping (`len`,
iteration, `lib[smiles]`, `in`, `.items()`) in which every molecule also has a
**label** naming its source, e.g. a vendor or a file. It can be passed
wherever a `{smiles: name}` dict is expected, such as `ReactionPipeline` and
`react()`. Every method returns a new library; the original is never modified.

#### Reading building blocks

Start with an empty library, which holds the `n_cores` and `progress`
settings, and append files in a chain. Each SDF file has its own
`name_property`:

```python
from rxnpipeline import BBLibrary

amines = (
    BBLibrary(n_cores=8)                                         # empty; settings for all steps
    .append_sdf("/data/bb/amines_A.sdf", name_property="ID")
    .append_sdf("/data/bb/amines_B.sdf", name_property="Catalog_ID")
    .append_smiles("/data/bb/amines_C.smi")                       # "SMILES name" lines
)
amines.labels    # ['amines_A', 'amines_B', 'amines_C']: one label per file, from the file name
```

* `append_sdf(path, name_property="_Name", *, label=None, fallback_prefix="mol")`:
  names from the SDF title line (`"_Name"`, the default) or any property.
* `append_smiles(path, *, delimiter=None, smiles_column=0, name_column=1,
  header=False, label=None, fallback_prefix="mol")`: one molecule per line;
  `.gz` is decompressed on the fly.
* `label=` sets a chosen label instead of the file name; give several files
  the same label to group them (`label="amines"`). Labels must be non-empty
  and cannot contain tabs or line breaks (`ValueError`), here and in
  `from_dict()` and `label()`.
* SMILES are canonical and isomeric. Records RDKit cannot parse are skipped,
  each with a warning, and counted in the INFO log summary of their file.
* Records without a name get generated names (`mol_1`, `mol_2`, ...; change
  the prefix with `fallback_prefix`) that skip names already in the library.
* A structure already in the library, also from an earlier file, keeps its
  first name and label; later copies are counted as duplicates. A warning is
  logged when an appended file brings names another molecule already has.

Libraries can also start from a mapping, `BBLibrary.from_dict({"NCC":
"ethylamine"}, label="in_house")`, or a saved library, `BBLibrary.load(path)`;
both can be continued with `append_sdf()` / `append_smiles()`.

#### Labels and combining libraries

```python
amines.label_counts()                # {'amines_A': 2010, 'amines_B': 1044, 'amines_C': 310}
amines.get_labels()                  # label of each molecule, in the order of get_smiles()
from_a = amines.subset("amines_A")   # only the molecules with these labels

vendor = amines.label("amines_B", "vendor_B")  # rename one label, others unchanged
shared = amines.label("amines")                # put every molecule under one label

all_bb = amines + acids              # same as BBLibrary.combine(amines, acids)
```

`label(new_label)` and `label(old_label, new_label)` return a new library;
renaming onto a label that already exists joins the two groups, and an
unknown `old_label` raises `ValueError`.

`combine()` keeps every molecule's label (plain dicts get `"library"`), keeps
the first name and label of a repeated structure, warns when two molecules
end up with the same name, and takes the settings of the first library.

#### Cleaning

`.clean()` runs smartreact's `clean_smiles` (salt stripping, normalization,
neutralization) on all molecules together and returns a new library.
Molecules that fail are dropped and counted. When several molecules clean to
the same structure, also across labels, the first name and label are kept.

```python
clean = amines.clean()          # each molecule keeps its label
# INFO amines_A: 2010 -> 1987 unique after cleaning (2 failed, 21 merged)
# INFO amines_B: 1044 -> 1002 unique after cleaning (0 failed, 42 merged)
# INFO amines_C: ...
# INFO All labels: ... -> ... unique after cleaning

shared = amines.label("amines").clean()  # one shared label, one summary
```

*merged* counts molecules whose cleaned structure was already kept, possibly
from an earlier label.

#### Large libraries: parallel runs and progress

`append_sdf()`, `.clean()` and `.compute_keys()` use the library's `n_cores` (`0` or `-1` = all
CPUs) and show a progress bar (a widget in notebooks, text on stderr
otherwise) unless `progress=False`. Both settings are given once to
`BBLibrary(...)` (or `from_dict()` / `load()`) and kept by every library
derived from it; `.clean(n_cores=..., progress=...)` and
`.compute_keys(n_cores=..., progress=...)` override them for one call. The result does not depend on `n_cores`. SDF workers read their own
byte range of the file, so no molecule data is sent to them. In scripts, put
parallel code under `if __name__ == "__main__":` (see
[Parallel runs](#parallel-runs-and-the-spawn-start-method)):

```python
if __name__ == "__main__":
    amines = (
        BBLibrary(n_cores=8)
        .append_sdf("/data/bb/amines_A.sdf", "ID")
        .append_sdf("/data/bb/amines_B.sdf", "Catalog_ID")
        .clean()                                   # also uses 8 workers
    )
```

#### Saving and loading

A large SDF only has to be read, cleaned and classified once:

```python
amines.compute_keys().save("/data/bb/amines_clean.smi.gz")  # labels and keys included

# later, in another session: no cleaning and no key computation for the amines
amines = BBLibrary.load("/data/bb/amines_clean.smi.gz", n_cores=8)
```

`compute_keys()` is optional. It stores smartreact's functional-group keys
of every molecule, computed with all key rules, so `react()` uses them instead
of classifying the library again. Libraries derived from it keep the keys of
the SMILES they keep; `has_keys` and `get_keys()` show them. With keys the
file is format `v2`: the first line adds a fingerprint of smartreact's key
rules (`keys=c526c4a457a7`) and a fourth `keys` column holds comma-separated
keys (`-` for none). `load()` drops stored keys with a warning when the rules
have changed since saving.

The saved file is tab-separated text, gzip-compressed when the path ends in
`.gz` (about 10x smaller than plain text and far smaller than the SDF):

```text
# rxnpipeline-bblibrary v2 rdkit=2026.09.3 keys=c526c4a457a7 n=3054
smiles	name	label	keys
C1CNCCN1	Z0000000	amines_A	Amine_CyclicSecondary_SaturatedAliphatic-SaturatedAliphatic
NCC1CC1	Z0000001	amines_A	Amine_Primary_SaturatedAliphatic
```

Without stored keys `save()` writes format `v1`: the same header without
`keys=` and only the `smiles`, `name` and `label` columns. Both formats load.
An empty `keys` field means the molecule's keys were not computed (e.g. it was
added after `compute_keys()`); calling `compute_keys()` again fills in only
those.

It can be read without rxnpipeline, e.g. with
`pandas.read_csv(path, sep="\t", skiprows=1)` (not `comment="#"`: `#` is a
triple bond in SMILES) or
`BBLibrary().append_smiles(path, delimiter="\t", header=True)`. `load()` checks
the header, the molecule count (a truncated file raises `ValueError`) and the
stored key names, and warns when the file was written with another RDKit version; then
`load(path, validate=True)` re-canonicalizes every SMILES. `save()` refuses
names containing tabs or line breaks (labels cannot contain them), creates
missing parent folders and logs a warning for a relative output path.

#### Other accessors

| Method | Returns |
| --- | --- |
| `get_smiles()`, `get_names()`, `get_labels()` | Lists in insertion order |
| `get_library()` | A plain `{smiles: name}` dict (a copy) |
| `labels`, `label_counts()` | Distinct labels; `{label: count}` |
| `compute_keys(*, n_cores=None, progress=None)` | A new library with smartreact's functional-group keys of every molecule (only missing keys are computed) |
| `has_keys`, `get_keys()` | Whether every molecule has stored keys; `{smiles: [keys]}` of those that do |
| `get_mols()` | A copy of the cached `{smiles: Chem.Mol}` dictionary |
| `write_polars()` | A Polars DataFrame with `smiles`, `name`, `label` columns (requires `polars`) |
| `repr(lib)` | `BBLibrary(n=3054, labels=['amines_A', 'amines_B'])` |

### Deprotection

Vendor building blocks often carry protecting groups (Boc, Fmoc, TBDMS, etc.)
that survive reaction conditions.  rxnpipeline supports two deprotection
strategies — **pre-enumeration** (preferred) and **post-enumeration** —
and uses 21 of the 25 built-in RDKit `rdDeprotect` rules plus 22 custom
rules (43 total; see [Deprotection rules](#deprotection-rules)).

Four built-in rules are left out by default:

* N-acetyl and N-benzoyl would cleave amides from `amide_coupling` with acetic
  or benzoic acid; use `get_deprotections(include_n_acyl=True)` to turn them
  back on.
* N-para-methoxyphenyl (PMP) would strip the 4-methoxyphenyl group from
  products of p-anisidine (e.g. `snar_amine` or Buchwald-Hartwig); use
  `get_deprotections(include_pmp=True)` to turn it back on.
* Acetal/Ketal turns a ketal into an alcohol instead of the ketone
  (`O=C(O)C1CCC2(CC1)OCCO2` becomes `O=C(O)C1CCC(O)CC1`) and opens ketals
  that are permanent ring systems, sometimes keeping the wrong fragment
  (2,2-dimethyl-1,3-benzodioxole and acetonide acids become `CC(C)O`); use
  `get_deprotections(include_acetal_ketal=True)` to turn it back on.

Bn, PMB and MOM on aromatic ring nitrogens are not removed by default either,
because `sn2_nheterocycle` makes those N-alkyl azoles; use
`get_deprotections(include_aromatic_n_alkyl=True)` to remove them.

#### Pre-enumeration deprotection: `react(deprotect=True)` (preferred)

The **preferred** approach deprotects building blocks **before** enumeration.
Each building block is deprotected, and freed sites are temporarily capped
with an inert `[Xe]` atom so they cannot participate in the reaction.  After
enumeration the caps are removed and the hydrogens restored.  Stereochemistry
(R/S and E/Z) is preserved.

Because the deprotection happens before the reaction, it can never undo a
bond that the reaction just formed — a problem that the post-enumeration
approach can have (see below).

```python
from rxnpipeline import ReactionPipeline

result = (
    ReactionPipeline({"OC(=O)c1ccc(NC(=O)OC(C)(C)C)cc1": "BocAA"})
    .react({"CO": "MeOH"}, reaction_list="all", deprotect=True)
)
# The methyl ester formed by esterification is kept;
# Boc is removed and the amine freed — no separate .deprotect() needed.

# To also remove Bn/PMB/MOM from aromatic ring N, pass custom rules:
from rxnpipeline import get_deprotections
result2 = (
    ReactionPipeline({"OC(=O)c1cccnc1": "acid"})
    .react(
        {"c1ccc(Cn2cccn2)cc1": "BnPyr"},
        reaction_list="amide_coupling",
        deprotect=True,
        deprotections=get_deprotections(include_aromatic_n_alkyl=True),
    )
)
```

#### Post-enumeration deprotection: `.deprotect()` and `deprotect_smiles()`

The **alternative** applies deprotection to the **products** after
enumeration.  Use `.deprotect()` as a pipeline step or `deprotect_smiles()`
on a single SMILES.  This can occasionally undo a bond the reaction just
formed — for example, the methyl-ester rule hydrolysing an esterification
product.  `react(deprotect=True)` avoids this by construction, which is why
it is the preferred approach.

```python
from rxnpipeline import ReactionPipeline, deprotect_smiles

# Pipeline: enumerate first, then deprotect the products
result = (
    ReactionPipeline({"OC(=O)c1ccc(NC(=O)OC(C)(C)C)cc1": "BocAA"})
    .react({"CO": "MeOH"}, reaction_list="all")
    .deprotect()   # removes protecting groups from the products
    .unique()      # merge products that become identical after deprotection
)

# Standalone function: deprotect a single SMILES
original = "CC(C)(C)OC(=O)N1CCNCC1"   # Boc-piperazine
cleaned  = deprotect_smiles(original)  # -> "C1CNCCN1" (free piperazine)
print(f"{original} -> {cleaned}")
```

#### Pre- vs post-enumeration comparison

On the bundled test libraries (15 × 14 building blocks, 37 reactions):

| | Post-enumeration `react().deprotect()` | Pre-enumeration `react(deprotect=True)` |
| --- | --- | --- |
| **Single step** | 109 products, 0.80 s | 111 products, 0.67 s |
| **Two-step pipeline** | 249 products, 3.19 s | 234 products, 2.42 s |

The single-step gain (+2 net products) comes from 9 conflict cases
(esterification, reductive amination, Mitsunobu, SNAr alcohol with benzyl
alcohol) where `deprotect()` hydrolysed the bond the reaction just formed;
`react(deprotect=True)` keeps those products intact.  The two-step pipeline
has fewer products because those same conflict artefacts no longer appear as
spurious intermediates that generate extra second-step products.
On the `reaction_pipeline` notebook demo (3 acids × 6 amines, amide coupling
→ SNAr), both approaches produce identical final products (111 / 111).

```python
from rxnpipeline import deprotect_smiles, get_deprotections

for d in get_deprotections():
    print(d.deprotection_class, d.abbreviation, d.full_name)
```

#### Deprotection rules

`get_deprotections()` returns these 43 rules in the order they are applied:
the 22 custom rules first (Trt to Allyl), then the 21 built-in RDKit rules.
Classes and full names are RDKit's `deprotection_class` and `full_name`
(underscores shown as spaces).

| Class | Reaction SMARTS | Abbreviation | Full name |
| --- | --- | --- | --- |
| thiol | `c1ccc(C([S;H0:1])(c2ccccc2)c2ccccc2)cc1>>[S;H1:1]` | Trt | trityl thiol |
| thiol | `[S;H0:1][C;H2]NC(=O)[C;H3]>>[S;H1:1]` | Acm | acetamidomethyl thiol |
| thiol | `[S;H0:1]SC(C)(C)C>>[S;H1:1]` | StBu | tert-butylthio |
| thiol | `COc1ccc(C[S;H0:1])cc1>>[S;H1:1]` | PMB | para-methoxybenzyl thiol |
| acid | `[C;$(C(=O)[#6]):2][O;H0;R0:1][C;R0]([C;H3])([C;H3])[C;H3]>>[C:2][O;H1:1]` | tBu | tert-butyl ester |
| acid | `[C;$(C(=O)[#6]):2][O;H0;R0:1][C;H3;R0]>>[C:2][O;H1:1]` | Me | methyl ester |
| acid | `[C;$(C(=O)[#6]):2][O;H0;R0:1][C;H2;R0][C;H3]>>[C:2][O;H1:1]` | Et | ethyl ester |
| acid | `[C;$(C(=O)[#6]):2][O;H0;R0:1][C;H2;R0]c1[c;H1][c;H1][c;H1][c;H1][c;H1]1>>[C:2][O;H1:1]` | Bn | benzyl ester |
| amine | `[NX3;H0,H1:1]C(=O)OCC=C>>[N:1]` | Alloc | allyloxycarbonyl |
| amine | `[O-][N+](=O)c1ccccc1S(=O)(=O)[NX3;H0,H1:1]>>[N:1]` | Ns | 2-nitrobenzenesulfonyl |
| amine | `[NX3;H0,H1:1]C(=O)OCC(Cl)(Cl)Cl>>[N:1]` | Troc | 2,2,2-trichloroethoxycarbonyl |
| amine | `[n:1][C;H2]O[C;H2][C;H2][Si]([C;H3])([C;H3])[C;H3]>>[nH:1]` | SEM | trimethylsilylethoxymethyl aromatic N |
| amine | `[n:1]C(=O)OC([C;H3])([C;H3])[C;H3]>>[nH:1]` | Boc | tert-butyloxycarbonyl aromatic N |
| amine | `[n:1]C(=O)O[C;H2]c1[c;H1][c;H1][c;H1][c;H1][c;H1]1>>[nH:1]` | Cbz | carbobenzyloxy aromatic N |
| amine | `[n:1]S(=O)(=O)c1[c;H1][c;H1]c([C;H3])[c;H1][c;H1]1>>[nH:1]` | Ts | tosyl aromatic N |
| amine | `[n:1]C(=O)O[C;H2][C;H1]1c2ccccc2-c2ccccc21>>[nH:1]` | Fmoc | 9-fluorenylmethyloxycarbonyl aromatic N |
| amine | `[n:1]C(=O)O[C;H2]C=C>>[nH:1]` | Alloc | allyloxycarbonyl aromatic N |
| amine | `[n:1]C(=O)O[C;H2]C(Cl)(Cl)Cl>>[nH:1]` | Troc | 2,2,2-trichloroethoxycarbonyl aromatic N |
| amine | `[n:1]C(c1ccccc1)(c1ccccc1)c1ccccc1>>[nH:1]` | Trt | trityl aromatic N |
| amine | `[n;+0;!$(n:c=[O,S]):1][C;H1;R1]1[C;H2][C;H2][C;H2][C;H2]O1>>[nH:1]` | THP | tetrahydropyranyl aromatic N |
| alcohol | `CC(C)([Si](c1ccccc1)(c1ccccc1)[O;H0:1])C>>[O;H1:1]` | TBDPS | tert-butyldiphenylsilyl |
| alcohol | `[O;H0;R0;!$(OC(=O)[#7]):1][C;H2;R0]C=C>>[O;H1:1]` | Allyl | allyl ether |
| alcohol | `CC(C)([Si](C)(C)[O;H0:1])C>>[O;H1:1]` | TBDMS | tert-butyldimethylsilyl |
| alcohol | `COc1ccc(C([O;H0:1])(c2ccccc2)c2ccccc2)cc1>>[O;H1:1]` | MMT | methoxytrityl |
| alcohol | `O1C([O;H0:1])[C;H2][C;H2][C;H2][C;H2]1>>[O;H1:1]` | THP | tetrahydropyranyl |
| alcohol | `[C;H3][O;X2&R0][C;H2&R0][O;H0:1]>>[O;H1:1]` | MOM | methoxymethyl ether |
| alcohol | `[C;R0][O;R0][C;R0][C;R0][O;R0][C;R0][O;X2:1]>>[O;H1:1]` | MEM | beta-Methoxyethoxymethyl ether |
| alcohol | `[O;!$(*C(=O)):1][CH2]c1[c;H1][c;H1][c;H1][c;H1][c;H1]1>>[O;H1:1]` | Bn | benzyl |
| alcohol | `[O;H0&X2:1][Si]([C;H3])([C;H3])([C;H3])>>[O;H1:1]` | TMS | trimethylsilyl |
| alcohol | `[O;H0:1]C(=O)c1[c;H1][c;H1][c;H1][c;H1][c;H1]1>>[O;H1:1]` | Bz | benzoyl |
| alcohol | `[O;H0:1][C;R0](=O)[C;R0]([C;H3])([C;H3])[C;H3]>>[O;H1:1]` | Piv | pivaloyl |
| alcohol | `[O;H0:1][Si](C(C)C)(C(C)C)(C(C)C)>>[O;H1:1]` | TIPS | triisopropylsilyl |
| alcohol | `[O;R0:1][C;R0](=O)[C;H3]>>[O:1]` | Ac | acetyl |
| alcohol | `[c;H1]1[c;H1]c(O[C;H3])[c;H1][c;H1]c1[C;H2][O;D2&R0:1]>>[O;H1:1]` | PMB | para-methoxybenzyl ether |
| alcohol | `c1ccc(C([NX3;H0,H1,H2:1])(c2ccccc2)c2ccccc2)cc1>>[N:1]` | Tr | triphenylmethyl |
| amine | `O=C1[N;H0:1]C(c2[c;H1][c;H1][c;H1][c;H1]c21)=O>>[N:1]` | Phth | phthaloyl |
| amine | `[#7:1]COCC[Si]([C;R0])([C;R0])[C;R0]>>[#7:1]` | SEM | trimethylsilylethoxymethyl |
| amine | `[C;H3]c1[c;H1][c;H1]c(S(=O)(=O)[NX3;H0,H1;!$(NC=O):1])[c;H1][c;H1]1>>[N:1]` | Ts | tosyl |
| amine | `[C;R0][C;R0]([C;R0])([O;R0][C;R0](=[O;R0])[NX3;H0,H1:1])C>>[N:1]` | Boc | tert-butyloxycarbonyl |
| amine | `[N;H0,H1:1]C(=O)C(F)(F)F>>[N:1]` | TFA | trifluoroacetyl |
| amine | `[NX3;H0,H1:1][#6](=O)-[#8]-[#6]-[#6]-1-c2ccccc2-c2ccccc-12>>[N:1]` | Fmoc | 9-fluorenylmethyloxycarbonyl |
| amine | `[NX3;H0,H1;!$(NC=O):1][C;H2]c1[c;H1][c;H1][c;H1][c;H1][c;H1]1>>[N:1]` | Bn | benzylamine |
| amine | `[NX3;H0,H1:1][C;R0](=O)[O;R0][C;R0]c1[c;H1][c;H1][c;H1][c;H1][c;H1]1>>[N:1]` | Cbz | carbobenzyloxy |

The four built-in RDKit rules that are off by default:

| Class | Reaction SMARTS | Abbreviation | Full name |
| --- | --- | --- | --- |
| amine | `[C;H3;R0][O;R0]c1[c;H1][c;H1][c]([NX3;H0,H1;!$(NC=O):1])[c;H1][c;H1]1>>[N:1]` | PMP | para-methoxyphenyl (`include_pmp=True`) |
| amine | `[NX3;H0,H1:1]C(=O)c1[c;H1][c;H1][c;H1][c;H1][c;H1]1>>[N:1]` | Bz | benzoyl (`include_n_acyl=True`) |
| amine | `[NX3;H0,H1:1][C;R0](=O)[C;H3]>>[N:1]` | Ac | acetamide (`include_n_acyl=True`) |
| carbonyl | `[#6,#1:1][C:2]([#6,#1:3])([#8:4][#6])([#8][#6])>>[*:1][C:2]([*:3])[#8:4]` | Acetyl/Ketal | Acetal/Ketal (`include_acetal_ketal=True`) |

The three custom aromatic-N alkyl rules that are opt-in with
`get_deprotections(include_aromatic_n_alkyl=True)` (`AROMATIC_N_ALKYL_RULES`).
They run after the custom rules and before the built-in rules. They are off by
default because the bundled `sn2_nheterocycle` reaction makes the same N-Bn,
N-PMB and N-MOM azoles from benzyl, PMB and MOM halides, and N-benzyl azoles
in building blocks are often permanent substituents. Ring N next to C=O or C=S
(pyridones, uracils) and charged ring N are not matched.

| Class | Reaction SMARTS | Abbreviation | Full name |
| --- | --- | --- | --- |
| amine | `[n;+0;!$(n:c=[O,S]):1][C;H2]c1[c;H1][c;H1]c(O[C;H3])[c;H1][c;H1]1>>[nH:1]` | PMB | para-methoxybenzyl aromatic N |
| amine | `[n;+0;!$(n:c=[O,S]):1][C;H2]c1[c;H1][c;H1][c;H1][c;H1][c;H1]1>>[nH:1]` | Bn | benzyl aromatic N |
| amine | `[n;+0;!$(n:c=[O,S]):1][C;H2]O[C;H3]>>[nH:1]` | MOM | methoxymethyl aromatic N |

### Multi-step pipelines

`ReactionPipeline` runs reaction, deprotection and filter steps on
[building-block libraries](#building-block-library) or plain `{smiles: name}`
dicts. Each step returns a **new** pipeline, so intermediate results can be
reused and inputs are never modified. The products of one `react()` step are
the first reactants of the next.

A full pipeline:

```python
from rdkit import Chem
import rxnpipeline
from rxnpipeline import BBLibrary, ReactionPipeline

rxnpipeline.setup_logging()  # optional: one summary line per step, with timestamps

if __name__ == "__main__":  # required in scripts when n_cores > 1
    acids = BBLibrary().append_sdf("/data/bb/acids.sdf", name_property="ID").label("acids").clean()
    amines = BBLibrary().append_smiles("/data/bb/amines.smi").label("amines").clean()

    result = (
        ReactionPipeline(acids, n_cores=8)  # 8 workers for every step below
        .react(amines, reaction_list=["amide_coupling"], deprotect=True)  # acids x amines
        .unique()      # one record per deprotected structure
        .react(amines, reaction_list=["snar_amine"], deprotect=True)
        .unique()
        .filter(lambda smi, name: Chem.MolFromSmiles(smi).GetNumHeavyAtoms() <= 35,
                name="heavy_atoms<=35")
        .property()  # compute MW, TPSA, QED, LogP, HBD, HBA, ...
        .write_csv("/data/out/products.csv")  # provenance + properties
        .write_sdf("/data/out/products.sdf")  # same columns as SD properties
        .write_smi("/data/out/products.smi")
        .write_html("/data/out/products.html")          # first 50 rows, with structures
        .write_pdf("/data/out/products.pdf", limit=20)  # needs rxnpipeline[pdf]
    )
    print(result)          # ReactionPipeline(n=..., records=..., steps=...)
    print(result.history)  # ['react(amide_coupling; deprotect)', 'unique', ...]
    library = result.to_dict()  # {smiles: name}
```

Product names join the reactant names, e.g. `FNic_BocPip_morpholine` for the
product of acid `FNic`, then amine `BocPip`, then amine `morpholine`.

| Method | What it does |
| --- | --- |
| `ReactionPipeline(library, *, n_cores=1, progress=True, limit=None, shuffle=False, random_seed=2026, report_unreacted=False)` | Start a pipeline; `n_cores` and `progress` are used by every derived pipeline; `limit` caps the number of partner BBs per `react()` step, `shuffle` randomises their order first (using `random_seed`), so you can test a pipeline on a subset before running the full enumeration; `report_unreacted` logs every reactant that gave no product (see [Unreacted reactants](#unreacted-reactants)); each of these can be overridden per `react()` call |
| `react(partner, reaction_list="all", *, n_cores=None, progress=None, ...)` | Enumerate current library x `partner` with the bundled and/or custom reactions in `reaction_list`; keeps a record for every route to a product (chain `unique()` for one per product); logs when each stage starts and shows progress bars for computing functional-group keys and for the pairs (done, rate, time left, products) unless `progress=False`; products RDKit cannot parse (neither enumerator sanitizes its products) are dropped and logged with their reactants, reaction and the reason |
| `deprotect(deprotections=None, *, progress=None)` | Remove protecting groups from the library and the records (each distinct structure once, with a progress bar); a structure whose deprotected form is not a valid molecule (e.g. SEM-pyrazole, which RDKit's SEM rule turns into `c1cnnc1`) keeps its original SMILES and is counted as failed |
| `unique()` | Keep one record per final structure, e.g. after `deprotect()` merges products |
| `filter(predicate, name)` | Keep molecules where `predicate(smiles, name)` is true |
| `pipe(step, name)` | Apply any `step(library) -> {smiles: name}` function |
| `property(*, n_cores=None, progress=None)` | Compute and cache `PROPERTY_COLUMNS` (MW, heavy atoms, rotatable bonds, TPSA, QED, LogP, HBD, HBA) for every current structure; call before `write_csv()` / `write_sdf()` to include property columns in the output |
| `write_csv(path)` | One row per product record; includes property columns when `property()` has been called, omits them otherwise |
| `write_sdf(path, *, n_cores=None, progress=None)` | Same records as `write_csv`: final structures (2D) titled by name, every column as an SD property; `n_cores` / `progress` control molblock computation |
| `write_smi(path, *, delimiter=" ", header=False)` | `SMILES name` lines, readable with `BBLibrary().append_smiles()` |
| `write_html(filename, *, limit=50)` | The first `limit` rows of `write_csv()` (`None` = all) as one self-contained HTML table, with an SVG drawing above each SMILES |
| `write_pdf(filename, *, limit=50)` | The first `limit` rows of `write_csv()` (`None` = all) as a landscape A4 PDF, one block of structures and values per row (requires `reportlab`) |
| `get_mols()` | A copy of the cached `{smiles: Chem.Mol}` dictionary |
| `write_polars()` | A Polars DataFrame matching `write_csv()` columns (requires `polars`) |
| `to_dict()`, `records`, `history` | Current library, `ProductRecord`s of the last `react()`, and step labels |

The output methods return the same pipeline, so they can sit anywhere in the
chain. Use absolute output paths; relative ones log a warning. Bundled
reactions run in smartreact's `ReactionEnumerator`.

#### HTML and PDF reports

`write_html()` and `write_pdf()` write the same columns and values as
`write_csv()` (property columns only after `property()`), plus drawings of
the `reactant_a`, `reactant_b`, `product` and `deprotected` structures.
Both take `filename` and `limit` (default `50`, `None` for every row); when
rows are left out, the file and an INFO log message say how many.

```python
result.write_html("/data/out/products.html")              # first 50 rows
result.write_html("/data/out/all.html", limit=None)       # every row
result.write_pdf("/data/out/products.pdf", limit=20)      # pip install "rxnpipeline[pdf]"
```

* **HTML.** One file with no images, scripts or links to other files. Each
  distinct structure is drawn once by RDKit as an SVG `<symbol>`, and every
  table cell that shows it refers to it with `<use>`, so a building block that
  appears in many rows is stored once.
* **PDF.** Landscape A4, one block per row: the compound name, the four
  structures with their SMILES, then the reactant names, reaction name and
  properties. Each distinct structure is rendered once as a PNG, and the PDF
  stores it once. ReportLab is an optional dependency, imported only when
  `write_pdf()` is called.
* A structure RDKit cannot draw is shown as its SMILES with a "no depiction"
  note and counted in a warning; the row is still written.

**Speed.** Bundled templates are looked up by the functional-group keys of
both reactants, which is about 30x faster per pair than trying every template
of a reaction (about 1900x for all reactions). `react()` computes keys only
for the key rules the selected reactions use (44 of 406 for `amide_coupling`,
228 for `"all"`), once per molecule. It skips them for custom-only steps and
uses keys stored on a `BBLibrary` (`compute_keys()`, `save()`/`load()`).
Results do not depend on these choices or on `n_cores`. In a two-step test
(20 acids x 80 amines, amide coupling then SNAr, 6,400 products, 4 cores),
these changes cut the run from 61 s to 36 s with byte-identical output. See the
[reaction_pipeline](notebooks/reaction_pipeline.ipynb) notebook for a
runnable walkthrough.

#### Small-scale testing: `limit`, `shuffle` and `random_seed`

Before running a pipeline on a large vendor library, test it on a small,
reproducible subset.  Pass `limit`, `shuffle` and `random_seed` to the
constructor to apply them to every `react()` step, or override them per step:

```python
from rxnpipeline import BBLibrary, ReactionPipeline

acids  = BBLibrary.load("/data/bb/acids_clean.smi.gz")
amines = BBLibrary.load("/data/bb/amines_clean.smi.gz")  # 5000 amines

# --- Quick test: 50 randomly chosen amines per step ---
test = (
    ReactionPipeline(acids, n_cores=4, limit=50, shuffle=True, random_seed=42)
    .react(amines, reaction_list=["amide_coupling"], deprotect=True)
    .unique()
    .react(amines, reaction_list=["snar_amine"], deprotect=True)
    .unique()
    .property()
    .write_csv("/data/out/test_50.csv")
)
# INFO react(amide_coupling; deprotect): partner library limited to 50 of 5000 building blocks (shuffled)
# INFO react(snar_amine; deprotect):     partner library limited to 50 of 5000 building blocks (shuffled)

# --- Override per step: different limit for step 2, no shuffle ---
result = (
    ReactionPipeline(acids, n_cores=4, limit=50, shuffle=True, random_seed=42)
    .react(amines, reaction_list=["amide_coupling"], deprotect=True)
    .unique()
    .react(amines, reaction_list=["snar_amine"], deprotect=True,
           limit=100, shuffle=False)  # first 100 amines, in order
    .unique()
    .property()
    .write_csv("/data/out/test_mixed.csv")
)

# --- Full run: drop limit/shuffle for production ---
full = (
    ReactionPipeline(acids, n_cores=4)   # no limit, no shuffle
    .react(amines, reaction_list=["amide_coupling"], deprotect=True)
    .unique()
    .react(amines, reaction_list=["snar_amine"], deprotect=True)
    .unique()
    .property()
    .write_csv("/data/out/products.csv")
)
```

| Parameter | Constructor default | `react()` default | Meaning |
| --- | --- | --- | --- |
| `limit` | `None` (no limit) | `None` (use class setting) | Max partner BBs per step |
| `shuffle` | `False` | `None` (use class setting) | Randomise partner order before limiting |
| `random_seed` | `2026` | `None` (use class setting) | Seed for the shuffle |

The same `random_seed` always selects the same subset, so results are
reproducible.  Shuffle and limit apply only to the **partner** library
(the second argument of `react()`); the pipeline's own library is never
truncated.

#### Unreacted reactants

Every `react()` step logs (INFO) how many reactants of the pipeline's
library and of the partner library took part and how many reacted, i.e. gave
at least one product. A reactant is unreacted when it matches no template of
`reaction_list` with any reactant of the other library, or when all its
products were dropped as invalid. With `report_unreacted=True` (constructor
or `react()`), each unreacted reactant is also logged with its SMILES and
name:

```python
ReactionPipeline(acids, report_unreacted=True).react(amines, reaction_list=["amide_coupling"])
# INFO react(amide_coupling): library reactants: 2 total, 1 reacted, 1 unreacted
# INFO react(amide_coupling): unreacted library reactant c1ccccc1 benzene
# INFO react(amide_coupling): partner reactants: 3 total, 2 reacted, 1 unreacted
# INFO react(amide_coupling): unreacted partner reactant CCOCC Et2O
```

The counts cover the reactants that were enumerated: after `limit`, and with
`deprotect=True` after building blocks that become the same capped molecule
are merged. Unreacted reactants are listed with their original SMILES (with
protecting groups, not `[Xe]` caps).

### Parallel runs and the spawn start method

With `n_cores > 1`, scripts must protect their entry point with
`if __name__ == "__main__":` under the `spawn` and `forkserver` start methods
(the default on macOS, Windows and Python 3.14+ on Linux).
`CustomReactionEnumerator` fails fast with a `RuntimeError` when the guard is
missing. Unpatched smartreact `a87275a` does not: without the guard it can hang
(`spawn`) or fail with `BrokenPipeError` (`forkserver`). The fix is offered
upstream as
[patches/0001-Fix-parallel-enumeration-under-spawn-and-forkserver.patch](patches/0001-Fix-parallel-enumeration-under-spawn-and-forkserver.patch);
rxnpipeline does not apply it.

### Development

From the repository root:

```bash
pip install -e ".[dev]"
pytest
ruff check src tests && ruff format --check src tests && mypy
```

With pixi, the same checks are tasks of the `dev` feature (`-e dev` picks the
environment, since the `notebook` environment has the tasks too):

```bash
pixi run -e dev test           # pytest
pixi run -e dev lint           # ruff check src tests
pixi run -e dev format-check   # ruff format --check src tests
pixi run -e dev typecheck      # mypy
pixi run -e dev check          # all of the above
pixi run -e dev format         # apply ruff formatting
```

### Citation

If you use smartreact in your work, please cite the preprint:
[doi.org/10.26434/chemrxiv.15006435](https://doi.org/10.26434/chemrxiv.15006435/v1)

### License

rxnpipeline is licensed under the [Apache License, Version 2.0](LICENSE), the
same license as smartreact. [`NOTICE`](NOTICE) gives the attribution of
smartreact by Fabian Krüger and Thierry Kogej and describes how rxnpipeline
relates to it.

## rxnpipeline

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
* **Multi-step pipelines**: `BBLibrary` and `ReactionPipeline` chain reaction,
  deprotection and filter steps on labelled building-block libraries, keep the
  provenance of every product, and write CSV, SDF or SMILES files.

This repository holds only rxnpipeline. smartreact is not included or
modified; it is installed as a dependency from upstream commit `a87275a`
(see [Dependency on smartreact](#dependency-on-smartreact)).

### Installation

```bash
pip install "rxnpipeline @ git+https://github.com/sunghunbae/rxnpipeline"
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
| `load_templates`, `load_rules` | The reaction catalogue (`available_reactions()`, `print_reactions()`) |
| `KeyGenerator`, `preprocess_smiles` | smartreact's functional-group keys of the library molecules, computed once and reused across `react()` steps |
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

```python
import logging

from rdkit import Chem
from rxnpipeline import BBLibrary, ReactionPipeline

logging.basicConfig(level=logging.INFO)  # optional: one summary line per step

if __name__ == "__main__":  # required in scripts when n_cores > 1
    acids = BBLibrary("/data/bb/acids.sdf", name_property="ID").clean("acids")
    amines = BBLibrary.from_smiles("/data/bb/amines.smi").clean("amines")

    result = (
        ReactionPipeline(acids)
        .react(amines, reaction_list=["amide_coupling"])  # acids x amines
        .deprotect()   # e.g. Boc removed from the amide products
        .unique()      # one record per deprotected structure
        .react(amines, reaction_list=["snar_amine"], n_cores=8)
        .deprotect()
        .unique()
        .filter(lambda smi, name: Chem.MolFromSmiles(smi).GetNumHeavyAtoms() <= 35,
                name="heavy_atoms<=35")
        .write_csv("/data/out/products.csv")  # provenance + MW, TPSA, QED, ...
        .write_sdf("/data/out/products.sdf")  # same columns as SD properties
        .write_smi("/data/out/products.smi")
    )
    print(result)          # ReactionPipeline(n=..., records=..., steps=...)
    print(result.history)  # ['react(amide_coupling)', 'deprotect', 'unique', ...]
    library = result.to_dict()  # {smiles: name}
```

Product names join the reactant names, e.g. `FNic_BocPip_morpholine` for the
product of acid `FNic`, then amine `BocPip`, then amine `morpholine`.

| Method | What it does |
| --- | --- |
| `react(partner, reaction_list="all", *, n_cores=1, unique=True, progress=True, ...)` | Enumerate current library x `partner` with the bundled and/or custom reactions in `reaction_list`; keeps one record per product unless `unique=False`; shows a progress bar (pairs done, rate, time left, products) unless `progress=False` |
| `deprotect(deprotections=None)` | Remove protecting groups from the library and the records |
| `unique()` | Keep one record per final structure, e.g. after `deprotect()` merges products |
| `filter(predicate, name)` | Keep molecules where `predicate(smiles, name)` is true |
| `pipe(step, name)` | Apply any `step(library) -> {smiles: name}` function |
| `write_csv(path, *, properties=True)` | One row per product record, with molecular properties |
| `write_sdf(path, *, properties=True)` | Same records as `write_csv`: final structures (2D) titled by name, every CSV column as an SD property |
| `write_smi(path, *, delimiter=" ", header=False)` | `SMILES name` lines, readable with `BBLibrary.from_smiles()` |
| `to_dict()`, `records`, `history` | Current library, `ProductRecord`s of the last `react()`, and step labels |

The output methods return the same pipeline, so they can sit anywhere in the
chain. Use absolute output paths; relative ones log a warning. Bundled
reactions run in smartreact's `ReactionEnumerator`; see the
[reaction_pipeline](notebooks/reaction_pipeline.ipynb) notebook for a
runnable walkthrough.

Custom reactions go into `reaction_list` as `Reaction(name, smarts)` objects.
Whatever `reaction_list` holds is exactly what runs:

```python
from rxnpipeline import Reaction

n_alk = Reaction("n_alkylation", "[NX3;H1,H2;!$(NC=O):1].[CH2:2][Br,Cl,I]>>[N:1][C:2]")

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

### Deprotection

Vendor building blocks often carry protecting groups (Boc, Fmoc, TBDMS, etc.)
that survive reaction conditions: enumerate with the protected building
blocks, then deprotect the products. `deprotect_smiles` uses 22 of the 25
built-in RDKit `rdDeprotect` rules plus 13 custom rules. Three built-in amine
rules are left out by default because they would also undo bonds formed by
the enumerated reaction:

* N-acetyl and N-benzoyl would cleave amides from `amide_coupling` with acetic
  or benzoic acid; use `get_deprotections(include_n_acyl=True)` to turn them
  back on.
* N-para-methoxyphenyl (PMP) would strip the 4-methoxyphenyl group from
  products of p-anisidine (e.g. `snar_amine` or Buchwald-Hartwig); use
  `get_deprotections(include_pmp=True)` to turn it back on.

```python
from smartreact import ReactionEnumerator
from rxnpipeline import deprotect_smiles, get_deprotections

with ReactionEnumerator(n_cores=1) as enumerator:
    results = enumerator.enumerate_pair(
        "O=C(OC(C)(C)C)Nc1ccc(Br)nc1",  # Boc-protected amine + aryl bromide
        "c1ccc(B(O)O)cc1",               # phenylboronic acid
    )
for r in results:
    print(r.reaction_name, [deprotect_smiles(p) for p in r.products])

for d in get_deprotections():
    print(d.deprotection_class, d.abbreviation, d.full_name)
```

| Class | Custom groups |
| --- | --- |
| Thiol | Trt (trityl), Acm (acetamidomethyl), StBu (tert-butylthio), PMB |
| Acid (ester) | tBu, Me, Et, Bn (skips carbamates like Boc/Cbz) |
| Amine | Alloc (allyloxycarbonyl), Ns (nosyl), Troc |
| Alcohol | TBDPS (tert-butyldiphenylsilyl), Allyl |

### Multi-step pipelines

* `BBLibrary` is a `{canonical_smiles: name}` library in which every molecule
  also has a **label** naming its source. It reads one or more SDF files
  (names from any SDF property), a `.smi` file with `BBLibrary.from_smiles()`,
  or a dict with `BBLibrary.from_dict()`. Libraries join with
  `BBLibrary.combine(a, b, ...)` or `a + b`; `.subset(*labels)`, `.labels`,
  `.get_labels()` and `.label_counts()` work with the labels.
* `.clean()` cleans all molecules together and returns a new library. Each
  molecule keeps its own label and the log has one summary per label;
  `.clean("amines")` puts them all under one shared label instead. When
  molecules from different files clean to the same structure, the first name
  and label are kept.
* Reading SDF files and `.clean()` take `n_cores` (`0` or `-1` = all CPUs)
  and show a progress bar unless `progress=False`; the result does not depend
  on `n_cores`.
* `.save(path)` writes a processed library, labels included, and
  `BBLibrary.load(path)` reads it back unchanged, so large SDF files only have
  to be read and cleaned once.
* `ReactionPipeline` runs the steps. Each step returns a **new** pipeline, so
  intermediate results can be reused and inputs are never modified. The
  products of one `react()` step are the first reactants of the next.

Reading several SDF files, cleaning them together and saving the result once:

```python
from rxnpipeline import BBLibrary

if __name__ == "__main__":  # required in scripts when n_cores > 1
    # one label per file: the file name ("amines_A", "amines_B") ...
    amines = BBLibrary(["/data/bb/amines_A.sdf", "/data/bb/amines_B.sdf"],
                       name_property="ID", n_cores=8)
    # ... or chosen ones: BBLibrary({"enamine": path_a, "mcule": path_b}, ...)
    # ... or one shared label: BBLibrary([path_a, path_b], label="amines", ...)
    amines = amines.clean(n_cores=8)         # per-label summaries, labels kept
    # amines.clean("amines", n_cores=8)      # all under the shared label "amines"
    amines.save("/data/bb/amines_clean.smi.gz")

    # files whose names are in different SDF properties: read, then combine
    vendor_c = BBLibrary("/data/bb/amines_C.sdf", name_property="Catalog_ID")
    amines = (amines + vendor_c).clean()

# later, in another session
amines = BBLibrary.load("/data/bb/amines_clean.smi.gz")
amines.label_counts()           # {'amines_A': 2010, 'amines_B': 1044}
from_a = amines.subset("amines_A")
```

Generated names (`mol_1`, `mol_2`, ... for records without a name) are
numbered across all files of one `BBLibrary(...)` call. `combine()` warns when
two molecules end up with the same name; give the libraries different
`fallback_prefix` values to avoid that.

The saved file is tab-separated text, gzip-compressed when the path ends in
`.gz` (about 10x smaller than plain text and far smaller than the SDF):

```text
# rxnpipeline-bblibrary v1 rdkit=2026.09.3 n=3054
smiles	name	label
Nc1ccccc1N	Z0000000	amines_A
```

It can be read without rxnpipeline, e.g. with
`pandas.read_csv(path, sep="\t", skiprows=1)` (not `comment="#"`: `#` is a
triple bond in SMILES) or
`BBLibrary.from_smiles(path, delimiter="\t", header=True)`. `load()` checks
the header and the molecule count (a truncated file raises `ValueError`) and
warns when the file was written with another RDKit version; then
`load(path, validate=True)` re-canonicalizes every SMILES. `save()` refuses
names and labels containing tabs or line breaks.

A full pipeline:

```python
import logging

from rdkit import Chem
from rxnpipeline import BBLibrary, ReactionPipeline

logging.basicConfig(level=logging.INFO)  # optional: one summary line per step

if __name__ == "__main__":  # required in scripts when n_cores > 1
    acids = BBLibrary("/data/bb/acids.sdf", name_property="ID").clean("acids")
    amines = BBLibrary.from_smiles("/data/bb/amines.smi").clean("amines")

    result = (
        ReactionPipeline(acids)
        .react(amines, reaction_list=["amide_coupling"])  # acids x amines
        .deprotect()   # e.g. Boc removed from the amide products
        .unique()      # one record per deprotected structure
        .react(amines, reaction_list=["snar_amine"], n_cores=8)
        .deprotect()
        .unique()
        .filter(lambda smi, name: Chem.MolFromSmiles(smi).GetNumHeavyAtoms() <= 35,
                name="heavy_atoms<=35")
        .write_csv("/data/out/products.csv")  # provenance + MW, TPSA, QED, ...
        .write_sdf("/data/out/products.sdf")  # same columns as SD properties
        .write_smi("/data/out/products.smi")
    )
    print(result)          # ReactionPipeline(n=..., records=..., steps=...)
    print(result.history)  # ['react(amide_coupling)', 'deprotect', 'unique', ...]
    library = result.to_dict()  # {smiles: name}
```

Product names join the reactant names, e.g. `FNic_BocPip_morpholine` for the
product of acid `FNic`, then amine `BocPip`, then amine `morpholine`.

| Method | What it does |
| --- | --- |
| `react(partner, reaction_list="all", *, n_cores=1, unique=True, progress=True, ...)` | Enumerate current library x `partner` with the bundled and/or custom reactions in `reaction_list`; keeps one record per product unless `unique=False`; shows a progress bar (pairs done, rate, time left, products) unless `progress=False` |
| `deprotect(deprotections=None)` | Remove protecting groups from the library and the records |
| `unique()` | Keep one record per final structure, e.g. after `deprotect()` merges products |
| `filter(predicate, name)` | Keep molecules where `predicate(smiles, name)` is true |
| `pipe(step, name)` | Apply any `step(library) -> {smiles: name}` function |
| `write_csv(path, *, properties=True)` | One row per product record, with molecular properties |
| `write_sdf(path, *, properties=True)` | Same records as `write_csv`: final structures (2D) titled by name, every CSV column as an SD property |
| `write_smi(path, *, delimiter=" ", header=False)` | `SMILES name` lines, readable with `BBLibrary.from_smiles()` |
| `to_dict()`, `records`, `history` | Current library, `ProductRecord`s of the last `react()`, and step labels |

The output methods return the same pipeline, so they can sit anywhere in the
chain. Use absolute output paths; relative ones log a warning. Bundled
reactions run in smartreact's `ReactionEnumerator`; see the
[reaction_pipeline](notebooks/reaction_pipeline.ipynb) notebook for a
runnable walkthrough.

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

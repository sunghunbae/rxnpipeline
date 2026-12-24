# Changelog for rxnpipeline

This follows the guideline on [keep a changelog](https://keepachangelog.com/en/1.1.0/).

## [0.5.0] - 2026-12-24

### Added

- `ReactionPipeline.write_html(filename, *, limit=50)` writes the first `limit` rows of `write_csv()` (`None` = all rows) as one self-contained HTML file: the same columns and values, with an RDKit SVG drawing above each `reactant_a`, `reactant_b`, `product` and `deprotected` SMILES. Each distinct structure is stored once as an SVG `<symbol>` and referenced with `<use>`, so repeated building blocks do not grow the file
- `ReactionPipeline.write_pdf(filename, *, limit=50)` writes the same rows to a landscape A4 PDF, one block per row with the four structures, their SMILES and the other columns. Each distinct structure is rendered once and stored once in the PDF
- Both log (INFO) and note in the file how many rows `limit` left out, reject a negative or non-integer `limit` before opening the file, and count structures RDKit cannot draw in a warning (the row is still written, with its SMILES)
- `ReactionPipeline(report_unreacted=False)` and `react(report_unreacted=None)`: with True, every `react()` step logs (INFO) the SMILES and name of each reactant of the library and of the partner that gave no product (no matching template, or only invalid products). `react()` overrides the constructor setting for one step; derived pipelines inherit it
- Every `react()` step now logs the number of reactants, reacted and unreacted reactants of the library and of the partner, whatever `report_unreacted` is

### Changed

- `reportlab>=3.6` added as an optional dependency (`pip install "rxnpipeline[pdf]"`); `write_pdf()` imports it lazily and raises `ImportError` with the install command when it is missing. CI installs it

## [0.4.0] - 2026-12-23

### Added

- `setup_logging(level=logging.INFO)` convenience function that configures the `rxnpipeline` logger with a formatter including timestamps (`%(asctime)s`) and function names (`%(funcName)s`), so log messages show when and where they were emitted without requiring users to configure `logging.basicConfig` manually
- Cached `Chem.Mol` objects in both `BBLibrary._mols` and `ReactionPipeline._mols` (`{smiles: Mol}`), populated during construction and shared with derived pipelines. `get_mols()` on both classes returns a copy. When running serially (`n_cores=1`), `property()` and `write_sdf()` use the cached Mol objects to skip redundant `Chem.MolFromSmiles` calls, speeding up property computation and molblock generation
- `ReactionPipeline(library, *, limit=None, shuffle=False, random_seed=2026)`: three new constructor arguments for small-scale testing. `react()` shuffles the partner library with the given `random_seed` when `shuffle=True`, then takes only the first `limit` building blocks (skipping the rest). `react()` accepts the same three keyword arguments to override the class defaults for one call; `None` means "use the class setting"
- `BBLibrary.write_polars()` returns a Polars DataFrame with `smiles`, `name`, `label` columns
- `ReactionPipeline.write_polars()` returns a Polars DataFrame matching `write_csv()` columns (including property columns when `property()` has been called). Polars is an optional dependency (`pip install rxnpipeline[polars]`)

### Changed

- `polars>=0.20` added as an optional dependency (`[project.optional-dependencies].polars`); `write_polars()` imports it lazily, so it is only required when called

## [0.3.0] - Unreleased

### Added

- `ReactionPipeline.property(*, n_cores=None, progress=None)` method that computes and caches molecular properties (`PROPERTY_COLUMNS`: MW, heavy atoms, rotatable bonds, TPSA, QED, LogP, HBD, HBA) for all current structures in the pipeline. Call it before `write_csv()` or `write_sdf()` to include the property columns in the output

### Changed

- `write_csv()` and `write_sdf()` no longer accept a `properties` parameter. Property columns are included automatically when the property cache is non-empty (i.e. when `property()` has been called), and omitted otherwise. The `n_cores` and `progress` parameters on `write_csv()` are removed (they were only used for property computation); `write_sdf()` retains them for molblock computation
- Version is now managed via `[tool.pixi.workspace] version` in `pyproject.toml` (static) instead of dynamically from `__init__.py` via hatch

## [0.2.0] - Unreleased

### Added

- Property columns `logp` (Crippen LogP, `Crippen.MolLogP`, 2 decimals), `hbd` and `hba` (hydrogen-bond donors and acceptors, `rdMolDescriptors.CalcNumHBD` / `CalcNumHBA`, the same counts as `Descriptors.NumHDonors` / `NumHAcceptors`), computed by `compute_properties()` and written by `write_csv()` and `write_sdf()`

### Changed

- `PROPERTY_COLUMNS` and `CSV_COLUMNS` end with `logp`, `hbd` and `hba`, so CSV rows and SDF records have 16 columns instead of 13; the first 13 columns and their values are unchanged
- `get_deprotections()` leaves out RDKit's Acetal/Ketal rule by default (21 of the 25 built-in rules, 43 rules in all); `get_deprotections(include_acetal_ketal=True)` and the new `ACETAL_KETAL_RULES` bring it back. The rule turns a ketal into an alcohol instead of the ketone (`O=C(O)C1CCC2(CC1)OCCO2` gave `O=C(O)C1CCC(O)CC1`) and opened ketals that are permanent ring systems, sometimes keeping the wrong fragment (2,2-dimethyl-1,3-benzodioxole and acetonide acids gave `CC(C)O`, losing the acid). This changes the default output of `deprotect_smiles()`, `deprotect()` and `react(deprotect=True)` for ketal-containing molecules

### Fixed

- `react(deprotect=True)`: when building blocks were merged because they gave the same deprotected (capped) molecule, e.g. the Boc- and Cbz-protected forms of one acid, the records kept the first building block's name but the SMILES of the last one, so `reactant_a`/`reactant_b` and their `*_name` columns could disagree. The records now carry the SMILES of the building block whose name they show; products were not affected
- `BBLibrary.clean()`: upstream `clean_smiles` can produce SMILES that RDKit cannot parse back (e.g. neutralising the cyclopentadienide anion `[c-]1cccc1` gives `c1cccc1` which fails kekulisation); these are now rejected and counted as cleaning failures instead of silently entering the library

## [0.1.0] - Unreleased

First release as a separate add-on package. These features were first written
as changes to a fork of smartreact and are now built on smartreact's public
API at upstream commit `a87275a`, whose files are no longer modified.

### Added

- `BBLibrary`: a read-only `{canonical_smiles: name}` mapping in which every molecule also has a label naming its source. `BBLibrary(n_cores=1, progress=True)` starts an empty library holding these settings, which every derived library keeps; files are added in a fluent chain with `append_sdf(path, name_property="_Name", *, label=None, fallback_prefix="mol")` (each SDF file with its own name property) and `append_smiles(path, ...)`, labelled by file name unless `label=` is given. A label that is empty or contains a tab or a line break raises `ValueError` when it is set (`append_sdf()`, `append_smiles()`, `from_dict()`, `label()`), since `save()` could not store it. Generated names skip names already in the library, a SMILES already present keeps its first name and label, and a warning is logged when an appended file brings shared names. `BBLibrary.from_dict()` and `load()` start from a mapping or a saved library. `BBLibrary.combine()` and `a + b` join libraries (first name and label kept for duplicate SMILES, warning on shared names); `labels`, `get_labels()`, `label_counts()` and `subset(*labels)` work with the labels; `label(new_label)` puts all molecules under one label and `label(old_label, new_label)` renames one label (both return a new library). `clean()` cleans all molecules together and returns a new library in which each molecule keeps its label, logging one summary per label; for one shared label use `lib.label("name").clean()`. `append_sdf()` and `clean()` use the library's `n_cores` (workers read their own byte range of the SDF, so no molecule data is sent to them) and show a `tqdm` progress bar unless `progress=False`; `clean(n_cores=..., progress=...)` overrides them for one call. `save(path)` and `BBLibrary.load(path, validate=False)` store a library as tab-separated `smiles`, `name` and `label` columns, gzip-compressed for `*.gz`, with a header holding the format version, RDKit version and molecule count. `compute_keys(n_cores=None, progress=None)` stores smartreact's functional-group keys of every molecule (all key rules), kept by derived libraries for the SMILES they keep and shown by `has_keys` and `get_keys()`; `save()` then writes format `v2` with a `keys` column and a fingerprint of the key rules, and `load()` restores the keys (dropped with a warning when the rules have changed). An empty SDF gives an empty library
- `ReactionPipeline`: an immutable pipeline whose steps each return a new pipeline: `react()`, `deprotect()`, `unique()`, `filter()` and `pipe()`. `ReactionPipeline(library, n_cores=1, progress=True)` holds the settings used by `react()`, `write_csv()` and `write_sdf()` of every derived pipeline, each of which accepts `n_cores=` / `progress=` overrides. `react()` computes functional-group keys only for the key rules the selected bundled reactions use (none for custom-only steps), uses keys stored on a `BBLibrary`, caches them across steps with the rules checked, keeps a record for every route to a product (`unique()` keeps one per product; `react()` has no `unique` argument), logs when key computation and enumeration start and shows `tqdm` progress bars for both unless `progress=False`, and parses every new product once with RDKit, dropping (and logging with reactants, reaction and reason) products it cannot parse, since neither enumerator sanitizes its products; `deprotect(progress=None)` also shows one over the distinct structures it deprotects. `write_csv()`, `write_sdf()` and `write_smi()` write the records with provenance and molecular properties, which `write_csv()` and `write_sdf()` compute once per structure in a process pool when `n_cores > 1` (identical output) and cache for the pipeline and every pipeline derived from it, so writing both files, or writing again after `unique()`, `filter()` or `deprotect()`, only computes structures not seen before. `write_sdf()` likewise computes the 2D molblock of each final structure once, in a process pool when `n_cores > 1` (workers receive only SMILES), caches it in the same way (about 1-3 kB per structure) and writes the SD text directly, byte-identical to `Chem.SDWriter`; on 10,920 amide products a first `write_sdf()` takes 2.9 s with 8 cores (6.0 s with 1) instead of 7.3 s, and a later one 0.14 s. A structure whose molblock fails is written as an empty molecule and logged with its SMILES; `to_dict()`, `records` and `history` give the current state
- `Reaction(name, smarts)`: a custom two-component reaction, checked when it is created. `react(reaction_list=...)` takes a bundled name or `"all"`, a `Reaction`, a list mixing them, or a `{name: smarts}` dict. `react(custom_reactions=...)` is accepted but deprecated
- `CustomReactionEnumerator`: runs custom reaction SMARTS on reactant pairs in both orientations, serially or in a process pool that receives only the `{name: smarts}` mapping and fails fast when a spawn/forkserver script lacks an `if __name__ == "__main__":` guard. Replaces the `custom_reactions` argument the fork had added to smartreact's `ReactionEnumerator`
- `find_reactions(a, b, product, reaction_list="all")`: names of the bundled and/or custom reactions that make `product` from `a` and `b` in either order
- `react(deprotect=True, deprotections=...)`: pre-deprotect building blocks before enumeration. Accepts an optional `deprotections` rule list (default: `get_deprotections()`). Each deprotection site is capped with an inert `[Xe]` atom (using isotope-tag comparison to identify freed sites without scrambling stereochemistry), the capped libraries are enumerated as usual, and every product is uncapped afterward. This avoids the conflict where `deprotect()` would undo a bond the reaction just formed (e.g. esterification products hydrolysed by the methyl-ester rule, or `amine_sulfonation` products reversed by the tosyl rule). Building blocks without protecting groups pass through unchanged. A building block whose deprotected structure is not a valid molecule (e.g. RDKit's Acetal/Ketal rule opening a 2-alkoxychromane breaks its benzene ring) is kept protected with a warning instead of raising `AtomKekulizeException`
- `deprotect_smiles()` and `get_deprotections()`: post-enumeration removal of protecting groups with 22 of the 25 RDKit `rdDeprotect` rules plus 22 custom rules. Nine of them remove SEM, Boc, Cbz, Ts, Fmoc, Alloc, Troc, Trt and THP from aromatic ring nitrogens (indoles, azoles) and restore the N-H. Three more remove Bn, PMB and MOM from aromatic ring nitrogens but are opt-in (`include_aromatic_n_alkyl=True`, `AROMATIC_N_ALKYL_RULES`) because `sn2_nheterocycle` makes the same N-alkyl azoles; the THP, Bn, PMB and MOM rules skip ring N next to C=O/C=S (pyridones, uracils) and charged ring N. The new aromatic-N rules are needed because RDKit's SEM rule leaves that N without its hydrogen (`c1cnnc1` from SEM-pyrazole), and its Boc, Cbz, Ts and Fmoc rules match only aliphatic N. The tBu, Me, Et and Bn ester rules need a carbon on the carbonyl (`$(C(=O)[#6])`), so they no longer turn N-Boc or N-Cbz azoles into N-COOH or carbonates into carbonic acid, and the allyl ether rule skips allyl carbamates, so Alloc on an aromatic N is kept rather than cut to N-COOH. The N-acetyl and N-benzoyl rules (`include_n_acyl=True`, `N_ACYL_RULES`) and the N-PMP rule (`include_pmp=True`, `PMP_RULES`) are opt-in because they would undo bonds formed by `amide_coupling`, `snar_amine` and Buchwald-Hartwig reactions. `deprotect_smiles()` returns `None` with a warning when the deprotected structure is not a valid molecule (e.g. `c1cnnc1` from SEM-pyrazole with RDKit's SEM rule), so `deprotect()` keeps the original SMILES and counts it as failed instead of passing on a SMILES that `write_csv()` / `write_sdf()` cannot compute properties for
- Error messages and warnings name the molecule that caused them: an RDKit error inside `deprotect_smiles()` or `react(deprotect=True)` pre-deprotection is logged with the building block's SMILES (which is kept protected, or counted as failed by `deprotect()`); an error during enumeration raises `RuntimeError` naming the reactant pair, found by re-running the chunk's pairs one at a time and shown with the original (uncapped) SMILES; a product that cannot be uncapped is dropped and logged with its reactants; custom reactions log RDKit errors and unparseable reactants with the reaction name and reactant SMILES instead of skipping them silently; `filter()` and `pipe()` re-raise a failing predicate or step as `RuntimeError` naming the molecule or step; `clean()` drops a molecule whose `clean_smiles()` raises and logs it with the error and SMILES instead of stopping the run; `append_smiles()` shows the unparseable SMILES of a skipped line
- `available_reactions()` and `print_reactions(detailed=False)`: the bundled smartreact reactions, their template counts and reactant categories
- `ProductRecord` dataclass and `compute_properties()`
- README sections in the order installation, dependency on smartreact (pinned commit, smartreact API used, what stays upstream), reaction catalogue, reaction lookup, custom reactions, deprotection and multi-step pipelines
- Notebooks `reaction_pipeline`, `preprocessing_pipeline` and `two_step_streaming_enumeration`
- `patches/0001-Fix-parallel-enumeration-under-spawn-and-forkserver.patch`: a proposed smartreact fix for parallel enumeration under the `spawn` and `forkserver` start methods, applying cleanly to `a87275a`

# Changelog for rxnpipeline

This follows the guideline on [keep a changelog](https://keepachangelog.com/en/1.1.0/).

## [0.1.0] - Unreleased

First release as a separate add-on package. These features were first written
as changes to a fork of smartreact and are now built on smartreact's public
API at upstream commit `a87275a`, whose files are no longer modified.

### Added

- `BBLibrary`: a read-only `{canonical_smiles: name}` mapping in which every molecule also has a label naming its source. It is read from one or more SDF files (a path, a list of paths labelled by file name, a `{label: path}` mapping, or a list with one shared `label=`; names from any SDF property, generated names numbered across all files), from a `.smi` file with `BBLibrary.from_smiles()`, or wrapped from a dict with `from_dict()`. `BBLibrary.combine()` and `a + b` join libraries (first name and label kept for duplicate SMILES, warning on shared names); `labels`, `get_labels()`, `label_counts()` and `subset(*labels)` work with the labels. `clean()` cleans all molecules together and returns a new library; with no argument each molecule keeps its label and one summary per label is logged, `clean("name")` puts all molecules under that shared label. Reading SDF files and `clean()` take `n_cores` (workers read their own byte range of the SDF, so no molecule data is sent to them) and show a `tqdm` progress bar unless `progress=False`. `save(path)` and `BBLibrary.load(path, validate=False)` store a library as tab-separated `smiles`, `name` and `label` columns, gzip-compressed for `*.gz`, with a header holding the format version, RDKit version and molecule count. An empty SDF gives an empty library
- `ReactionPipeline`: an immutable pipeline whose steps each return a new pipeline: `react()`, `deprotect()`, `unique()`, `filter()` and `pipe()`. `react()` caches functional-group keys across steps, supports `n_cores`, keeps one record per unique product by default (`unique=False` keeps every route) and shows a `tqdm` progress bar unless `progress=False`. `write_csv()`, `write_sdf()` and `write_smi()` write the records with provenance and molecular properties; `to_dict()`, `records` and `history` give the current state
- `Reaction(name, smarts)`: a custom two-component reaction, checked when it is created. `react(reaction_list=...)` takes a bundled name or `"all"`, a `Reaction`, a list mixing them, or a `{name: smarts}` dict. `react(custom_reactions=...)` is accepted but deprecated
- `CustomReactionEnumerator`: runs custom reaction SMARTS on reactant pairs in both orientations, serially or in a process pool that receives only the `{name: smarts}` mapping and fails fast when a spawn/forkserver script lacks an `if __name__ == "__main__":` guard. Replaces the `custom_reactions` argument the fork had added to smartreact's `ReactionEnumerator`
- `find_reactions(a, b, product, reaction_list="all")`: names of the bundled and/or custom reactions that make `product` from `a` and `b` in either order
- `deprotect_smiles()` and `get_deprotections()`: post-enumeration removal of protecting groups with 22 of the 25 RDKit `rdDeprotect` rules plus 13 custom rules. The N-acetyl and N-benzoyl rules (`include_n_acyl=True`, `N_ACYL_RULES`) and the N-PMP rule (`include_pmp=True`, `PMP_RULES`) are opt-in because they would undo bonds formed by `amide_coupling`, `snar_amine` and Buchwald-Hartwig reactions
- `available_reactions()` and `print_reactions(detailed=False)`: the bundled smartreact reactions, their template counts and reactant categories
- `ProductRecord` dataclass and `compute_properties()`
- README sections in the order installation, dependency on smartreact (pinned commit, smartreact API used, what stays upstream), reaction catalogue, reaction lookup, custom reactions, deprotection and multi-step pipelines
- Notebooks `reaction_pipeline`, `preprocessing_pipeline` and `two_step_streaming_enumeration`
- `patches/0001-Fix-parallel-enumeration-under-spawn-and-forkserver.patch`: a proposed smartreact fix for parallel enumeration under the `spawn` and `forkserver` start methods, applying cleanly to `a87275a`

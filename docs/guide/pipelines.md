# Multi-step pipelines

[`ReactionPipeline`][rxnpipeline.ReactionPipeline] chains reaction,
deprotection, filter and output steps in a fluent (method-chaining) API.
Every step returns a **new** pipeline; the receiver is never modified.

## Basic usage

```python
from rxnpipeline import BBLibrary, ReactionPipeline

acids  = BBLibrary.load("/data/bb/acids_clean.smi.gz")
amines = BBLibrary.load("/data/bb/amines_clean.smi.gz")

result = (
    ReactionPipeline(acids, n_cores=8)
    .react(amines, reaction_list=["amide_coupling"], deprotect=True)
    .unique()
    .react(amines, reaction_list=["snar_amine"], deprotect=True)
    .unique()
    .property()
    .write_csv("/data/out/products.csv")
    .write_sdf("/data/out/products.sdf")
)
```

## Product records

Each product carries full provenance as a
[`ProductRecord`][rxnpipeline.ProductRecord]:

| Field | Description |
| --- | --- |
| `name` | Concatenated reactant names |
| `reactant_a`, `reactant_a_name` | Pipeline library molecule |
| `reactant_b`, `reactant_b_name` | Partner library molecule |
| `reaction_name` | Which reaction was applied |
| `final` | Final product SMILES (after deprotection if applicable) |

## HTML and PDF reports

`write_html(filename, *, limit=50)` and `write_pdf(filename, *, limit=50)`
write the first `limit` rows of `write_csv()` (`None` = all rows) with a
drawing of each `reactant_a`, `reactant_b`, `product` and `deprotected`
structure. The HTML file is self-contained: each distinct structure is one
inline SVG `<symbol>`, reused with `<use>`. `write_pdf()` needs ReportLab
(`pip install "rxnpipeline[pdf]"`).

```python
result.write_html("/data/out/products.html")          # first 50 rows
result.write_pdf("/data/out/products.pdf", limit=20)
```

## Small-scale testing

```python
test = (
    ReactionPipeline(acids, n_cores=4, limit=50, shuffle=True, random_seed=42)
    .react(amines, reaction_list=["amide_coupling"], deprotect=True)
    .unique()
    .property()
    .write_csv("/data/out/test_50.csv")
)
```

| Parameter | Constructor default | `react()` default | Meaning |
| --- | --- | --- | --- |
| `limit` | `None` (no limit) | `None` (use class setting) | Max partner BBs per step |
| `shuffle` | `False` | `None` (use class setting) | Randomise partner order before limiting |
| `random_seed` | `2026` | `None` (use class setting) | Seed for the shuffle |
| `report_unreacted` | `False` | `None` (use class setting) | Also log SMILES and name of each reactant that gave no product |

Every `react()` step logs the number of reactants, reacted and unreacted
reactants of the library and of the partner, whatever `report_unreacted` is.

## Parallel runs and the spawn start method

With `n_cores > 1`, scripts must protect their entry point:

```python
if __name__ == "__main__":
    result = ReactionPipeline(acids, n_cores=8).react(...)
```

See the [ReactionPipeline API reference](../api/pipeline.md) for all methods.

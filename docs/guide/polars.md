# Polars output

Both [`BBLibrary`][rxnpipeline.BBLibrary] and
[`ReactionPipeline`][rxnpipeline.ReactionPipeline] have a `write_polars()`
method that returns a [Polars](https://pola.rs/) DataFrame.  Polars is an
optional dependency:

```bash
pip install "rxnpipeline[polars] @ git+https://github.com/sunghunbae/rxnpipeline"
```

## BBLibrary

```python
df = lib.write_polars()
# Columns: smiles, name, label
```

## ReactionPipeline

```python
df = result.write_polars()
# Without .property(): name, reactant_a, reactant_a_name, reactant_b,
#   reactant_b_name, reaction_name, product, deprotected
# With .property(): ... plus mw, heavy_atoms, rotatable_bonds, tpsa,
#   qed, logp, hbd, hba
```

## Example: filtering with Polars

```python
import polars as pl

drug_like = df.filter((pl.col("mw") < 500) & (pl.col("qed") > 0.5))
```

See the [notebooks/write_polars.ipynb](https://github.com/sunghunbae/rxnpipeline/blob/main/notebooks/write_polars.ipynb)
notebook for a full walkthrough.

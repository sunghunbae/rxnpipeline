# rxnpipeline

**Multi-step reaction pipelines, custom reactions and deprotection on
[smartreact](https://github.com/MolecularAI/smartreact).**

rxnpipeline wraps smartreact's `ReactionEnumerator` behind a fluent,
method-chaining API that keeps the full provenance of every product.
It re-uses smartreact's reaction definitions, functional-group keys and
public API, without changing it, to add:

* **Building block libraries**: [`BBLibrary`][rxnpipeline.BBLibrary]
  saves building blocks from one or more SDF or SMILES files.
* **Multi-step pipelines**: [`ReactionPipeline`][rxnpipeline.ReactionPipeline]
  chains reaction, deprotection and filter steps on building-block libraries,
  keeps the provenance of every product, and writes CSV, SDF, SMILES or
  Polars DataFrame output.
* **Logging**: [`setup_logging()`][rxnpipeline.setup_logging] configures the
  `rxnpipeline` logger with timestamps and function names.
* **Mol caching**: both `BBLibrary` and `ReactionPipeline` cache
  `Chem.Mol` objects for every molecule, speeding up property computation and
  SDF molblock generation.
* **Small-scale testing**: `ReactionPipeline(limit=N, shuffle=True)` randomly
  samples *N* building blocks from each partner library so you can test a
  pipeline on a subset before running the full enumeration.

## Quick example

```python
import rxnpipeline
from rxnpipeline import BBLibrary, ReactionPipeline

rxnpipeline.setup_logging()

if __name__ == "__main__":
    acids = (
        BBLibrary(n_cores=8)
        .append_sdf("/data/bb/acids.sdf", name_property="ID")
        .label("acids")
        .clean()
    )
    amines = (
        BBLibrary(n_cores=8)
        .append_sdf("/data/bb/amines.sdf", name_property="ID")
        .label("amines")
        .clean()
    )

    result = (
        ReactionPipeline(acids, n_cores=8)
        .react(amines, reaction_list=["amide_coupling"])
        .deprotect()
        .unique()
        .react(amines, reaction_list=["snar_amine"])
        .deprotect()
        .unique()
        .property()
        .write_csv("/data/out/products.csv")
        .write_sdf("/data/out/products.sdf")
    )
```

## Citation

If you use smartreact in your work, please cite the preprint:
[doi.org/10.26434/chemrxiv.15006435](https://doi.org/10.26434/chemrxiv.15006435/v1)

## License

rxnpipeline is licensed under the
[Apache License, Version 2.0](https://github.com/sunghunbae/rxnpipeline/blob/main/LICENSE),
the same license as smartreact.

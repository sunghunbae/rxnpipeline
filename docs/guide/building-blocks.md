# Building block libraries

[`BBLibrary`][rxnpipeline.BBLibrary] is an immutable `{canonical_smiles: name}`
mapping of building blocks.  Every method returns a **new** library; the
original is never modified.

## Reading building blocks

```python
from rxnpipeline import BBLibrary

# From an SDF file (name from the _Name field, or a custom property)
lib = BBLibrary(n_cores=4, progress=True).append_sdf("/data/bb/amines.sdf")
lib = BBLibrary().append_sdf("/data/bb/amines.sdf", name_property="ID")

# From a SMILES file (space- or tab-separated: SMILES, name)
lib = BBLibrary().append_smiles("/data/bb/amines.smi")

# From a dict
lib = BBLibrary.from_dict({"CCN": "ethylamine", "CC(C)N": "isopropylamine"})
```

## Labels and combining libraries

```python
acids  = BBLibrary().append_sdf("/data/acids.sdf").label("acids")
amines = BBLibrary().append_sdf("/data/amines.sdf").label("amines")

combined = BBLibrary.combine(acids, amines)  # or acids + amines
print(combined.labels)        # ['acids', 'amines']
print(combined.label_counts())  # {'acids': 50, 'amines': 100}
```

## Cleaning

```python
clean = lib.clean()  # RDKit sanitization + salt stripping
```

## Saving and loading

```python
lib.save("/data/bb/amines_clean.smi.gz")   # gzipped SMILES
back = BBLibrary.load("/data/bb/amines_clean.smi.gz")
```

## Mol cache and accessors

Both `BBLibrary` and `ReactionPipeline` cache `Chem.Mol` objects internally.

```python
mols = lib.get_mols()   # {smiles: Chem.Mol} — a copy
```

See the [BBLibrary API reference](../api/buildingblock.md) for all methods.

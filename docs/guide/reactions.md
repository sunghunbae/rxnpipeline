# Reaction catalogue

rxnpipeline re-uses smartreact's bundled two-component reactions.

## Listing available reactions

```python
from rxnpipeline import available_reactions, print_reactions

names = available_reactions()   # sorted list of reaction names
print_reactions()               # prints a summary table to stdout
print_reactions(detailed=True)  # includes SMARTS and functional-group keys
```

## Reaction lookup

```python
from rxnpipeline import find_reactions

matches = find_reactions(
    "OC(=O)c1cccnc1",   # acid
    "CCN",               # amine
    "CCNC(=O)c1cccnc1", # expected product
)
# -> ["amide_coupling"]
```

See the [Reactions API reference](../api/catalog.md) for details.

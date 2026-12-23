# Deprotection

rxnpipeline supports two deprotection strategies — **pre-enumeration**
(preferred) and **post-enumeration** — using 43 rules (21 built-in RDKit
`rdDeprotect` rules + 22 custom rules).

## Pre-enumeration: `react(deprotect=True)` (preferred)

Deprotects building blocks **before** enumeration.  Freed sites are
temporarily capped with an inert `[Xe]` atom so they cannot participate
in the reaction.  After enumeration the caps are removed.

```python
result = (
    ReactionPipeline(acids)
    .react(amines, reaction_list="all", deprotect=True)
)
```

Because the deprotection happens before the reaction, it can never undo
a bond that the reaction just formed.

## Post-enumeration: `.deprotect()` and `deprotect_smiles()`

Applies deprotection to the **products** after enumeration.  This can
occasionally undo a bond the reaction just formed (e.g. the methyl-ester
rule hydrolysing an esterification product).

```python
from rxnpipeline import ReactionPipeline, deprotect_smiles

result = (
    ReactionPipeline(acids)
    .react(amines, reaction_list="all")
    .deprotect()
    .unique()
)

# Standalone function
cleaned = deprotect_smiles("CC(C)(C)OC(=O)N1CCNCC1")  # -> "C1CNCCN1"
```

## Customising rules

Four built-in rules are excluded by default.  Turn them back on
selectively:

```python
from rxnpipeline import get_deprotections

rules = get_deprotections(
    include_n_acyl=True,
    include_pmp=True,
    include_acetal_ketal=True,
    include_aromatic_n_alkyl=True,
)
```

See the [Deprotection API reference](../api/deprotection.md) for the full
rule list and function signatures.

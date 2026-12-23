# Custom reactions

[`CustomReactionEnumerator`][rxnpipeline.CustomReactionEnumerator] lets you
define reactions as SMARTS and use them alongside or instead of the bundled
catalogue.

```python
from rxnpipeline import CustomReactionEnumerator, Reaction, ReactionPipeline

custom_rxn = Reaction(
    name="my_coupling",
    smarts="[C:1](=O)[OH].[NH2:2]>>[C:1](=O)[NH:2]",
)

result = (
    ReactionPipeline(acids)
    .react(amines, reaction_list=[custom_rxn])
)
```

Pass a [`Reaction`][rxnpipeline.Reaction] object (or a list mixing names
and `Reaction` objects) to `reaction_list`.

See the [Custom reactions API reference](../api/custom.md) for the full
class interface.

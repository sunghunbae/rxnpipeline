# Logging

## `setup_logging()`

[`setup_logging()`][rxnpipeline.setup_logging] configures the `rxnpipeline`
logger with timestamps and function names.  Call it once at the top of a
script or notebook:

```python
import logging
import rxnpipeline

rxnpipeline.setup_logging()                   # INFO level
rxnpipeline.setup_logging(logging.DEBUG)      # more detail
```

Log messages then look like:

```text
2026-12-23 10:30:00 [INFO] rxnpipeline.pipeline.react: react(amide_coupling; deprotect): 3 x 5 = 15 pairs ...
```

The function is idempotent — calling it twice does not add a second handler.

Without `setup_logging()`, configure the `rxnpipeline` logger yourself, e.g.
with `logging.basicConfig(level=logging.INFO)`.

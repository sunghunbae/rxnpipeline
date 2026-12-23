# Getting started

## Installation

```bash
pip install "rxnpipeline @ git+https://github.com/sunghunbae/rxnpipeline"
```

With [Polars](https://pola.rs/) support:

```bash
pip install "rxnpipeline[polars] @ git+https://github.com/sunghunbae/rxnpipeline"
```

This also installs [smartreact](https://github.com/MolecularAI/smartreact)
from upstream commit `a87275a` and [RDKit](https://www.rdkit.org/) ≥ 2023.09.

### With pixi

[pixi](https://pixi.sh/) manages Python and RDKit from conda-forge, so the
pip install only needs smartreact and rxnpipeline itself:

```bash
pixi install                           # default environment
pixi install -e dev                    # with pytest, ruff, mypy
pixi install -e notebook               # with Jupyter and ipywidgets
```

## Dependency on smartreact

rxnpipeline depends on
[smartreact](https://github.com/MolecularAI/smartreact) by Fabian Krüger and
Thierry Kogej.  It re-uses smartreact's reaction definitions,
`ReactionEnumerator`, functional-group keys and their public API without
modifying them.  rxnpipeline is a separate layer that adds building-block
management, fluent multi-step pipelines, deprotection, property computation,
and provenance tracking.

## Development

```bash
pip install -e ".[dev]"
pytest
ruff check src tests && ruff format --check src tests && mypy
```

Build the docs locally:

```bash
pip install -e ".[docs]"
mkdocs serve
```

# Copyright 2026 Sung-Hun Bae
# SPDX-License-Identifier: Apache-2.0
#
# Part of rxnpipeline, an add-on to smartreact (https://github.com/MolecularAI/smartreact).
# See NOTICE.
"""rxnpipeline: multi-step reaction pipelines, custom reactions and deprotection on smartreact."""

import logging

from .buildingblock import BBLibrary
from .catalog import available_reactions, print_reactions
from .custom import CustomReactionEnumerator
from .deprotection import (
    ACETAL_KETAL_RULES,
    AROMATIC_N_ALKYL_RULES,
    N_ACYL_RULES,
    PMP_RULES,
    deprotect_smiles,
    get_deprotections,
)
from .pipeline import (
    CSV_COLUMNS,
    PROPERTY_COLUMNS,
    ProductRecord,
    Reaction,
    ReactionPipeline,
    compute_properties,
    find_reactions,
)

__version__ = "0.4.0"


def setup_logging(level: int = logging.INFO) -> None:
    """Configure the ``rxnpipeline`` logger with timestamps and function names.

    Call this in your script or notebook **before** running the pipeline::

        import rxnpipeline
        rxnpipeline.setup_logging()

    The format is::

        2026-12-23 10:30:00 [INFO] rxnpipeline.pipeline.react: ...

    Parameters
    ----------
    level : int, default ``logging.INFO``
        Logging level for the ``rxnpipeline`` logger.
    """
    pkg_logger = logging.getLogger("rxnpipeline")
    pkg_logger.setLevel(level)
    if not pkg_logger.handlers:
        handler = logging.StreamHandler()
        handler.setFormatter(
            logging.Formatter(
                "%(asctime)s [%(levelname)s] %(name)s.%(funcName)s: %(message)s",
                datefmt="%Y-%m-%d %H:%M:%S",
            )
        )
        pkg_logger.addHandler(handler)


__all__ = [
    "ACETAL_KETAL_RULES",
    "AROMATIC_N_ALKYL_RULES",
    "CSV_COLUMNS",
    "N_ACYL_RULES",
    "PMP_RULES",
    "PROPERTY_COLUMNS",
    "BBLibrary",
    "CustomReactionEnumerator",
    "ProductRecord",
    "Reaction",
    "ReactionPipeline",
    "available_reactions",
    "compute_properties",
    "deprotect_smiles",
    "find_reactions",
    "get_deprotections",
    "print_reactions",
    "setup_logging",
]

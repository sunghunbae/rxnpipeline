# Copyright 2026 Sung-Hun Bae
# SPDX-License-Identifier: Apache-2.0
#
# Part of rxnpipeline, an add-on to smartreact (https://github.com/MolecularAI/smartreact).
# See NOTICE.
"""rxnpipeline: multi-step reaction pipelines, custom reactions and deprotection on smartreact."""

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

__version__ = "0.2.0"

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
]

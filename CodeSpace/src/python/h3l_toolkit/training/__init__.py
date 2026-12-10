"""Modular H3L BDT training with the preserved preprocessing interface."""

import ROOT

ROOT.ROOT.EnableImplicitMT()

from .config import (
    combined_period_tag,
    combined_sub_dir,
    combined_top_dir,
    format_bin_edge,
    matter_suffix,
    normalize_is_matter,
    normalize_mix_mode,
    resolve_bdt_config,
    sanitize_period_tag,
)
from .orchestration import BDTPreProcess
from .selection import (
    build_dynamic_its_selection_expr,
    join_selection_parts,
)

__all__ = [
    'BDTPreProcess',
    'build_dynamic_its_selection_expr',
    'combined_period_tag',
    'combined_sub_dir',
    'combined_top_dir',
    'format_bin_edge',
    'join_selection_parts',
    'matter_suffix',
    'normalize_is_matter',
    'normalize_mix_mode',
    'resolve_bdt_config',
    'sanitize_period_tag',
]

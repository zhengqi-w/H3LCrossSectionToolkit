"""Command-line options and JSON/YAML configuration loading for training."""

import argparse
from pathlib import Path

from ..config import resolve_config
from ..config_formats import load_document
from .config import resolve_bdt_config
from .orchestration import BDTPreProcess


def main():
    parser = argparse.ArgumentParser(description='BDT Preprocessing for H3l analysis')
    parser.add_argument('--config-file', type=str, required=True, help='Path to the configuration file (YAML/JSON)')
    parser.add_argument('--mix-mode', type=str, default='', help='Optional training mode override, e.g. cen_pt')
    args = parser.parse_args()

    config_path = Path(args.config_file)
    raw_config = load_document(config_path, config_path.read_bytes())
    if set(raw_config) & {'common', 'extends', 'include', 'config_version'}:
        raw_config = resolve_config(config_path).data

    config = resolve_bdt_config(raw_config)
    if args.mix_mode:
        config['mix_mode'] = args.mix_mode

    proc = BDTPreProcess(config)
    return proc.run()

#!/usr/bin/env python3
"""Uninstalled checkout entry point. The installed equivalent is ``h3l``."""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src" / "python"))

from h3l_toolkit.cli import legacy_main

if __name__ == "__main__":
    raise SystemExit(legacy_main())

#!/usr/bin/env python3
"""Compatible repository-local replacement for the former external skill script."""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src" / "python"))

from h3l_toolkit.cli import main

if __name__ == "__main__":
    raise SystemExit(main(["preflight", *sys.argv[1:]]))

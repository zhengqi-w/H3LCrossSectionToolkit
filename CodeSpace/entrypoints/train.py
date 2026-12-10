"""Source-tree entry point for the packaged BDT training workflow."""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / 'src' / 'python'))

from h3l_toolkit.training.cli import main


if __name__ == '__main__':
    raise SystemExit(main())

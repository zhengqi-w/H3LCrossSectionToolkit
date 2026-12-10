"""Ship runtime source assets for non-editable wheels without copying run data."""

from pathlib import Path

from setuptools import setup

root = Path(__file__).parent
data_files = []
directories = ("entrypoints", "include", "configs", "resources", "scripts", "docs", "env",
               "third_party", "cmake", "src/cpp", "src/python/h3l_toolkit", "tests")
ignored_suffixes = {".pyc", ".so", ".dylib", ".pcm", ".rootmap", ".o", ".d"}
for directory in directories:
    for parent in sorted((root / directory).rglob("*")):
        if not parent.is_dir() or "__pycache__" in parent.parts or ".git" in parent.parts:
            continue
        files = [str(path.relative_to(root)) for path in sorted(parent.iterdir())
                 if path.is_file() and path.suffix not in ignored_suffixes and path.name != ".DS_Store"]
        if files:
            data_files.append((str(Path("share/h3l-toolkit") / parent.relative_to(root)), files))
    parent = root / directory
    if parent.is_dir():
        files = [str(path.relative_to(root)) for path in sorted(parent.iterdir())
                 if path.is_file() and path.suffix not in ignored_suffixes and path.name != ".DS_Store"]
        if files:
            data_files.append((str(Path("share/h3l-toolkit") / directory), files))
data_files.append(("share/h3l-toolkit", [name for name in ("README.md", "AGENTS.md", "CMakeLists.txt")
                                        if (root / name).is_file()]))
setup(data_files=data_files)

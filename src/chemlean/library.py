"""Building programs on other programs, including the library of natural laws."""

import sys
from pathlib import Path
from types import SimpleNamespace

from chemlean.checker import SUFFIX, check_file
from chemlean.errors import ChemError

_HERE = Path(__file__).parent
# An installed package carries the library inside it; a checkout keeps it beside `src`.
LIBRARY = _HERE / "lib" if (_HERE / "lib").is_dir() else _HERE.parent.parent / "lib"
"""The folder that holds the library of natural laws."""

_loaded: dict[Path, SimpleNamespace] = {}
_loading: list[Path] = []


def use(name: str) -> SimpleNamespace:
    """Check another program and return what it defines.

    `use("gases")` looks for `gases.chem.py` beside the program that calls it, and then
    in the library. A program with any problem cannot be used.
    """
    caller = sys._getframe(1).f_globals.get("__file__")
    folders = [Path(caller).resolve().parent] if caller else []
    candidates = [(folder / f"{name}{SUFFIX}").resolve() for folder in [*folders, LIBRARY]]
    path = next((candidate for candidate in candidates if candidate.is_file()), None)
    if path is None:
        raise ChemError(f"cannot find '{name}{SUFFIX}' beside this program or in the library")
    if path in _loaded:
        return _loaded[path]
    if path in _loading:
        cycle = " -> ".join(p.name for p in [*_loading[_loading.index(path) :], path])
        raise ChemError(f"programs cannot use each other in a circle: {cycle}")
    _loading.append(path)
    try:
        result = check_file(path)
    finally:
        _loading.pop()
    if not result.ok:
        problems = (f"{path}:{p.line}: {p.message}" for p in result.problems)
        raise ChemError("\n  ".join([f"'{name}' has problems", *problems]))
    public = {key: value for key, value in result.names.items() if not key.startswith("_")}
    _loaded[path] = SimpleNamespace(**public)
    return _loaded[path]

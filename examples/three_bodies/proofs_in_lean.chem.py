"""Steps that hold for every case, because Lean has checked a proof of them.

Chemlean computes, so it can try a formula on cases, and never on all of them. Lean checks arguments.
`holds_in_lean(file, name)` says that `check_lean.py` ran Lean on a file here, and that Lean accepted
the theorem with nothing left out.

**What this trusts.** Chemlean does not run Lean. It compares the file with the fingerprint that was
written down when Lean read it. It also cannot know whether the theorem says what the claim around it
says. Read both: each claim that uses this names the theorem, and says in words what it states.
"""

import json as _json
from hashlib import sha256 as _sha256
from pathlib import Path as _Path

from chemlean import *

_HERE = _Path(__file__).resolve().parent / "lean"


def holds_in_lean(file, name):
    """Whether Lean accepted the theorem `name` in this very text of `lean/file`."""
    record = _json.loads((_HERE / "checked.json").read_text(encoding="utf-8"))["files"]
    source = (_HERE / file).read_bytes()
    if file not in record or _sha256(source).hexdigest() != record[file]["fingerprint"]:
        raise ChemError(f"{file} has changed since Lean checked it; run check_lean.py again")
    if name not in record[file]["theorems"]:
        raise ChemError(f"Lean has accepted no theorem '{name}' in {file}")
    return True


@theorem
def a_proof_that_is_not_there_is_refused():
    try:
        holds_in_lean("Together.lean", "everything_is_stable")
    except ChemError:
        return holds_in_lean("Together.lean", "turning_energy_has_a_floor")
    return False

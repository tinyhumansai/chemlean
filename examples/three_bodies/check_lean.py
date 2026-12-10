"""Check the Lean proofs in `lean/`, and write down which theorems hold.

    uv run python examples/three_bodies/check_lean.py PROJECT [FILE ...]

PROJECT is a folder with a built Lean project that has Mathlib. Nothing in it is changed. This takes
about half a minute for each file. Name files, such as `Together.lean`, to check only those again.

`lean/checked.json` then holds the fingerprint of each file and the theorems that Lean accepted in it.
`proofs_in_lean.chem.py` reads that, and refuses a file that has changed since.
"""

import json
import re
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path

HERE = Path(__file__).resolve().parent / "lean"
USUAL = {"propext", "Classical.choice", "Quot.sound"}
"""What ordinary mathematics in Lean rests on. Anything else, such as `sorryAx`, is refused."""


def check(project: Path, file: Path) -> dict[str, object]:
    """Let Lean read a file, then ask it what each of its theorems rests on."""
    source = file.read_text(encoding="utf-8")
    names = re.findall(r"^theorem (\S+)", source, re.M)
    if not names:
        raise SystemExit(f"{file.name} has no theorem at the start of a line")
    if re.search(r"^\s*(namespace|section|axiom)\b", source, re.M):
        raise SystemExit(f"{file.name}: leave out namespaces, sections, and axioms")
    with tempfile.TemporaryDirectory() as folder:
        copy = Path(folder) / file.name
        copy.write_text(source + "".join(f"\n#print axioms {n}" for n in names), encoding="utf-8")
        ran = subprocess.run(
            ["lake", "env", "lean", str(copy)], cwd=project, capture_output=True, text=True
        )
    said = ran.stdout + ran.stderr
    if ran.returncode:
        raise SystemExit(f"{file.name} is not a proof:\n{said}")
    rests = dict(re.findall(r"'(\S+)' depends on axioms: \[([^\]]*)\]", said))
    free = set(re.findall(r"'(\S+)' does not depend on any axioms", said))
    for name in names:
        if name not in free and name not in rests:
            raise SystemExit(f"{file.name}: Lean said nothing about {name}")
        odd = {axiom.strip() for axiom in rests.get(name, "").split(",")} - USUAL - {""}
        if odd:
            raise SystemExit(f"{file.name}: {name} rests on {', '.join(sorted(odd))}")
    return {"fingerprint": sha256(source.encode()).hexdigest(), "theorems": names}


def main() -> None:
    """Check every file, and write the record only if all of them are proofs."""
    if len(sys.argv) < 2:
        raise SystemExit(__doc__)
    project = Path(sys.argv[1]).resolve()
    every = sorted(HERE.glob("*.lean"))
    files = [HERE / name for name in sys.argv[2:]] or every
    with ThreadPoolExecutor(4) as pool:
        found = list(pool.map(lambda file: check(project, file), files))
    lean = (project / "lean-toolchain").read_text(encoding="utf-8").strip()
    target = HERE / "checked.json"
    before = json.loads(target.read_text(encoding="utf-8")) if target.exists() else {}
    # Another version of Lean has to look at every file again.
    known = before.get("files", {}) if before.get("lean") == lean else {}
    known |= {f.name: r for f, r in zip(files, found, strict=True)}
    kept = {f.name: known[f.name] for f in every if f.name in known}
    record = {"lean": lean, "files": kept}
    target.write_text(json.dumps(record, indent=1) + "\n", encoding="utf-8")
    print(f"{sum(len(r['theorems']) for r in found)} theorems in {len(files)} files hold")


if __name__ == "__main__":
    main()

"""The tests of ../lda_modified_gap/study.py also for silicon, which it does not know: margins of Theorems 1 and 2,
response eigenvalues. Floats.

    uv run experiments/lda_weighted/plain.py gaps|response NAME ECUT M        results go to results.json here; energies in Ry
"""
import importlib.util
import json
import os
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("lda_weights", HERE / "weights.py")
w = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = w
spec.loader.exec_module(w)

plain = w.st.crystal


def crystal(name, ecut, m):                                   # weights.crystal calls study.crystal for the other names
    return w.crystal(name, ecut, m) if name == "si" else plain(name, ecut, m)


if __name__ == "__main__":
    os.nice(10)
    w.st.crystal = crystal
    command, name, ecut, m = sys.argv[1], sys.argv[2], float(sys.argv[3]), int(sys.argv[4])
    result = {"gaps": w.st.gaps, "response": w.st.response}[command](name, ecut, m)
    path = HERE / "results.json"
    table = json.loads(path.read_text()) if path.exists() else {}
    table[f"{command} {name} {ecut:g} {m}"] = result
    path.write_text(json.dumps(dict(sorted(table.items())), indent=1) + "\n")
    print(json.dumps(result, indent=1))

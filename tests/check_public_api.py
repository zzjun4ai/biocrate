import inspect
import sys
from pathlib import Path

import pytest

from biocrate import core, data, enzyme, io, metrics, molecule, pocket, protein, reaction, sequence
from biocrate.sequence import nucleotide, qc

modules = (core, data, enzyme, io, metrics, molecule, pocket, protein, reaction, sequence, nucleotide, qc)
functions = {f"{module.__name__}.{name}": getattr(module, name).__code__
             for module in modules for name in module.__all__ if inspect.isfunction(getattr(module, name))}
for name in ("__init__", "__contains__", "__iter__", "__len__", "to_dict", "from_dict"):
    functions[f"biocrate.pocket.Pocket.{name}"] = getattr(pocket.Pocket, name).__code__

found = set()
pending = set(functions.values())
def profile(frame, event, arg):
    if event == "call" and frame.f_code in pending:
        found.add(frame.f_code)
        pending.remove(frame.f_code)

sys.setprofile(profile)
result = pytest.main(["-q", "--tb=short", str(Path(__file__).resolve().parent)])
sys.setprofile(None)
missing = sorted(name for name, code in functions.items() if code not in found)
print(f"Exercised {len(functions) - len(missing)}/{len(functions)} public entries")
for name in missing:
    print("Missing:", name)
sys.exit(result or bool(missing))

"""Run from the checkout root with python3 -B tests/check.py."""
import csv
import runpy
from pathlib import Path
from tempfile import TemporaryDirectory

if not __debug__:
    raise RuntimeError("Run without optimization")
root = Path.cwd()
api = runpy.run_path("run.py")
templates = list(root.glob("schemas/*.csv"))
assert len(templates) == 15
for f in templates:
    with f.open(encoding="utf-8-sig") as stream:
        header, = csv.reader(stream)
        assert all(header) and len(header) == len(set(header))
for f in root.rglob("*.py"):
    compile(f.read_bytes(), str(f), "exec")
with TemporaryDirectory() as t:
    folder = Path(t).resolve()
    for bad in (None, "invalid export"):
        if bad:
            (folder / "interval_sensitivity_results.csv").write_text(bad)
        try:
            api["prepare"](folder, folder/"out")
        except ValueError as e:
            assert "wrong frozen version" in str(e)
        else:
            raise AssertionError("Unverified input accepted")
        assert not (folder/"out").exists()
print("Passed template, compilation and frozen input tests")

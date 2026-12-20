from pathlib import Path
import hashlib
import json
import re

ROOT = Path(__file__).resolve().parents[1]


def test_saved_aligned_geometry_hashes():
    folder = ROOT / "output/general_t3_stage22"
    expected = json.loads((folder / "stage22_aligned_geometry_diagnostics.json").read_bytes())["input_sha256"]
    for name in ("matchete_tensors.json", "rgbeta_native_declarations.json", "rgbeta_native_invariants.json"):
        assert hashlib.sha256((folder / name).read_bytes()).hexdigest() == expected[name]


def test_dminus2_launch_targets():
    stages = ROOT / "Lagrangian/dminus2"
    targets = set()
    for driver in (ROOT / "scripts").rglob("*.py"):
        targets.update(re.findall(r"RunGeneralDMinus2\w+\.wl", driver.read_text(encoding="utf-8-sig")))
    assert targets
    assert targets <= {f.name for f in stages.glob("*.wl")}
    for f in stages.glob("*.wl"):
        for line in f.read_text(encoding="utf8").splitlines():
            if "$InputFileName" in line:
                assert "DirectoryName[ExpandFileName[$InputFileName], 2]" in line

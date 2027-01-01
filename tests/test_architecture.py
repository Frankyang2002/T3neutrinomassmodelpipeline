"""Current repository invariants, independent of historical move ledgers."""
import ast
from pathlib import Path

from Numerical.running.IVP import integrate_log_ivp
from Numerical.running import Wilson

ROOT = Path(__file__).resolve().parents[1]
SOURCE_DIRS = ("common", "Lagrangian", "RGE", "Numerical", "Reports", "validation", "tests")


def test_no_obsolete_parallel_implementation_namespaces():
    for relative in ("research", "scripts", "tools", "audit", "studies",
                     "RGE/general", "RGE/matching", "RGE/group_factors",
                     "Numerical/sources", "Numerical/running/eft1"):
        assert not (ROOT / relative).exists(), relative


def test_one_production_ivp_backend():
    owners = []
    for directory in ("Numerical", "RGE"):
        for file in (ROOT / directory).rglob("*.py"):
            for node in ast.walk(ast.parse(file.read_text(encoding="utf-8-sig"))):
                if (isinstance(node, ast.ImportFrom) and node.module == "scipy.integrate"
                        and any(alias.name == "solve_ivp" for alias in node.names)):
                    owners.append(file.relative_to(ROOT).as_posix())
    assert owners == ["Numerical/running/IVP.py"]
    assert Wilson.solve_ivp is integrate_log_ivp


def test_source_syntax_and_no_bytecode():
    for directory in SOURCE_DIRS:
        for file in (ROOT / directory).rglob("*"):
            if file.is_dir():
                assert file.name != "__pycache__", file
            elif file.suffix == ".py":
                compile(file.read_text(encoding="utf-8-sig"), str(file), "exec")
            else:
                assert file.suffix not in (".pyc", ".pyo"), file

"""Inventory historical unittest source and run it in isolated scratch copies.

The parent parses declarations without importing historical modules. It then
runs ordinary discovery and independent module probes, so one import error or
shared singleton cannot hide another module's intended coverage. Child runs
have EOF on stdin and a timeout. Development scripts are source inventory only.
"""

import argparse
import ast
from concurrent.futures import ThreadPoolExecutor
from importlib.metadata import PackageNotFoundError, version
import json
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest


REPO = Path(__file__).resolve().parents[2]
LEGACY = REPO / "tests" / "unit_tests"


def declarations(path: Path) -> list[dict]:
    """Return class-level and module-level test declarations with source lines.

    This counts declared callable cases, including definitions in modules
    that cannot be imported. Comments and demonstration functions are omitted.
    """
    tree = ast.parse(path.read_text(), filename=str(path))
    cases = []
    for node in tree.body:
        entries = node.body if isinstance(node, ast.ClassDef) else [node]
        for entry in entries:
            if isinstance(entry, ast.FunctionDef) and entry.name.startswith("test_"):
                name = f"{node.name}.{entry.name}" if isinstance(node, ast.ClassDef) else entry.name
                cases.append({"name": name, "line": entry.lineno, "doc": ast.get_docstring(entry)})
    return cases


class InventoryResult(unittest.TestResult):
    """Record outcomes and tracebacks by unittest identity for one child run."""

    def __init__(self) -> None:
        """Create an independent outcome mapping for this suite."""
        super().__init__()
        self.outcomes = {}

    def addSuccess(self, test: unittest.TestCase) -> None:
        """Record a completed passing case."""
        super().addSuccess(test)
        self.outcomes[test.id()] = {"status": "pass"}

    def addError(self, test: unittest.TestCase, err: tuple) -> None:
        """Record an exception or an import/discovery placeholder with traceback."""
        super().addError(test, err)
        self.outcomes[test.id()] = {"status": "error", "traceback": self.errors[-1][1]}

    def addFailure(self, test: unittest.TestCase, err: tuple) -> None:
        """Record an assertion failure with its traceback."""
        super().addFailure(test, err)
        self.outcomes[test.id()] = {"status": "failure", "traceback": self.failures[-1][1]}

    def addSkip(self, test: unittest.TestCase, reason: str) -> None:
        """Record the reason unittest gave when it skipped a case."""
        super().addSkip(test, reason)
        self.outcomes[test.id()] = {"status": "skip", "reason": reason}


def child(target: str, report: Path) -> None:
    """Run stdlib discovery or a single historical module and save outcomes.

    The working directory is the copied unit_tests directory. Report JSON
    goes to a separate file because historical tests write to stdout.
    """
    loader = unittest.TestLoader()
    if target == "discover":
        suite = loader.discover(".", pattern="test_*.py")
    else:
        suite = loader.loadTestsFromName(target)
    result = InventoryResult()
    suite.run(result)
    report.write_text(json.dumps({
        "loaded_slots": suite.countTestCases(), "unittest_tests_run": result.testsRun,
        "loader_errors": loader.errors, "outcomes": result.outcomes,
    }))


def probe(target: str, timeout: int) -> dict:
    """Execute a bounded child against a scratch copy and preserve failure evidence."""
    with TemporaryDirectory(prefix="lisa-r04a-") as directory:
        root = Path(directory)
        work = root / "unit_tests"
        shutil.copytree(LEGACY, work)
        report = root / "result.json"
        command = [sys.executable, "-c",
                   "from tests.architecture_refactoring.inventory_legacy import child; "
                   "from pathlib import Path; import sys; child(sys.argv[1], Path(sys.argv[2]))",
                   target, str(report)]
        env = dict(os.environ, PYTHONPATH=os.pathsep.join((str(REPO), os.environ.get("PYTHONPATH", ""))),
                   PYTHONDONTWRITEBYTECODE="1", LOGURU_LEVEL="WARNING", MPLBACKEND="Agg",
                   OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1",
                   MKL_NUM_THREADS="1", NUMBA_NUM_THREADS="1", PYTHONHASHSEED="77")
        try:
            completed = subprocess.run(command, cwd=work, env=env, stdin=subprocess.DEVNULL,
                                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                       text=True, errors="replace", timeout=timeout)
            output = completed.stdout
            recorded = json.loads(report.read_text()) if report.exists() else {}
            recorded["exit_code"] = completed.returncode
        except subprocess.TimeoutExpired as error:
            output = (error.stdout or b"").decode(errors="replace")
            recorded = {"timeout_seconds": timeout}
        # Tracebacks are retained verbatim apart from the two checkout prefixes.
        recorded["diagnostic_tail"] = output.splitlines()[-25:] if output else []
        portable = json.dumps(recorded).replace(str(REPO), "<repo>")
        return json.loads(portable.replace(str(root.resolve()), "<scratch>").replace(str(root), "<scratch>"))


def main() -> None:
    """Write the full source inventory, discovery comparison and isolated results."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--timeout", type=int, default=30)
    parser.add_argument("--jobs", type=int, default=3)
    args = parser.parse_args()
    packages = {}
    for package in ("numpy", "scipy", "pandas", "batman-package", "george", "radvel", "kelp", "emcee"):
        try:
            packages[package] = version(package)
        except PackageNotFoundError:
            packages[package] = None
    if packages["pandas"] != "2.3.3":
        parser.error("Use the qualified R01 environment with pandas 2.3.3")
    paths = sorted(LEGACY.glob("test_*.py"))
    with ThreadPoolExecutor(max_workers=args.jobs) as executor:
        results = list(executor.map(lambda path: probe(path.stem, args.timeout), paths))
    print(json.dumps({
        "platform": platform.platform(), "python": platform.python_version(),
        "versions": packages, "timeout_seconds": args.timeout, "jobs": args.jobs,
        "discovery": probe("discover", args.timeout),
        "modules": {path.stem: {"source": str(path.relative_to(REPO)),
                                "declared": declarations(path), "run": result}
                    for path, result in zip(paths, results, strict=True)},
    }, indent=2))


if __name__ == "__main__":
    main()

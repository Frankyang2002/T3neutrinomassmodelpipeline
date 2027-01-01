"""Preflight for tests requiring independently generated native artifacts."""
import os
from pathlib import Path

import pytest


def require_saved_artifacts(*paths: Path) -> None:
    missing = [str(path) for path in paths if not Path(path).is_file()]
    if not missing:
        return
    message = "Required native artifact(s) absent: " + ", ".join(missing)
    if os.environ.get("T3_REQUIRE_ARTIFACTS") == "1":
        pytest.fail(message, pytrace=False)
    pytest.skip(message)

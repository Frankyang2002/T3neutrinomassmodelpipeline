"""Check the current 16 frozen benchmark configurations and physical boundary.

This fast check does not run Matchete, RGBeta, matching, ODE integration,
optimisation, or report generation. Each fitted-reference manifest entry is
validated before constructing the UV state and its post-F scalar EFT state.
"""
from __future__ import annotations

import json
from pathlib import Path
from types import SimpleNamespace

from Numerical.Pipeline import build_intermediate_scalar_boundary
from Numerical.optimisation.ScanConfig import build_uv_state_from_config
from model.FullStudy import _load_models


def main() -> int:
    models = _load_models()
    failures = []
    for name, dims, path in models:
        try:
            raw = json.loads(path.read_text(encoding="utf-8"))
            raw.setdefault("scan", {"bindings": {}})
            uv = build_uv_state_from_config(SimpleNamespace(raw=raw), {}).validated()
            eft1 = build_intermediate_scalar_boundary(
                uv, matching_scale_gev=float(uv.mu_gev)).validated()
            if (eft1.representation != uv.representation or
                    any(hasattr(eft1, key) for key in ("MF", "y1", "y2"))):
                raise ValueError("Incorrect scalar-only boundary inventory")
        except Exception as err:
            failures.append(name)
            print(f"FAIL {name}: {type(err).__name__}: {err}")
        else:
            print(f"PASS {name}")
    print(f"Frozen benchmark structural checks: {len(models)-len(failures)}/{len(models)}")
    return int(bool(failures))


if __name__ == "__main__":
    raise SystemExit(main())

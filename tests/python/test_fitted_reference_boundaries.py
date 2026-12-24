"""Structural boundary regression for all 16 saved fitted-reference configs."""
import json
from types import SimpleNamespace
import unittest

from Numerical.Pipeline import build_intermediate_scalar_boundary
from Numerical.optimisation.ScanConfig import build_uv_state_from_config
from Numerical.optimisation.FullStudy import _load_models


class FittedReferenceBoundaryTests(unittest.TestCase):
    def test_all_models_fermion_first(self):
        models = _load_models()
        self.assertEqual(len(models), 16)
        self.assertEqual(len({name for name, _, _ in models}), 16)
        for name, _, path in models:
            with self.subTest(model=name):
                raw = json.loads(path.read_text(encoding="utf-8"))
                raw.setdefault("scan", {"bindings": {}})
                uv = build_uv_state_from_config(SimpleNamespace(raw=raw), {}).validated()
                eft1 = build_intermediate_scalar_boundary(
                    uv, matching_scale_gev=float(uv.mu_gev)).validated()
                self.assertEqual(eft1.representation, uv.representation)
                for key in ("MF", "y1", "y2"):
                    self.assertFalse(hasattr(eft1, key))


if __name__ == "__main__":
    unittest.main()

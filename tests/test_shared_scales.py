import pytest
import numpy as np
from Numerical.running.Scales import _validate_scales, _log_save_scales
from Numerical.orchestration import FastC5, FastLambda1e9C5, FastLambda5e9C5


def test_existing_refits_share_one_evaluator():
    for old in (FastLambda1e9C5, FastLambda5e9C5):
        assert old.evaluate_fast is FastC5.evaluate_fast
        assert old.install is FastC5.install


@pytest.mark.parametrize("end", [0, -1, 10, np.nan, np.inf])
def test_bad_scales(end):
    with pytest.raises(ValueError):
        _validate_scales(10, end)


def test_log_grid():
    np.testing.assert_allclose(_log_save_scales(1e5, 1e3, 3), [1e5, 1e4, 1e3])
    assert _validate_scales(1e5, 1e3) == (1e5, 1e3)

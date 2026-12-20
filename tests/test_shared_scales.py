import pytest
import numpy as np
from Numerical.running.Scales import _validate_scales, _log_save_scales


@pytest.mark.parametrize("end", [0, -1, 10, np.nan, np.inf])
def test_bad_scales(end):
    with pytest.raises(ValueError):
        _validate_scales(10, end)


def test_log_grid():
    np.testing.assert_allclose(_log_save_scales(1e5, 1e3, 3), [1e5, 1e4, 1e3])
    assert _validate_scales(1e5, 1e3) == (1e5, 1e3)

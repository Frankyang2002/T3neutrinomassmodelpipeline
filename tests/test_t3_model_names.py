import pytest
from common.T3Model import model_label, shorten, long_name


def test_classes():
    cases = {'A':(1,3,2),'B':(2,2,1),'C':(2,2,3),'D':(3,1,2),'E':(3,3,2)}
    for label, dims in cases.items():
        for alpha in (-4,-2,-1,0,1,2):
            short = model_label(*dims,alpha)
            assert short == f'T3-{label}-' + ('m' if alpha<0 else 'p') + str(abs(alpha))
            assert shorten(long_name(short)) == short


def test_unknown_dimensions():
    with pytest.raises(ValueError):
        model_label(1,1,1,-1)

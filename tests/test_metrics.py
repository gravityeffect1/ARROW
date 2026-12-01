import pytest
from arrowrna.metrics import pairs, score
from arrowrna.benchmark import benchmark
from pathlib import Path


def test_exact():
    assert score('((...))','((...))').f1 == 1
    assert pairs('((...))') == {(0,6),(1,5)}

def test_partial():
    s=score('(((...)))','.((...)).')
    assert (s.tp,s.fp,s.fn,s.distance)==(2,0,1,1)
    assert s.f1 == .8

def test_empty():
    assert score('...','...').f1 is None
    assert score('(...)','.....').f1 == 0

@pytest.mark.parametrize('bad',['(()','())','[.]'])
def test_invalid(bad):
    with pytest.raises(ValueError): pairs(bad)

def test_length():
    with pytest.raises(ValueError): score('...','....')

def test_export(tmp_path):
    r=benchmark(Path(__file__).parents[1]/'examples/toy.tsv',tmp_path)
    assert r['overall']['n']==4
    assert r['overall']['n_defined_f1']==3
    assert (tmp_path/'per_record.tsv').exists()
    assert (tmp_path/'summary.json').exists()

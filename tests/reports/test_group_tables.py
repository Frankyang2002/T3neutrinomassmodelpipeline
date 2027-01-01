"""Group tables regression checks."""
from __future__ import annotations

# C12 representation group factors

import json
from pathlib import Path
from types import SimpleNamespace
import sys

import pytest
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from validation.conventions.group_theory.c12_group_factors import derive_from_saved_data, project_c12_group_factors
from Reports.C12GroupFactorHTML import (
    BEGIN, END, insert_c12_into_existing_html, render_c12_section,
    replace_existing_section,
)


def sample():
    y = sp.conjugate(sp.Symbol("y1")) * sp.conjugate(sp.Symbol("y2"))
    mf = sp.Symbol("MF")
    c = y / (4 * mf)
    r = -3*sp.Symbol('g2')**2 - 4*sp.sqrt(3)*sp.Symbol('lambda12Inv2')/3 + sp.Symbol('ye')*sp.conjugate(sp.Symbol('ye'))
    entries = {(1,1,5,11): c, (1,1,6,12): -c}
    beta = {
        '1,1,5,11': {'total': str(sp.expand(c*r)), 'scalar_pair': str(c*(-4*sp.sqrt(3)*sp.Symbol('lambda12Inv2')/3))},
        '1,1,6,12': {'total': str(sp.expand(-c*r)), 'scalar_pair': str(-c*(-4*sp.sqrt(3)*sp.Symbol('lambda12Inv2')/3))},
        '1,1,3,3': {'total': '2*sqrt(3)*lambdaT3*conjugate(y1)*conjugate(y2)/(3*MF)'},
    }
    return entries, beta


def test_exact_T3B_C12_factor_derived_from_source_form():
    entries, beta = sample()
    result = project_c12_group_factors(entries, beta)
    assert result['seed_support_component_count'] == 2
    assert result['sectors']['total']['collinear_on_c12_seed_support']
    expected = -3*sp.Symbol('g2')**2 - 4*sp.sqrt(3)*sp.Symbol('lambda12Inv2')/3 + sp.Symbol('ye')*sp.conjugate(sp.Symbol('ye'))
    assert sp.simplify(sp.sympify(result['sectors']['total']['coefficient']) - expected) == 0
    assert [1,1,3,3] in result['generated_mixed_components_outside_c12_seed_support']
    assert not result['full_operator_closure_verified']


def test_noncollinear_beta_is_flagged_not_reported_as_unique():
    entries, beta = sample()
    beta['1,1,6,12']['total'] = str(sp.sympify(beta['1,1,6,12']['total']) + sp.conjugate(sp.Symbol('y1'))*sp.conjugate(sp.Symbol('y2')) / sp.Symbol('MF'))
    result = project_c12_group_factors(entries, beta)
    assert result['sectors']['total']['coefficient'] is None
    assert len(result['sectors']['total']['failures']) == 1


def test_zero_or_unmatched_seed_rejected():
    with pytest.raises(ValueError, match='no mixed'):
        project_c12_group_factors({(1,1,5,11):sp.Symbol('y1')**2}, {})


def _derive_mocked_real_adapter_contract_and_paper_conversion(tmp_path, monkeypatch):
    entries, beta = sample()
    d = tmp_path / 'data'
    d.mkdir()
    (d / 'eft1_after_F_wilson_seed.json').write_text('{}')
    (d / 'eft1_rgbeta_rge.json').write_text(json.dumps({'metadata':{
        'dS1':2, 'dS2':2, 'dF':1, 'alpha':-1, 'SharedScalar':False}}))
    (d / 'eft1_wilson_rge.json').write_text(json.dumps({
        'status':'Success','scan_mode':'L/eC one-loop closure',
        'metadata':{'dS1':2,'dS2':2},'betas':beta}))
    from types import ModuleType
    fake_adapter = ModuleType('RGE.running.intermediate.tensors.WilsonTensorAdapter')
    fake_adapter.load_and_build_eft1_wilson_tensor = lambda *args, **kwargs: SimpleNamespace(entries=entries)
    monkeypatch.setitem(sys.modules, fake_adapter.__name__, fake_adapter)
    derived = derive_from_saved_data(d)
    assert derived['t3b_paper_basis']['matches_previous_two_operator_diagonal_coefficient']
    assert derived['representation']['alpha'] == -1
    return derived


def test_existing_html_is_updated_in_place_and_idempotent(tmp_path, monkeypatch):
    derived = _derive_mocked_real_adapter_contract_and_paper_conversion(tmp_path, monkeypatch)
    from Reports import C12GroupFactorHTML as module
    monkeypatch.setattr(module, 'derive_from_saved_data', lambda _dir: derived)
    file = tmp_path / 'GF_EFT_1_after_F.html'
    original = '<!DOCTYPE html><html><body><main><h1>Existing group factor report</h1><p>keep everything</p></main><script>window.x=4</script></body></html>'
    file.write_text(original)
    one = insert_c12_into_existing_html(html_path=file, data_dir=tmp_path/'data', label='T3-B')
    text = file.read_text()
    assert one['total_beta_collinear'] is True
    assert text.count(BEGIN) == text.count(END) == 1
    assert '<p>keep everything</p>' in text and '<script>window.x=4</script>' in text
    insert_c12_into_existing_html(html_path=file, data_dir=tmp_path/'data', label='T3-B')
    assert file.read_text() == text
    assert '<math' in text


def test_insert_rejects_missing_existing_html(tmp_path):
    with pytest.raises(FileNotFoundError):
        insert_c12_into_existing_html(html_path=tmp_path/'missing.html', data_dir=tmp_path)


def test_replace_rejects_broken_markers():
    with pytest.raises(ValueError, match='marker'):
        replace_existing_section('<html><body>' + BEGIN + '</body></html>', BEGIN + END)


def test_html_writer_uses_same_existing_group_factor_file(tmp_path, monkeypatch):
    import Reports.GroupFactorCoupledHTML as writer
    from Reports import C12GroupFactorHTML as inserter
    record_path = tmp_path/'output'
    data_dir = record_path / 'data'
    data_dir.mkdir(parents=True)
    for name in ('eft1_wilson_rge.json', 'eft1_after_F_wilson_seed.json', 'eft1_rgbeta_rge.json'):
        (data_dir/name).write_text('{}')
    tex = tmp_path/'GroupFactors'/'GF_EFT_1_after_F.tex'
    tex.parent.mkdir()
    tex.write_text('existing TeX')
    html = tex.with_suffix('.html')
    html.write_text('<html><body><main>PRE-EXISTING HTML</main></body></html>')
    entries,beta=sample()
    projection=project_c12_group_factors(entries,beta)
    projection['representation']={'dS1':2,'dS2':2,'dF':1,'alpha':-1,'shared_scalar':False}
    projection['sources']={}
    monkeypatch.setattr(inserter,'derive_from_saved_data', lambda x: projection)
    record = SimpleNamespace(d_s1=2,d_s2=2,d_f=1,alpha=-1,shared_scalar=False,name='T3-B',output_dir=record_path,
                             summary={'EFTStages':[{'Label':'EFT_1_after_F','IntegratedFields':['F'],'ActiveHeavyFields':['S1','S2']}]})
    result=writer.write_group_factor_html_companions([record],[tex],preserve_existing_html=True)
    assert result == [html]
    text=html.read_text()
    assert 'PRE-EXISTING HTML' in text
    assert 'Representation-specific' in text
    assert text.count(BEGIN)==1


def test_exact_saved_contract_and_paper_conversion(tmp_path, monkeypatch):
    result = _derive_mocked_real_adapter_contract_and_paper_conversion(tmp_path, monkeypatch)
    assert result['t3b_paper_basis']['matches_previous_two_operator_diagonal_coefficient']


def test_multi_representation_sections_retain_distinct_source_factors(tmp_path, monkeypatch):
    from Reports import C12GroupFactorHTML as module
    entries, beta = sample()
    first = project_c12_group_factors(entries, beta)
    first['representation'] = {'dS1':2,'dS2':2,'dF':1,'alpha':-1,'shared_scalar':False}
    first['sources'] = {}
    second = project_c12_group_factors(entries, beta)
    second['representation'] = {'dS1':1,'dS2':3,'dF':2,'alpha':-2,'shared_scalar':False}
    second['sources'] = {}
    # These data are intentionally illustrative: verify layout keeps models
    # distinct rather than copying the first model's representation metadata.
    monkeypatch.setattr(module, 'derive_from_saved_data',
                        lambda directory: first if Path(directory).name == 'A' else second)
    html = tmp_path/'GF_EFT_1_after_F.html'
    html.write_text('<html><body><main><h1>Already existing</h1></main></body></html>')
    sources = [('Model B',tmp_path/'A'),('Model A',tmp_path/'B')]
    result = module.insert_many_c12_into_existing_html(html_path=html, model_data=sources)
    assert result[0]['representation']['alpha'] == -1
    assert result[1]['representation']['alpha'] == -2
    text = html.read_text()
    assert text.count(BEGIN) == text.count(END) == 1
    assert text.count('class="c12-representation-group-factors"') == 2
    assert 'Model B' in text and 'Model A' in text
    module.insert_many_c12_into_existing_html(html_path=html, model_data=sources)
    assert html.read_text() == text

# C12 group factor block tables

"""Structure-by-representation PDF table regressions."""
from pathlib import Path
from types import SimpleNamespace
import sys
import types

import pytest
import sympy as sp

from Reports import C12GroupFactorPDF as gf


def fake_projection(*, coeff: str, alpha: int, cls: str) -> dict:
    dims = {"A": (1, 3, 2), "B": (2, 2, 1), "C": (2, 2, 3), "D": (3, 1, 2), "E": (3, 3, 2)}
    s1, s2, df = dims[cls]
    return {
        "representation": {"dS1": s1, "dS2": s2, "dF": df, "alpha": alpha},
        "seed_support_component_count": 20,
        "generated_mixed_components_outside_c12_seed_support": [],
        "sectors": {"total": {"collinear_on_c12_seed_support": True, "coefficient": coeff}},
    }


def test_exact_coefficients_split_into_numeric_group_factors():
    assert gf._factor_terms('-3*g2**2 + 2*lambda12 - lambda12Adj/2 + ye*conjugate(ye)') == {
        'g2**2': -3,
        'lambda12': 2,
        'lambda12Adj': -sp.Rational(1, 2),
        'ye*conjugate(ye)': 1,
    }
    assert gf._factor_terms('-4*sqrt(3)*lambda12Inv2/3')['lambda12Inv2'] == -4*sp.sqrt(3)/3


def test_group_factors_comparison_blocks_three_columns(tmp_path, monkeypatch):
    paths = []
    mapping = {}
    for alpha, value in [(-3, '3*g2**2'), (-1, '-3*g2**2-4*sqrt(3)*lambda12Inv2/3+ye*conjugate(ye)'), (1, '4*g2**2')]:
        label = f'T3-B-{"m"+str(-alpha) if alpha<0 else "p"+str(alpha)}'
        d = tmp_path/label
        d.mkdir()
        for f in gf.INPUT_FILES:
            (d/f).write_text('{}', encoding='utf-8')
        mapping[d] = fake_projection(coeff=value, alpha=alpha, cls='B')
        paths.append((label, d))
    monkeypatch.setattr(gf, 'derive_from_saved_data', lambda d: mapping[d])
    section, statuses = gf.render_c12_pdf_section(paths)
    assert 'Run block 1: T3-B-m3 -- T3-B-p1' in section
    assert section.count(r'\begin{longtable}') == 1
    assert r'\lambda_{12,\mathrm{Inv2}}' in section
    assert r'C_{12}' in section
    assert r'- \frac{4 \sqrt{3}}{3}' in section or r'- \frac{4\sqrt{3}}{3}' in section or r'- \frac{4 \sqrt{3}}{3}' in section
    assert [s['representation']['alpha'] for s in statuses] == [-3, -1, 1]


def test_inserts_in_blank_report_and_preserves_existing_c5(tmp_path, monkeypatch):
    d = tmp_path/'T3-B-m1'; d.mkdir()
    for f in gf.INPUT_FILES:
        (d/f).write_text('{}',encoding='utf-8')
    monkeypatch.setattr(gf, 'derive_from_saved_data', lambda _: fake_projection(coeff='-3*g2**2',alpha=-1,cls='B'))
    tex = tmp_path/'GF_EFT_1_after_F.tex'
    tex.write_text(r'\documentclass{article}'+'\n'+r'\begin{document}'+'\n'+r'\section*{C5 group factors} Existing C5.'+'\n'+r'\end{document}',encoding='utf-8')
    first = gf.update_existing_group_factor_pdf(tex_path=tex,model_data=[('T3-B-m1',d)], compile_pdf=False)
    second = gf.update_existing_group_factor_pdf(tex_path=tex,model_data=[('T3-B-m1',d)], compile_pdf=False)
    source = tex.read_text()
    assert first['changed'] and not second['changed']
    assert 'Existing C5.' in source
    assert source.count(gf.BEGIN) == source.count(gf.END) == 1
    assert r'\begin{longtable}' in source


def test_no_preexisting_c12_text_required(tmp_path, monkeypatch):
    # New generator must never parse old per-model C12 tables.
    d = tmp_path/'T3-A-p0'; d.mkdir()
    for f in gf.INPUT_FILES:
        (d/f).write_text('{}',encoding='utf-8')
    monkeypatch.setattr(gf, 'derive_from_saved_data', lambda _: fake_projection(coeff='-2*lambda12Inv1',alpha=0,cls='A'))
    fragment, _ = gf.render_c12_pdf_section([('T3-A-p0',d)])
    assert r'\lambda_{12,\mathrm{Inv1}}' in fragment
    assert '\\subsection*{T3-A-p0}' not in fragment


def test_auto_discovery_can_use_saved_records(monkeypatch, tmp_path):
    fake = types.ModuleType('Reports.BuildCombinedAnalyticalReports')
    fake.reconstruct_records=lambda path: [SimpleNamespace(name='T3-B-m1', output_dir=tmp_path/'model')]
    monkeypatch.setitem(sys.modules, 'Reports.BuildCombinedAnalyticalReports', fake)
    assert gf._discover_models(tmp_path) == [('T3-B-m1', tmp_path/'model'/'data')]

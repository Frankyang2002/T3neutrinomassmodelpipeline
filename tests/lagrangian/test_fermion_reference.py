"""Fermion reference regression checks."""
from __future__ import annotations

# Fermion start

"""Independent complex-doublet checks of the restricted MF-to-MS calculation."""
import json
from pathlib import Path
import numpy as np
import pytest
from scipy.integrate import quad
from solve import main

EXAMPLE = Path(__file__).resolve().parents[2]/'examples/numerical_example.json'


def run(cfg, tmp, label, mode='strict_one_loop'):
    src = tmp/(label+'.json')
    src.write_text(json.dumps(cfg))
    main(['--fermion',str(src),'--mode',mode,'--out',str(tmp/label)])
    folder = tmp/label/'B_-1'
    report = json.loads((folder/'manifest.json').read_text())
    assert report['executed_stages'][:2] == ['Majorana_tree_at_MF','quartic_only_EFT1_running']
    assert report['normalization_and_status']['synthetic_fixture']
    with np.load(folder/'C5_smeft_at_MS.npz') as z:
        return z['C5_SMEFT_MS']


def reference(cfg):
    def read(name):
        x = cfg[name]
        return np.array(x['real'])+1j*np.array(x['imag'])
    a,b = cfg['scalar_diagonal_gev2']
    mu = complex(*cfg['scalar_mixing_gev2'])
    # Transform from (S1, epsilon S2*) to (epsilon S1*, S2).
    m,v = np.linalg.eigh([[a,-mu.conjugate()],[-mu,b]])
    y = np.einsum('rpk,ra->apk',read('Y'),v)
    lam = v.T @ read('lambda5') @ v
    result = np.zeros((3,3),complex)
    for i,j in np.ndindex(2,2):
        log = quad(lambda x: np.log((x*m[i]+(1-x)*m[j])/cfg['mu_f_gev']**2),0,1)[0]
        result += log*lam[i,j].conjugate()*(y[i]/cfg['majorana_masses_gev']) @ y[j].T
    return result/(16*np.pi**2)


def test_signed_mixed_and_scale(tmp_path):
    cfg = json.loads(EXAMPLE.read_text())
    cfg['majorana_masses_gev'] = [8e4,1e5,1.2e5]
    expected = reference(cfg)
    for ms in [700.,1000.,1800.]:
        cfg['mu_s_gev'] = ms
        actual = run(cfg,tmp_path,str(ms))
        np.testing.assert_allclose(actual,expected,rtol=2e-12,atol=1e-30)


def test_degenerate_and_yukawa_scaling(tmp_path):
    cfg = json.loads(EXAMPLE.read_text())
    cfg.update(scalar_diagonal_gev2=[2e6,2e6],scalar_mixing_gev2=[0.,0.])
    np.testing.assert_allclose(run(cfg,tmp_path,'strict'),reference(cfg),rtol=2e-12,atol=1e-30)
    first = run(cfg,tmp_path,'first','rge_improved')
    for key in ['real','imag']:
        cfg['Y'][key] = (2*np.array(cfg['Y'][key])).tolist()
    np.testing.assert_allclose(run(cfg,tmp_path,'second','rge_improved'),4*first,rtol=1e-11,atol=1e-30)


def test_invalid_hierarchy(tmp_path):
    cfg = json.loads(EXAMPLE.read_text())
    cfg['majorana_masses_gev'][0] = 500.
    with pytest.raises(ValueError,match='fermion masses'):
        run(cfg,tmp_path,'invalid')
    assert not (tmp_path/'invalid').exists()


def test_cartesian_catalogue(tmp_path):
    from scipy.linalg import block_diag
    from common.T3Model import ALL_MODELS, MIXED, SELF_S1, SELF_S2
    from Numerical.matching.FermionMatching import PAULI, EPS, dimensions
    from Numerical.matching.ScalarMatching import scalar_gauge_ward_residuals
    from Numerical.running.Wilson import gauge_ward_residual

    root = tmp_path/'catalogue'
    main(['--fermion-demo','all','--mode','strict_one_loop','--out',str(root)])
    for model in ALL_MODELS:
        folder = root/model
        src = folder/'inputs'
        cfg = json.loads((src/'fermion.json').read_text())
        a,b,_ = dimensions(model)
        alpha = int(model[2:])
        generators = []
        pairs = []
        with np.load(src/'wilson_at_MS.npz') as z:
            tree = z['C_psi2phi2_tree_mf']
        for i in range(4):
            def gen(d,y):
                if i == 3:
                    return np.eye(d)*y
                if d == 3:
                    return 1j*np.cross(np.eye(3)[i],np.eye(3)).T
                return PAULI[i]/2 if d == 2 else np.zeros((1,1))
            t = 1j*block_diag(gen(2,.5),gen(a,alpha/2),gen(b,alpha/2+1))
            g = -1j*(np.kron(t.real,np.eye(2))-np.kron(t.imag,EPS))
            generators.append(g)
            pairs.append((np.kron(np.eye(3),gen(2,-.5)),g))
            assert gauge_ward_residual(tree,np.kron(np.eye(3),gen(2,-.5)),g)<1e-12, model
        from Numerical.matching.FermionMatching import light_beta
        from Numerical.running.Wilson import Couplings, master_beta, total_beta
        n = tree.shape[-1]
        q0 = np.zeros((n,)*4)
        zero = np.zeros((3,3))
        for gy,g2 in ((.37,0.),(0.,.65)):
            point = Couplings(np.zeros((6,6,n),complex),q0,
                              ((gy,pairs[3:]),(g2,pairs[:3])))
            expected_g = total_beta(master_beta(tree,point))
            actual_g = light_beta(tree,q0,model,gy,g2,0.,zero,zero,zero)
            np.testing.assert_allclose(actual_g,expected_g,rtol=1e-12,atol=1e-27,err_msg=model)
        with np.load(src/'background.npz') as z:
            assert scalar_gauge_ward_residuals(z['quartic_real_full_ms'],
                z['mass_squared_gev2_ms'],np.array(generators))['passed'], model
        with np.load(folder/'C5_smeft_at_MS.npz') as z:
            actual = z['C5_SMEFT_MS']
        if model in MIXED:
            expected = reference(cfg)*(1 if model[0]=='B' else .5)
        else:
            y = np.array(cfg['Y']['real'])+1j*np.array(cfg['Y']['imag'])
            k = (y[0]/cfg['dirac_masses_gev']) @ y[1].T
            u,v = cfg['scalar_diagonal_gev2']
            delta = 2*abs(complex(*cfg['scalar_mixing_gev2']))
            logs = []
            for sign in [-1,1]:
                m = u + sign*delta*(model in SELF_S1)
                n = v + sign*delta*(model in SELF_S2)
                logs.append(quad(lambda x: np.log((x*m+(1-x)*n)/cfg['mu_f_gev']**2),0,1)[0])
            factor = dict(A=-np.sqrt(2),B=2,C=1,D=np.sqrt(2),E=-2)[model[0]]
            expected = (k+k.T)*factor*(.08-.01j)*np.mean(logs)/(32*np.pi**2)
        np.testing.assert_allclose(actual,expected,rtol=2e-12,atol=1e-30,err_msg=model)


# Archived PL tree with y1[e,0]=y2[mu,0]=M0=1. Eight times the
# real-component S1,S2 block, flattened in i,j,a,b order (see SecondPass).
ARCHIVED = {
    'A': [(0.75983568565159+0j), 0, 0.75983568565159j, 0, (-0.75983568565159+0j), 0, 0, (-0.75983568565159+0j), 0, (-0.75983568565159+0j), 0, 0.75983568565159j] ,
    'B': [0, (1+0j), 0, 0, (-1+0j), 0, 0, 0, 0, 0, 0, (1+0j), 0, 0, (-1+0j), 0] ,
    'C': [0, (-0.57735026918963+0j), 0, 0, (-0.57735026918963+0j), 0, 0, (-1.15470053837925+0j), (1.15470053837925+0j), 0, 0, (0.57735026918963+0j), 0, 0, (0.57735026918963+0j), 0] ,
    'D': [(0.75983568565159+0j), 0, 0.75983568565159j, 0, (-0.75983568565159+0j), 0, 0, (-0.75983568565159+0j), 0, (-0.75983568565159+0j), 0, 0.75983568565159j] ,
    'E': [0, (0.57735026918963+0j), 0, (-0.57735026918963+0j), 0, -0.57735026918963j, 0, 0.57735026918963j, 0, (0.57735026918963+0j), 0, -0.57735026918963j, 0, (0.57735026918963+0j), 0, 0.57735026918963j, 0, (0.57735026918963+0j), (-0.57735026918963+0j), 0, -0.57735026918963j, 0, (-0.57735026918963+0j), 0, 0.57735026918963j, 0, (-0.57735026918963+0j), 0, (0.57735026918963+0j), 0, (-0.57735026918963+0j), 0, 0.57735026918963j, 0, -0.57735026918963j, 0] ,
}


def test_native_tree_phase():
    from common.T3Model import ALL_MODELS, SPECIAL
    from Numerical.matching.FermionMatching import boundary, dimensions, native_to_cartesian
    y = np.zeros((2,3,1),complex)
    y[0,0,0],y[1,1,0] = 1+2j,3-1j
    for model in ALL_MODELS:
        a,b,_ = dimensions(model)
        lam = np.array([[0.,1.],[1.,0.]]) if a==2 else 1.
        if model in SPECIAL:
            continue
        n = 2*(a+b)
        ref = np.zeros((6,6,n,n),complex)
        ref[:2,2:4,:2*a:2,2*a::2] = np.reshape(ARCHIVED[model[0]],(2,2,a,b))
        expected = native_to_cartesian(ref,model)[:2,2:4,:2*a:2,2*a::2]*(5-5j)
        actual = boundary(y,np.ones(1),lam,model,True)[0][:2,2:4,4:4+2*a:2,4+2*a::2]
        np.testing.assert_allclose(8*actual,expected,rtol=2e-14,atol=1e-14)


def test_special_native_projections():
    """Fixed complex projections of archived tensors regenerated in SecondPass."""
    from Numerical.matching.FermionMatching import boundary
    from common.T3Model import MIXED, SPECIAL
    refs = {
        'A_-2': (7.239923835833848-11.67467492836834j),
        'A_+0': (12.953582464471063+9.852981061595312j),
        'D_-2': (-10.166089795312327-1.683715471528457j),
        'D_+0': (-7.712558115331288+14.290325098290628j),
        'E_-2': (-7.545806009931219+14.710163802402803j),
        'E_+0': (1.965351839245459+6.391001995821769j),
        'B_-1': (12.752436170876024+5.658407330875981j),
        'C_-1': (13.365318768032978-0.4395423428584173j),
    }
    assert set(refs)==SPECIAL
    y = (np.random.default_rng(1).normal(size=(2,3,3))+
         1j*np.random.default_rng(3).normal(size=(2,3,3)))
    for model,expected in refs.items():
        mixed = model in MIXED
        extra = None if mixed else y[0].T+1j*y[1]
        tree,_ = boundary(y,np.arange(1.,4.),np.eye(2) if mixed else 1.,model,True,extra)
        x = tree[:,:,4:,4:]
        projection = np.sum(x*np.random.default_rng(17).normal(size=x.shape))
        np.testing.assert_allclose(projection,expected,rtol=2e-13,atol=1e-14)
    with pytest.raises(ValueError,match='self sector'):
        boundary(y,np.ones(3),np.eye(2),'B_-1',True,y[0])


def test_native_mixed_rotation():
    from Numerical.matching.FermionMatching import native_to_cartesian
    x = np.zeros((6,6,8,8),complex)
    x[0,0,4,4] = 1
    rotated = native_to_cartesian(x,'C_-1',np.eye(2))
    assert rotated[0,0,6,6] == pytest.approx(1)
    with pytest.raises(ValueError,match='unitary'):
        native_to_cartesian(x,'B_-1',np.ones((2,2)))


def test_native_portal_archive():
    from Numerical.matching.FermionMatching import ALL_MODELS, native_portal, portal_names
    # Projections of original-field Matchete HHSS derivatives after axis reordering.
    refs = dict(A=-.091074341165722,B=-.5882160207716189,C=-.5882160207716189,
                D=-.9556740594669118,E=-1.152315522196373)
    for model in ALL_MODELS:
        values = {k:.01*i for i,k in enumerate(portal_names(model),1)}
        values['lambdaT3'] = [.08,.01]
        q = native_portal(model,values)
        assert np.allclose(q,q.swapaxes(0,1)) and np.allclose(q,q.swapaxes(2,3))
        projection = np.sum(q*np.random.default_rng(25).normal(size=q.shape))
        assert projection == pytest.approx(refs[model[0]],abs=2e-14)
        with pytest.raises(ValueError):
            native_portal(model,dict(values,unexpected=1))
        with pytest.raises(ValueError):
            native_portal(model,dict(values,lambdaT3=[0,float('nan')]))
        del values[portal_names(model)[0]]
        with pytest.raises(ValueError):
            native_portal(model,values)


def test_native_portal_replay(tmp_path):
    main(['--native-demo','B_-1','--out',str(tmp_path/'first')])
    folder = tmp_path/'first'/'B_-1'
    cfg = folder/'inputs/fermion.json'
    main(['--fermion',str(cfg),'--out',str(tmp_path/'second')])
    with np.load(folder/'C5_smeft_at_MS.npz') as a, np.load(
            tmp_path/'second/B_-1/C5_smeft_at_MS.npz') as b:
        np.testing.assert_allclose(a['C5_SMEFT_MS'],b['C5_SMEFT_MS'],rtol=1e-13,atol=0)
    bad = json.loads(cfg.read_text())
    bad['lambdaT3'] = [1,0]
    cfg.write_text(json.dumps(bad))
    with pytest.raises(ValueError,match='combine'):
        main(['--fermion',str(cfg),'--out',str(tmp_path/'bad')])


def test_matched_catalogue(tmp_path):
    from common.T3Model import ALL_MODELS
    root = tmp_path/'matched'
    main(['--matched-demo','all','--mode','strict_one_loop','--out',str(root)])
    for model in ALL_MODELS:
        check = json.loads((root/model/'manifest.json').read_text())['triangle_check']
        assert check['strict_vs_UV_leading'] < 2e-12
        assert 0 < check['strict_vs_UV_exact'] < 6e-4


def test_matching_scales_and_hierarchy(tmp_path):
    cfg = json.loads(EXAMPLE.read_text())
    cfg.update(fermion_matching='t3_triangle',majorana_masses_gev=[8e4,1e5,1.3e5])
    gaps = []
    for i,(mf,ms) in enumerate([(1e5,1e3),(7e4,1e3),(1e5,1800),(1e6,1e3)]):
        cfg.update(mu_f_gev=mf,mu_s_gev=ms)
        if i==3:
            cfg['majorana_masses_gev'] = [8e5,1e6,1.3e6]
        path = tmp_path/'point.json'
        path.write_text(json.dumps(cfg))
        dest = tmp_path/str(i)
        main(['--fermion',str(path),'--mode','strict_one_loop','--out',str(dest)])
        folder = dest/'B_-1'
        check = json.loads((folder/'manifest.json').read_text())['triangle_check']
        assert check['strict_vs_UV_leading'] < 2e-12
        gaps.append(check['strict_vs_UV_exact'])
        with np.load(folder/'C5_smeft_at_MS.npz') as data:
            actual = data['C5_SMEFT_MS']
        if i==0:
            first = actual
        elif i<3:
            np.testing.assert_allclose(actual,first,rtol=2e-12,atol=1e-30)
    assert gaps[-1] < gaps[0]/50


def test_uv_integral_equal_masses():
    from Numerical.matching.FermionMatching import triangle_reference
    for r in (1e-8,.02,.7):
        exact,leading = triangle_reference(r,r)
        assert exact == pytest.approx((np.log(r)+1-r)/(1-r)**2,rel=2e-13)
        assert leading == pytest.approx(np.log(r)+1,rel=2e-13)


def test_light_higgs_block():
    from Numerical.matching.FermionMatching import light_beta
    from Numerical.matching.ScalarMatching import master_weinberg_template
    from Numerical.running.SMEFT import sm_weinberg_beta
    rng = np.random.default_rng(28)
    k,ye,yu,yd = rng.normal(size=(4,3,3))+1j*rng.normal(size=(4,3,3))
    k += k.T.copy()
    def embed(x):
        return np.einsum('pq,ijab->piqjab',x,master_weinberg_template()).reshape(6,6,4,4)
    c = np.zeros((6,6,12,12),complex)
    c[:,:,:4,:4] = embed(k)
    ref = sm_weinberg_beta(gY=.36,g2_value=.65,g3=1.1,lambdaH_value=.25,
                           ye=ye,yu=yu,yd=yd,K=k)[-1]
    actual = light_beta(c,np.zeros((12,)*4),'B_-1',.36,.65,.25,ye,yu,yd)
    np.testing.assert_allclose(actual[:,:,:4,:4],embed(ref),rtol=1e-13,atol=1e-13)


def test_running_demonstration(tmp_path):
    from common.T3Model import ALL_MODELS
    root = tmp_path/'light'
    main(['--running-demo','all','--mode','strict_one_loop','--out',str(root)])
    for model in ALL_MODELS:
        meta = json.loads((root/model/'manifest.json').read_text())
        assert meta['eft1_flow']=='light_sm'
        assert meta['triangle_check']['strict_vs_UV_leading']<2e-12


def test_light_llss_complex_yukawa():
    from Numerical.matching.FermionMatching import H,light_beta,tensors
    from Numerical.running.Wilson import Couplings,master_beta,total_beta
    rng = np.random.default_rng(83)
    ye = rng.normal(size=(3,3))+1j*rng.normal(size=(3,3))
    y = rng.normal(size=(2,3,3))+1j*rng.normal(size=(2,3,3))
    tree,q = tensors(y,np.arange(1.,4.),np.zeros((2,2)),'B_-3')
    # Explicit L and e^c fields. The Weyl vertex is Ye* H*.
    full = np.zeros((9,9,12,12),complex)
    full[:6,:6] = tree
    vertex = np.zeros((9,9,12),complex)
    vertex[:6,6:,:4] = np.einsum('pr,ia->pira',ye.conj(),H.conj()).reshape(6,3,4)
    vertex[6:,:6] = vertex[:6,6:].swapaxes(0,1)
    ref = total_beta(master_beta(full,Couplings(vertex,q,())))
    z = np.zeros_like(ye)
    reduced = light_beta(tree,q,'B_-3',0.,0.,0.,ye,z,z)
    np.testing.assert_allclose(reduced[:,:,4:,4:],ref[:6,:6,4:,4:],rtol=1e-12,atol=1e-13)


def test_scalar_sm_and_radial_limits():
    from Numerical.matching.FermionMatching import (
        scalar_gauge_data,scalar_legs,quartic_beta,mass_beta,radial_tensor)
    from Numerical.running.SMEFT import sm_weinberg_beta
    gy,g2,lh = .36,.65,.256
    ye,yu,yd = [v*np.eye(3) for v in (.01,.5,.02)]
    trace,h4 = [sum(w*np.trace((y@y.T)**p)
                for w,y in zip((1,3,3),(ye,yu,yd))) for p in (1,2)]
    legs = scalar_legs('A_+0',gy,g2,trace)
    _,boxes = scalar_gauge_data('A_+0')
    q = np.zeros((12,)*4)
    q[:4,:4,:4,:4] = lh*radial_tensor(4)
    q[4:6,4:6,4:6,4:6] = .17*radial_tensor(2)
    dq = quartic_beta(q,legs,boxes,gy,g2,h4)
    ref = sm_weinberg_beta(gY=gy,g2_value=g2,g3=1.1,lambdaH_value=lh,
                           ye=ye,yu=yu,yd=yd,K=np.zeros((3,3)))[3]
    np.testing.assert_allclose(dq[:4,:4,:4,:4],ref*radial_tensor(4),atol=1e-13)
    assert dq[4,4,4,4]/3 == pytest.approx(10*.17**2)
    m = np.diag([-7800.]*4+[2e6]*8)
    dm = mass_beta(q,m,legs)
    assert dm[4,4] == pytest.approx(4*.17*2e6)
    assert dm[0,0] == pytest.approx(-7800*(6*lh+2*trace-1.5*gy**2-4.5*g2**2))


def test_dynamic_scalar_catalogue(tmp_path):
    from common.T3Model import ALL_MODELS
    from Numerical.matching.ScalarMatching import scalar_gauge_ward_residuals
    root = tmp_path/'dynamic'
    main(['--scalar-demo','all','--mode','strict_one_loop','--out',str(root)])
    for model in ALL_MODELS:
        folder = root/model
        report = json.loads((folder/'manifest.json').read_text())
        assert report['triangle_check']['strict_vs_UV_leading']<2e-12
        assert report['scalar_gauge_ward_diagnostic']['passed']
        with np.load(folder/'inputs/background.npz') as z, np.load(folder/'scalar_mass_basis.npz') as out:
            assert scalar_gauge_ward_residuals(z['quartic_real_full_mf'],
                z['mass_squared_full_mf'][4:,4:],z['scalar_gauge_generators_full'])['passed']
            assert not np.allclose(z['quartic_real_full_mf'],z['quartic_real_full_ms'])
            assert not np.allclose(z['mass_squared_full_mf'][4:,4:],z['mass_squared_gev2_ms'])
            np.testing.assert_allclose(out['mass_squared_eigenvalues_gev2'],
                                       np.linalg.eigvalsh(z['mass_squared_gev2_ms']))


def test_uv_chain_and_comparison(tmp_path):
    from common.T3Model import ALL_MODELS, MIXED
    import csv
    root = tmp_path/'chain'
    main(['--uv-demo','all','--compare','--out',str(root)])
    with (root/'summary.csv').open() as handle:
        rows = list(csv.DictReader(handle))
    assert len(rows)==len(ALL_MODELS)
    for row in rows:
        folder = root/row['model']
        assert float(row['strict_vs_UV_leading'])<2e-12
        assert float(row['strict_vs_UV_exact'])<.001
        assert float(row['propagator_vs_spectral'])<2e-11
        assert np.isfinite(float(row['relative_c5_shift_ms']))
        report = json.loads((folder/'manifest.json').read_text())
        assert report['executed_stages'][0]=='UV_one_loop_running'
        assert report['uv_running']['mass_rotation_residual']<1e-12
        assert report['uv_running']['scalar_ward_mf']['passed']
        assert report['scalar_gauge_ward_diagnostic']['passed']
        src = json.loads((folder/'inputs/fermion.json').read_text())
        # Exact one-loop inverse-squared gauge evolution above MF.
        for i,key in enumerate(('gY','g2')):
            b = report['uv_running']['gauge_beta_uv'][i]
            inv = src['sm_at_uv'][key]**-2-b*np.log(src['mu_f_gev']/src['mu_uv_gev'])/(8*np.pi**2)
            assert report['uv_running']['gauge_mf'][i]**-2==pytest.approx(inv,rel=1e-10)

    # Rotate arbitrary complex UV mass and vertex inputs before both flows.
    def encode(x):
        return {'real':x.real.tolist(),'imag':x.imag.tolist()}
    rng = np.random.default_rng(40)
    def unitary():
        return np.linalg.qr(rng.normal(size=(3,3))+1j*rng.normal(size=(3,3)))[0]
    for model in ['B_-1','C_-1','D_+0','E_-2','A_-4']:
        raw = json.loads((root/model/'inputs/fermion.json').read_text())
        u = unitary()
        v = u if model in MIXED else unitary()
        m = np.diag(raw.pop('majorana_masses_gev' if model in MIXED else 'dirac_masses_gev'))
        raw['heavy_mass_matrix_gev'] = encode(u.T@m@v)
        x = raw['Y']
        y = np.array(x['real'])+1j*np.array(x['imag'])
        raw['Y'] = encode(np.array([y[0]@u,y[1]@v]))
        if 'YConj' in raw:
            x = raw['YConj']
            raw['YConj'] = encode((np.array(x['real'])+1j*np.array(x['imag']))@
                                  (u if model.endswith('+0') else v))
        path = tmp_path/'point.json'
        path.write_text(json.dumps(raw))
        dst = tmp_path/model
        main(['--input',str(path),'--out',str(dst)])
        report = json.loads((dst/model/'manifest.json').read_text())
        assert report['triangle_check']['propagator_vs_spectral']<2e-11
        with np.load(root/model/'C5_smeft_at_MS.npz') as first, np.load(
                dst/model/'C5_smeft_at_MS.npz') as second:
            a,b = first['C5_SMEFT_MS'],second['C5_SMEFT_MS']
            assert np.linalg.norm(a-b)<2e-8*np.linalg.norm(a)


def test_uv_invalid_and_summary_only(tmp_path):
    out = tmp_path/'out'
    main(['--uv-demo','B_-1','--out',str(out)])
    raw = json.loads((out/'B_-1/inputs/fermion.json').read_text())
    path = tmp_path/'bad.json'
    for update in [dict(mu_uv_gev=raw['mu_f_gev']),dict(additional_quartics_uv=[[4,4,4,4,.3]]),
                   dict(sm_at_ms={})]:
        path.write_text(json.dumps(dict(raw,**update)))
        with pytest.raises(ValueError):
            main(['--input',str(path),'--out',str(tmp_path/'bad')])
        assert not (tmp_path/'bad').exists()
    reduced = tmp_path/'reduced'
    main(['--uv-demo','B_-1','--summary-only','--out',str(reduced)])
    assert {p.name for p in reduced.iterdir()}=={'summary.csv','summary.json'}
    assert (out/'summary.json').read_bytes()==(reduced/'summary.json').read_bytes()

# General t3 reference c5

"""Frozen-reference Yukawa transfer checks with nondegenerate fermion masses.

Saved one-loop outputs are exploratory and do not imply physical EFT1 matching.
Absolute mass snapshots are deliberately not asserted for replaceable source files.
"""

import copy
from hashlib import sha256
import json
from pathlib import Path
import sys
import pytest

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from validation.matching import NativeCoefficients as num
from validation.matching import fixed_order_references as ref


def test_manifest_extract_and_mismatch(tmp_path):
    slug = ref.run_generalt3_referencec5_REFERENCE_ID['B_-1'][0]
    folder = tmp_path/'configs/benchmarks'
    folder.mkdir(parents=True)
    z = lambda value: {'real':value,'imag':0.}
    y = lambda value: {
        'real':[[value]*3 for _ in range(3)],
        'imag':[[0]*3 for _ in range(3)],
    }
    mass = {'real':[[100000.,0.,0.],[0.,110000.,0.],[0.,0.,120000.]],
            'imag':[[0]*3 for _ in range(3)]}
    frozen = {
        'representation': {
            'd_s1':2,'d_s2':2,'d_f':1,'alpha':-1,'shared_scalar':False,
        },
        'numerical':{'vev_gev':246.22},
        'benchmark_search':{'enabled':False},
        'sensitivity':{'enabled':False},
        'base_state':{'ordinary':{
            'y1':y(.0001), 'y2':y(.0002), 'MF':mass,
            'mS1Sq':1.3e6, 'mS2Sq':1.e6,
            'lambdaT3':z(0.1),
            'lambdaHHdagS2S2':z(0.),
            'lambdaHHdagS1barS1bar':z(0.),
        }},
    }
    path = folder/(slug+'.json')
    path.write_text(json.dumps(frozen), encoding='utf-8')
    digest = sha256(path.read_bytes()).hexdigest()
    entries = [{
        'model':slug,'sha256':digest,
        'config_path':'configs/benchmarks/'+slug+'.json',
    }]
    entries.extend({'model':f'other_{i}'} for i in range(15))
    manifest = {'models': entries}
    original = {
        'model':'B_-1', 'verified_eight_real_mode_hessian':True,
        'original_mass_squared_A_gev2': {
            'real':[[1.4e6,1e4],[1e4,1.07e6]],
            'imag':[[0,0],[0,0]],
        },
    }
    parameter_path = tmp_path/'parameters.json'
    parameter_path.write_text(json.dumps(original), encoding='utf-8')
    config = ref.run_generalt3_referencec5_make_transfer('B_-1', manifest, path, parameter_path)
    assert config['fermion_masses_gev'] == [100000.,110000.,120000.]
    assert len(config['y1']) == 3 and len(config['y1'][0]) == 3
    assert config['reference_provenance']['mass_squared_difference_gev2'] == [100000.,70000.]
    assert config['mass_basis_compatible_with_frozen_reference'] is False
    assert config['reference_transfer_only'] is True
    assert config['quartics']['lambdaT3']['real'] == .1
    with pytest.raises(ValueError, match='hash changed'):
        bad = copy.deepcopy(frozen)
        bad['base_state']['ordinary']['mS2Sq'] = 9.e5
        path.write_text(json.dumps(bad), encoding='utf-8')
        ref.run_generalt3_referencec5_make_transfer('B_-1', manifest, path, parameter_path)
    path.write_text(json.dumps(frozen), encoding='utf-8')
    bad = copy.deepcopy(frozen)
    bad['base_state']['ordinary']['MF']['real'][0][1] = 4
    path.write_text(json.dumps(bad), encoding='utf-8')
    manifest['models'][0]['sha256'] = sha256(path.read_bytes()).hexdigest()
    with pytest.raises(ValueError, match='diagonal'):
        ref.run_generalt3_referencec5_make_transfer('B_-1', manifest, path, parameter_path)


def test_exploratory_original_masses_and_labels(tmp_path):
    source = ROOT/'output/general_t3_mass_eigen_matchete/one_loop_probe'
    params = ROOT/'output/general_t3_mass_eigen_matchete'
    if not (source/'B_m1_final_one_loop_probe.json').is_file():
        pytest.skip('Actual Matchete coefficient exports not installed')
    config = num.read_json(ROOT/'tests/fixtures/c5_illustrative.json')
    result, _ = num.numerical_model('B_-1', config, source, params, tmp_path)
    assert result['fermion_masses_gev'] == [100000]
    assert result['max_abs_mnu_eV'] > 0
    assert result['largest_takagi_mass_eV'] > 0
    assert result['max_abs_mnu_eV'] < result['largest_takagi_mass_eV']
    assert result['physical_c5_certified'] is False
    wrong = copy.deepcopy(config)
    wrong['fermion_masses_gev'] = [100000.,110000.]
    with pytest.raises(ValueError, match='count does not match'):
        num.numerical_model('B_-1', wrong, source, params, tmp_path)


def test_multiple_fermion_mass_flavours_are_independently_evaluated(tmp_path):
    source = ROOT/'output/general_t3_mass_eigen_matchete/one_loop_probe'
    params = ROOT/'output/general_t3_mass_eigen_matchete'
    if not (source/'B_m1_final_one_loop_probe.json').is_file():
        pytest.skip('Actual Matchete coefficient exports not installed')
    base = num.read_json(ROOT/'tests/fixtures/c5_illustrative.json')
    config = copy.deepcopy(base)
    for key in ('y1','y2'):
        for row in config[key]:
            value = row[0]
            row[:] = [copy.deepcopy(value) for _ in range(3)]
    config['fermion_masses_gev'] = [100000.,110000.,120000.]
    combined, _ = num.numerical_model('B_-1', config, source, params, tmp_path)
    assert combined['fermion_masses_gev'] == [100000.,110000.,120000.]
    expected = 0j
    for mass in (100000.,110000.,120000.):
        part = copy.deepcopy(base)
        part['fermion_mass_gev'] = mass
        result, _ = num.numerical_model('B_-1', part, source, params, tmp_path)
        value = result['symmetrized_C5_gev_inv'][0][0]
        expected += complex(value['real'], value['imag'])
    actual = combined['symmetrized_C5_gev_inv'][0][0]
    assert complex(actual['real'],actual['imag']) == pytest.approx(expected, rel=1e-10)
    assert combined['symmetry_max_abs_C5_gev_inv'] == 0
    assert combined['physical_c5_certified'] is False

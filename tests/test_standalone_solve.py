import json
import numpy as np
import pytest
from solve import main


def test_demo_and_replay(tmp_path):
    out = tmp_path/'first'
    main(['--demo','B_-1','--out',str(out)])
    folder = out/'B_-1'
    meta = json.loads((folder/'manifest.json').read_text())
    assert meta['normalization_and_status']['synthetic_fixture']
    assert meta['executed_stages'] == ['joint_scalar_bubble','SMEFT_running','observables']
    assert meta['observables']['scale_gev'] == 91.1876
    with np.load(folder/'C5_smeft_low.npz') as data:
        left = np.linalg.svd(data['ye'])[0][:,::-1]
        rotated = left.T @ data['m_nu_GeV'] @ left
        np.testing.assert_allclose(rotated, data['m_nu_charged_basis_GeV'], rtol=1e-12, atol=1e-29)
        np.testing.assert_allclose((data['pmns_abs']**2).sum(axis=0), 1., atol=1e-12, rtol=0)
    inputs = folder/'inputs'
    args = ['--wilson',str(inputs/'wilson.json'),'--background',str(inputs/'background.json')]
    replay = tmp_path/'second'
    main(args+['--out',str(replay)])
    assert (replay/'summary.json').read_bytes() == (out/'summary.json').read_bytes()
    with pytest.raises(SystemExit):
        main(args+['--out',str(replay)])
    background = inputs/'background.json'
    raw = json.loads(background.read_text())
    raw['matched_seed_id'] = 'other'
    background.write_text(json.dumps(raw))
    with pytest.raises(ValueError, match='matched_seed_id'):
        main(args+['--out',str(tmp_path/'rejected')])
    assert not (tmp_path/'rejected').exists()


def test_running_lepton_basis(tmp_path):
    from examples.NumericalDemo import make_fixture
    from Numerical.Pipeline import digest
    w, b = make_fixture('A_-4',tmp_path)
    path = b.parent/'background.npz'
    with np.load(path) as f:
        a = dict(f)
    a['ye'][0,1] = .002j
    a['ye'][1,2] = .003
    np.savez_compressed(path, **a)
    obj = json.loads(b.read_text())
    obj['tensor_npz_sha256'] = digest(path)
    b.write_text(json.dumps(obj))
    main(['--wilson',str(w),'--background',str(b),'--out',str(tmp_path/'out')])
    with np.load(tmp_path/'out/A_-4/C5_smeft_low.npz') as data:
        assert not np.array_equal(data['ye'], a['ye'])
        left = np.linalg.svd(data['ye'])[0][:,::-1]
        rotated = left.T @ data['m_nu_GeV'] @ left
        np.testing.assert_allclose(rotated, data['m_nu_charged_basis_GeV'], rtol=1e-12, atol=1e-29)


def test_uv_replay_and_threshold_order(tmp_path):
    output = tmp_path/'first'
    main(['--uv-demo','E_-2','--out',str(output),'--compare'])
    folder = output/'E_-2'
    meta = json.loads((folder/'manifest.json').read_text())
    stages = meta['executed_stages']
    assert stages[:4] == ['UV_one_loop_running','Dirac_tree_at_MF',
                           'T3_hard_LLHH_at_MF','dynamic_scalar_EFT1_running']
    assert stages[4:] == ['joint_scalar_bubble','SMEFT_running','observables']
    final = tmp_path/'replay'
    src = folder/'inputs'
    main(['--wilson',str(src/'wilson.json'),'--background',str(src/'background.json'),
          '--out',str(final),'--compare','--summary-only'])
    assert (final/'summary.json').read_bytes()==(output/'summary.json').read_bytes()


def test_portable_app(tmp_path):
    import subprocess
    import sys
    app = tmp_path/'T3.pyz'
    main(['--build-app',str(app)])
    options = ['--uv-demo','A_-4','--compare','--summary-only']
    main(options+['--out',str(tmp_path/'source')])
    subprocess.run([sys.executable,'-I',str(app),*options,'--out','portable'],
                   cwd=tmp_path,check=True)
    for name in ('summary.csv','summary.json'):
        assert (tmp_path/'source'/name).read_bytes()==(tmp_path/'portable'/name).read_bytes()

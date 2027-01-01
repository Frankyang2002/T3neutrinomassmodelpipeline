"""Run a T3 boundary from the UV, fermion or scalar threshold."""
import sys

# Run the repository's inspectable source rather than generating new bytecode
# caches. The source-only installer removes already-existing project caches.
if __name__ == "__main__":
    import os
    sys.dont_write_bytecode = True
    os.environ["PYTHONDONTWRITEBYTECODE"] = "1"

import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from common.T3Model import ALL_MODELS, MIXED
from Numerical.interfaces.Endpoint import run_case


# Only the maintained numerical modules and their small shared dependencies are
# packaged; historical studies and validation scripts are not runtime dependencies.
PORTABLE_FILES = (
    'Numerical/__init__.py', 'Numerical/matching/__init__.py',
    'Numerical/observables/__init__.py', 'Numerical/matching/mass_basis/__init__.py', 'Numerical/matching/mass_basis/ScalarMassBasis.py', 'Numerical/matching/mass_basis/ScalarBasis.py', 'Numerical/matching/mass_basis/FermionMassBasis.py',
    'Numerical/matching/ScalarMatching.py', 'Numerical/matching/CartesianBoundary.py', 'Numerical/Pipeline.py',
    'Numerical/running/Wilson.py', 'Numerical/matching/FermionMatching.py',
    'Numerical/running/SMEFT.py', 'Numerical/observables/Neutrinos.py',
    'Numerical/State.py', 'Numerical/interfaces/__init__.py',
    'Numerical/interfaces/Endpoint.py',
    'Numerical/interfaces/RGBetaInputs.py', 'Numerical/running/__init__.py',
    'Numerical/running/IVP.py', 'Numerical/running/BetaFunctions.py',
    'Numerical/running/Renormalisable.py', 'Numerical/running/Cartesian.py', 'Numerical/running/SourceWilson.py', 'Lagrangian/model/CartesianInvariants.py',
    'Numerical/running/WilsonBeta.py',
    'common/T3Model.py', 'examples/__init__.py',
    'examples/NumericalDemo.py', 'examples/numerical_example.json',
)


def compare_thresholds(w,b,folder,low):
    """Reuse the same evolved endpoint and change only the power counting."""
    import numpy as np
    strict = folder/'strict'
    fixed = run_case(wilson_manifest=w,background_manifest=b,output_dir=strict,
                     mu_low=low,mode='strict_one_loop')
    with np.load(strict/'C5_smeft_at_MS.npz') as a, np.load(folder/'C5_smeft_at_MS.npz') as bdata:
        reference = a['C5_SMEFT_MS']
        shift = np.linalg.norm(bdata['C5_SMEFT_MS']-reference)
        scale = np.linalg.norm(reference)
    return dict(strict_masses_ev=fixed['observables']['masses_ev'],
                relative_c5_shift_ms=float(shift/scale) if scale else None,
                **{k:v for k,v in fixed.get('triangle_check',{}).items()
                   if k in ('strict_vs_UV_leading','strict_vs_UV_exact','propagator_vs_spectral')})


def write_table(results,rows):
    import csv
    with (results/'summary.csv').open('w',newline='',encoding='utf8') as out:
        writer = csv.writer(out)
        writer.writerow(['model','mode','synthetic','scale_gev','ordering',
                         'm1_ev','m2_ev','m3_ev','dm21_ev2','dm31_ev2',
                         'strict_m1_ev','strict_m2_ev','strict_m3_ev',
                         'relative_c5_shift_ms','strict_vs_UV_leading','strict_vs_UV_exact','propagator_vs_spectral'])
        for r in rows:
            check = r.get('comparison',{})
            writer.writerow([r['model'],r['mode'],r['synthetic'],r['scale_gev'],r['ordering'],
                             *r['masses_ev'],r['dm21_ev2'],r['dm31_ev2'],
                             *check.get('strict_masses_ev',[None]*3),
                             check.get('relative_c5_shift_ms'),check.get('strict_vs_UV_leading'),
                             check.get('strict_vs_UV_exact'),check.get('propagator_vs_spectral')])


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument('--build-app',type=Path,help='Create a portable .pyz file')
    group.add_argument('--demo', choices=(*ALL_MODELS, 'all'), help='Synthetic algebra only')
    group.add_argument('--uv-demo',choices=(*ALL_MODELS,'all'),help='One Cartesian UV boundary through SMEFT')
    group.add_argument('--scalar-demo', choices=(*ALL_MODELS,'all'), help='Running scalar potential and masses')
    group.add_argument('--running-demo', choices=(*ALL_MODELS,'all'), help='Matched demo with light SM EFT1 running')
    group.add_argument('--matched-demo', choices=(*ALL_MODELS,'all'), help='Native demo including finite T3 triangle')
    group.add_argument('--native-demo', choices=(*ALL_MODELS,'all'), help='Synthetic PL and archived HHSS conventions')
    group.add_argument('--fermion-demo', choices=(*ALL_MODELS,'all'))
    group.add_argument('--fermion','--input', type=Path, help='T3 fermion or UV JSON')
    group.add_argument('--wilson', type=Path, help='Evolved EFT1 Wilson manifest at MS')
    parser.add_argument('--background', type=Path, help='Matching scalar and SM background manifest')
    parser.add_argument('--out', type=Path, help='New result directory')
    parser.add_argument('--low', type=float, default=91.1876, help='Final scale in GeV')
    parser.add_argument('--mode', choices=('rge_improved','strict_one_loop'), default='rge_improved')
    parser.add_argument('--compare',action='store_true',help='Also run strict counting on the same endpoint')
    parser.add_argument('--general-quartics',action='store_true',help='All invariant quartics in the synthetic UV demo')
    parser.add_argument('--summary-only',action='store_true',help='Keep only JSON and CSV summaries')
    args = parser.parse_args(argv)
    if args.general_quartics and not args.uv_demo:
        parser.error('--general-quartics requires --uv-demo')
    if args.build_app:
        import zipfile
        root = Path(__file__).resolve().parent
        if not root.is_dir():
            parser.error('Build the app from the extracted source')
        files = [root / name for name in PORTABLE_FILES]
        with zipfile.ZipFile(args.build_app,'x',compression=zipfile.ZIP_DEFLATED) as z:
            z.write(root/'solve.py','__main__.py')
            z.writestr('common/__init__.py','')
            z.writestr('Lagrangian/__init__.py','')
            z.writestr('Lagrangian/model/__init__.py','')
            for f in files:
                z.write(f,f.relative_to(root).as_posix())
        return 0
    if not args.out:
        parser.error('Specify a new --out directory')
    if args.compare and args.mode!='rge_improved':
        parser.error('--compare uses rge_improved as the primary result')
    dynamic = args.uv_demo or args.scalar_demo
    light = dynamic or args.running_demo
    matched = light or args.matched_demo
    selected = matched or args.native_demo or args.fermion_demo
    if bool(args.wilson) != bool(args.background):
        parser.error('Supply --wilson and --background together')
    if args.out.exists():
        parser.error('Use a new --out directory')
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=args.out.parent) as tmp:
        work = Path(tmp)
        results = work / 'results'
        if selected:
            from examples.NumericalDemo import example
            models = ALL_MODELS if selected=='all' else [selected]
            options = dict(native=not (args.fermion_demo or args.uv_demo),
                           matched=bool(matched),light=bool(light),
                           dynamic=bool(dynamic),uv=bool(args.uv_demo),general_quartics=args.general_quartics)
            pairs = (example(m,work/'inputs'/m,**options) for m in models)
        elif args.fermion:
            from Numerical.interfaces.Endpoint import prepare
            pairs = [prepare(args.fermion, work/'inputs')]
        elif args.demo:
            from examples.NumericalDemo import make_fixture
            models = ALL_MODELS if args.demo == 'all' else [args.demo]
            pairs = (make_fixture(model, work/'inputs') for model in models)
        else:
            pairs = [(args.wilson, args.background)]
        rows = []
        for w,b in pairs:
            folder = results / str(len(rows))
            report = run_case(wilson_manifest=w, background_manifest=b, output_dir=folder,
                              mu_low=args.low, mode=args.mode)
            name = report['model']
            if args.fermion or selected:
                kind = 'Majorana' if name in MIXED else 'Dirac'
                report['executed_stages'][:0] = [kind+'_tree_at_MF','quartic_only_EFT1_running']
                meta = json.loads(w.read_text())
                report['input_stage'] = ('general_heavy_flavour_vertices_at_MF'
                    if 'fermion_mass_rotation_mf' in meta else 'mass_eigenstate_vertices_at_MF')
                report['fermion_input_format'] = meta['fermion_input_format']
                report['limitations'] = ['Only selected HHSS terms in the supplied convention', 'No UV running or finite MF matching',
                    'Frozen scalar portal only in EFT1', 'SM parameters independently supplied at MS']
                report['eft1_flow'] = meta['eft1_flow']
                if meta['eft1_flow']=='light_sm':
                    report['executed_stages'][1] = 'light_SM_EFT1_running'
                    report['limitations'][2] = 'Frozen HHSS and scalar masses. Restricted LLHH and LLSS running'
                if meta['eft1_flow']=='dynamic_scalar':
                    report['executed_stages'][1] = 'dynamic_scalar_EFT1_running'
                    reference=report['rge_bookkeeping']['scalar_threshold_background_reference']
                    report['limitations'][2] = f'Restricted LLHH and LLSS running. Selected {reference} scalar background'
                if 'triangle_check' in report:
                    report['executed_stages'].insert(1,'T3_hard_LLHH_at_MF')
                    report['limitations'][1] = 'No UV running. Only leading-power T3 triangle at MF'
                if 'uv_running' in meta:
                    report['executed_stages'].insert(0,'UV_one_loop_running')
                    report['input_stage'] = 'cartesian_UV'
                    report['limitations'] = [
                        'Selected inert Cartesian UV interactions and restricted LLHH/LLSS flow',
                        'Tree continuity for renormalisable couplings at thresholds',
                        'Leading-power T3 triangle only' if 'triangle_check' in report else 'Tree MF matching only']
                (folder/'manifest.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n',encoding='utf8')
                if args.fermion:
                    (w.parent/'fermion.json').write_bytes(args.fermion.read_bytes())
            if args.demo or args.fermion or selected:
                (folder/'inputs').mkdir()
                for path in w.parent.iterdir():
                    path.rename(folder/'inputs'/path.name)
            if args.compare:
                # The generated inputs have just moved under the result directory.
                source = folder/'inputs'
                wc,bc = (source/w.name,source/b.name) if source.is_dir() else (w,b)
                comparison = compare_thresholds(wc,bc,folder,args.low)
            if args.summary_only:
                import shutil
                shutil.rmtree(folder)
            else:
                folder.rename(results/name)
            row = {'model':name, 'synthetic':report['normalization_and_status']['synthetic_fixture'],
                   'status':report['status'], 'mode':args.mode, **report['observables']}
            if args.compare:
                row['comparison'] = comparison
            rows.append(row)
            label = 'SYNTHETIC' if row['synthetic'] else 'CONDITIONAL'
            print(label, name, row['ordering'], 'masses (eV)', *row['masses_ev'])
        write_table(results,rows)
        (results/'summary.json').write_text(json.dumps(rows, indent=2, allow_nan=False)+'\n', encoding='utf8')
        if args.out.exists():
            raise FileExistsError(args.out)
        results.rename(args.out)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())

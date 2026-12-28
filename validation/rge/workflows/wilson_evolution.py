"""Independent validation calculations: wilson evolution.

Original source-specific checks and their acceptance gates remain distinct.
"""
from __future__ import annotations

import sys as _validation_cli_sys
if not __package__:
    from pathlib import Path as _ValidationPath
    _validation_cli_sys.path.insert(0, str(_ValidationPath(__file__).resolve().parents[3]))
    _validation_cli_sys.dont_write_bytecode = True

import argparse
import hashlib
from pathlib import Path
import sys
from Numerical.running.Wilson import MODELS
from Numerical.running.Wilson import boundary_coordinates
from Numerical.running.Wilson import aggregate_source_coordinates
from Numerical.running.Wilson import digest
from Numerical.running.Wilson import evolve_given_gamma
from Numerical.running.Wilson import read_json
from Numerical.running.Wilson import save_json
from Numerical.running.Wilson import tag
from Numerical.running.Wilson import verify_batch
from validation.rge.GeneralT3WilsonPolynomialBatch import FORMAT
from validation.rge.GeneralT3WilsonPolynomialBatch import STATUS
from validation.rge.GeneralT3WilsonPolynomialBatch import build_polynomial_bridge
from validation.rge.GeneralT3WilsonPolynomialBatch import master_weinberg_polynomial_check

# RunT3GeneralWilsonEvolution reference
runt3_general_wilson_evolution_ROOT=Path(__file__).resolve().parents[3]
runt3_general_wilson_evolution_DEFAULT_INPUT=Path('output/general_observable/ordered_wilson_tensor_v3')
runt3_general_wilson_evolution_DEFAULT_OUTPUT=Path('output/general_observable/wilson_eft1_evolution_preflight_v1')


def resolve(path:Path) -> Path:
    return path.resolve() if path.is_absolute() else (runt3_general_wilson_evolution_ROOT/path).resolve()


def run(args:argparse.Namespace) -> int:
    inp=resolve(args.boundary_root)
    out=resolve(args.output_root)
    inspected=verify_batch(inp)
    selection=MODELS if args.all else (args.model,)
    rows=[]
    for model in selection:
        info=inspected[model]
        row={k:v for k,v in info.items() if k not in ('coordinates','initial')}
        raw=read_json(Path(info['tensor_file']))
        source_labels,source_values,_=boundary_coordinates(raw,model)
        combined_labels,combined_values=aggregate_source_coordinates(source_labels,source_values)
        combined_path=out/tag(model)/'summed_ordered_boundary.json'
        save_json(combined_path, {
            'format':'t3-summed-ordered-source-wilson-boundary-v1',
            'model':model,'ordered_tensor_sha256':info['tensor_sha256'],
            'mu_F_gev':info['mu_F_gev'],
            'coordinate_basis':'ordered_Matchete_real_components_with_flavour',
            'coordinates':combined_labels,
            'real':combined_values.real.tolist(),
            'imag':combined_values.imag.tolist(),
            'uncombined_source_coordinate_count':len(source_labels),
            'combined_coordinate_count':len(combined_labels),
            'canonical_C_ijab_normalization_certified':False,
            'physical_eft1_wilson_running_certified':False,
        })
        row['summed_ordered_boundary_file']=str(combined_path)
        row['summed_ordered_coordinate_count']=len(combined_labels)
        if args.mode=='preflight':
            row['status']='BoundaryVerifiedGammaNotSupplied'
            row['full_gamma_available']=False
            if args.emit_coordinates:
                save_json(out/tag(model)/'gamma_basis_requirements.json',{
                    'format':'t3-gamma-coordinate-requirements-v1',
                    'model':model,
                    'ordered_tensor_sha256':info['tensor_sha256'],
                    'mu_F_gev':info['mu_F_gev'],
                    'source_coordinates':combined_labels,
                    'source_term_coordinates_combined_by_exact_order':True,
                    'closure_coordinates_must_be_supplied_by_gamma_source':True,
                    'gamma_matrix_derived':False,
                })
        else:
            source=resolve(args.gamma_root)/tag(model)/'gamma.json'
            try:
                if not source.is_file():
                    raise FileNotFoundError(f'Gamma source not found: {source}')
                g=read_json(source)
                raw=read_json(Path(info['tensor_file']))
                result=evolve_given_gamma(raw,model,info['tensor_sha256'],g,
                                         npoints=args.points,max_dim=args.max_gamma_dim)
                save_json(out/tag(model)/'conditional_gamma_running.json',result)
                row.update({'status':result['status'],
                            'gamma_sha256':digest(source),
                            'closure_zero_initial_coordinates':result['closure_zero_initial_coordinates'],
                            'relative_change':result['relative_change'],
                            'trajectory_file':str(out/tag(model)/'conditional_gamma_running.json')})
            except (FileNotFoundError,KeyError,ValueError,RuntimeError,TypeError) as exc:
                row.update({'status':'GammaBlocked','reason':f'{type(exc).__name__}: {exc}'})
        rows.append(row)
        print(f"{model}: {row['status']}"+(f"; {row['reason']}" if 'reason' in row else ''),flush=True)
    summary={'format':'t3-all16-ordered-wilson-gamma-handoff-v1',
             'mode':args.mode,
             'status':('VerifiedBoundaryPreflightNoGamma' if args.mode=='preflight'
                       else 'ConditionalGammaTransport' if all(x['status']=='ConditionalExplicitGammaNumericalTransport' for x in rows)
                       else 'ConditionalGammaIncomplete'),
             'selected_model_count':len(selection),
             'verified_complete_16_model_boundary':True,
             'conditional_gamma_evolved_count':sum(r['status']=='ConditionalExplicitGammaNumericalTransport' for r in rows),
             'blocked_gamma_count':sum(r['status']=='GammaBlocked' for r in rows),
             'physical_eft1_wilson_running_certified':False,
             'canonical_wilson_normalization_certified':False,
             'scalar_threshold_c5_computed':False,
             'results':rows}
    save_json(out/'summary.json',summary)
    print(f"Verified matching tensors: 16/16; conditional gamma evolved: {summary['conditional_gamma_evolved_count']}/{len(selection)}; gamma blocked: {summary['blocked_gamma_count']}; physical EFT1 running: NOT CERTIFIED")
    return 1 if summary['blocked_gamma_count'] else 0


def runt3_general_wilson_evolution_main(argv:list[str]|None=None) -> int:
    ap=argparse.ArgumentParser(description='Inspect all 16 ordered T3 Wilson boundaries; conditionally evolve exact gamma.\n\nBy default, only preflight is performed: it never manufactures a gamma matrix.\nUse --mode evolve --gamma-root <directory> only with independently supplied\nfull gamma samples in the exact ordered-source basis.\n\nExample:\n python -X utf8 -m validation.rge.workflows.wilson_evolution RunT3GeneralWilsonEvolution --all --mode preflight\n')
    choice=ap.add_mutually_exclusive_group(required=True)
    choice.add_argument('--all',action='store_true')
    choice.add_argument('--model',choices=MODELS)
    ap.add_argument('--mode',choices=('preflight','evolve'),default='preflight')
    ap.add_argument('--boundary-root',type=Path,default=runt3_general_wilson_evolution_DEFAULT_INPUT)
    ap.add_argument('--output-root',type=Path,default=runt3_general_wilson_evolution_DEFAULT_OUTPUT)
    ap.add_argument('--gamma-root',type=Path)
    ap.add_argument('--points',type=int,default=41)
    ap.add_argument('--max-gamma-dim',type=int,default=2500)
    ap.add_argument('--emit-coordinates',action='store_true')
    args=ap.parse_args(argv)
    if args.mode=='evolve' and args.gamma_root is None:
        ap.error('--mode evolve requires --gamma-root; no gamma is inferred')
    try:return run(args)
    except (OSError,ValueError,KeyError,TypeError) as exc:
        print('BLOCKED: '+f'{type(exc).__name__}: {exc}',file=sys.stderr)
        return 2

# RunT3GeneralWilsonPolynomialBatch reference
runt3_general_wilson_polynomial_batch_ROOT = Path(__file__).resolve().parents[3]
runt3_general_wilson_polynomial_batch_DEFAULT_INPUT = Path('output/general_observable/ordered_wilson_tensor_v3')
runt3_general_wilson_polynomial_batch_DEFAULT_OUTPUT = Path('output/general_observable/general_wilson_polynomial_batch_v1')


def absolute(path: Path) -> Path:
    return path.resolve() if path.is_absolute() else (runt3_general_wilson_polynomial_batch_ROOT / path).resolve()


def verified_source_path(model: str, payload: dict, input_root: Path) -> Path:
    directory = input_root / tag(model)
    if model in ('B_-1','C_-1'):
        path = directory / 'source_flavour.json'
        if not path.is_file():
            raise FileNotFoundError(f'{model}: missing native matched source_flavour.json')
    else:
        raw = payload.get('source_boundary')
        if not isinstance(raw, str) or not raw:
            raise ValueError(f'{model}: missing original Matchete boundary path')
        path = absolute(Path(raw))
        if not path.is_file():
            raise FileNotFoundError(f'{model}: original source boundary missing: {path}')
        if digest(path) != payload.get('source_boundary_sha256'):
            raise ValueError(f'{model}: original source boundary SHA-256 mismatch')
    return path


def runt3_general_wilson_polynomial_batch_main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description='Generic all-16 Matchete -> symmetric polynomial Wilson-coordinate bridge.\n\nRead-only source inputs. Output is not physical matching normalization or EFT1\nWilson running; no gamma matrices are invented.\n\n  python -X utf8 -m validation.rge.workflows.wilson_evolution RunT3GeneralWilsonPolynomialBatch --all\n')
    selector = ap.add_mutually_exclusive_group(required=True)
    selector.add_argument('--all', action='store_true')
    selector.add_argument('--models', help='Comma-separated subset (for diagnostics)')
    ap.add_argument('--boundary-root', type=Path, default=runt3_general_wilson_polynomial_batch_DEFAULT_INPUT)
    ap.add_argument('--output-root', type=Path, default=runt3_general_wilson_polynomial_batch_DEFAULT_OUTPUT)
    ap.add_argument('--skip-master-check', action='store_true',
                    help='Fixture-only: omit one-generation master Weinberg check')
    args = ap.parse_args(argv)
    if args.all:
        chosen = MODELS
    else:
        chosen = tuple(x.strip() for x in args.models.split(',') if x.strip())
        if not chosen or len(set(chosen)) != len(chosen) or not set(chosen) <= set(MODELS):
            ap.error('Unknown/duplicate model selection')
    src = absolute(args.boundary_root)
    out = absolute(args.output_root)
    if out == src or src in out.parents or out in src.parents:
        ap.error('Output and input must be distinct non-nested directories')
    try:
        checked = verify_batch(src)  # require full verified v3 input even for subsets
        master = None if args.skip_master_check else master_weinberg_polynomial_check()
    except (OSError, ValueError, KeyError, RuntimeError, ImportError) as exc:
        print(f'BLOCKED: {type(exc).__name__}: {exc}', file=sys.stderr)
        return 2
    reports = []
    for model in chosen:
        try:
            original_file = src / tag(model) / 'ordered_tensor.json'
            payload = read_json(original_file)
            source_file = verified_source_path(model, payload, src)
            source = read_json(source_file)
            bridge = build_polynomial_bridge(model, payload, source)
            bridge.update({
                'ordered_boundary_sha256':digest(original_file),
                'operator_source_sha256':digest(source_file),
                'operator_source_file':str(source_file),
            })
            path = out / tag(model) / 'polynomial_bridge.json'
            save_json(path, bridge)
            row = {'model':model, 'status':bridge['status'],
                   'source_PL_term_count':bridge['source_PL_term_count'],
                   'independent_symmetric_coordinate_count':bridge['independent_symmetric_coordinate_count'],
                   'polynomial_relative_error':bridge['polynomial_identity']['relative_monomial_difference'],
                   'flavour_permutation_histogram':bridge['flavour_permutation_histogram'],
                   'ordered_boundary_sha256':checked[model]['tensor_sha256'],
                   'output_file':str(path)}
        except (OSError, ValueError, TypeError, KeyError, IndexError, RuntimeError) as exc:
            row = {'model':model, 'status':'Blocked', 'reason':f'{type(exc).__name__}: {exc}'}
            save_json(out / tag(model) / 'error.json', row)
        reports.append(row)
        print(f'{model}: {row["status"]}', flush=True)
        save_json(out / 'summary.json', {
            'format':FORMAT,
            'status':('PolynomialBatchVerified_NoSpinorNormalization'
                      if len(reports)==len(chosen) and all(r['status']==STATUS for r in reports)
                      else 'PartialOrBlocked'),
            'models_requested':len(chosen),
            'models_verified':sum(r['status']==STATUS for r in reports),
            'models_blocked':sum(r['status']=='Blocked' for r in reports),
            'full_16_model_run':args.all,
            'master_weinberg_internal_polynomial_check':master,
            'matchete_to_master_spinor_normalization_certified':False,
            'physical_eft1_wilson_rge_computed':False,
            'results':reports,
        })
    n = sum(r['status']==STATUS for r in reports)
    print(f'Polynomial coordinate bridges: {n}/{len(chosen)}; '
          'physical Matchete spinor normalization and EFT1 running: NOT CERTIFIED')
    return 0 if n==len(chosen) else 2


def main():
    """Dispatch an individual independent check; no change to its arguments."""
    import sys
    checks = ('RunT3GeneralWilsonEvolution', 'RunT3GeneralWilsonPolynomialBatch')
    if len(sys.argv) < 2 or sys.argv[1] not in checks:
        print("Usage: python -m validation.rge.workflows.wilson_evolution <check> [options]")
        print("Checks:", ", ".join(checks))
        return 0 if len(sys.argv) > 1 and sys.argv[1] in ("-h", "--help") else 2
    check = sys.argv.pop(1)
    if check == 'RunT3GeneralWilsonEvolution':
        raise SystemExit(runt3_general_wilson_evolution_main())
    elif check == 'RunT3GeneralWilsonPolynomialBatch':
        raise SystemExit(runt3_general_wilson_polynomial_batch_main())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

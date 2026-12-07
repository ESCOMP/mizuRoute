"""Build and stage a reference simulation from a local Git tag."""
from calendar import monthrange
from datetime import date, datetime
import json
import os
from pathlib import Path
import re
import shlex
import subprocess
import sys

from control_compatibility import render_control
from workflow import (ROOT, checksum, env_setting, execute, prepare, read, resolve_account,
                      runs_directory, token, toolchain_profile, write)

def checked(command, **kwargs):
    result = subprocess.run(command, text=True, check=False, **kwargs)
    if result.returncode:
        detail = (result.stderr or '').strip()
        raise ValueError(f'{shlex.join(command)} exited {result.returncode}'
                         + (f': {detail}' if detail else ''))
    return result


def generate(args):
    if args.source is None:
        args.source = env_setting('SOURCE')
    if not args.source:
        raise ValueError('Set SOURCE in mizuRoute.env to the mizuRoute Git checkout or pass --source.')
    build_mode = args.build_mode or 'fast'
    args.candidate = f'baseline-{args.tag}-{args.toolchain}'
    if args.run_id is None:
        setup = args.variant or 'default'
        args.run_id = f'{args.case}_{args.tag}_{args.toolchain}_{args.configuration}_{setup}'
        if build_mode == 'debug':
            args.run_id += '_debug'
    run_dir = runs_directory() / 'baselines' / args.case / args.run_id
    if os.path.lexists(run_dir):
        return reuse_prepared(args, run_dir)

    walltime = args.walltime or '00:30:00'
    if not re.fullmatch(r'\d{1,3}:[0-5]\d:[0-5]\d', walltime):
        raise ValueError('Walltime must use HH:MM:SS.')
    source = Path(args.source).expanduser().resolve(strict=True)
    tag_ref = f'refs/tags/{args.tag}^{{commit}}'
    args.commit = checked(['git', '-C', str(source), 'rev-parse', '--verify', tag_ref],
                          capture_output=True).stdout.strip()
    checked(['git', '-C', str(source), 'cat-file', '-e', f'{args.commit}:route/build/Makefile'],
            capture_output=True)
    pio_tag = checked(['git', '-C', str(source), 'config', '--blob',
                       f'{args.commit}:.gitmodules', '--get', 'submodule.parallelio.fxtag'],
                      capture_output=True).stdout.strip()
    pio = (source / 'libraries/parallelio').resolve(strict=True)
    pio_commit = checked(['git', '-C', str(pio), 'rev-parse', '--verify',
                          f'refs/tags/{pio_tag}^{{commit}}'], capture_output=True).stdout.strip()
    args.baseline = args.executable = None
    try:
        run = prepare(args, job_action='baseline-job', walltime=walltime,
                      require_account=not args.prepare_only, run_dir=run_dir, queue=args.queue or 'develop',
                      release_tag=args.tag, source_repository=source)
    except FileExistsError as error:
        if error.filename != str(run_dir):
            raise
        return reuse_prepared(args, run_dir)
    print(f'Baseline workspace: {run}', flush=True)
    checkout = run / 'source'
    checkout_at(source, args.commit, checkout)
    checkout_at(pio, pio_commit, checkout / 'libraries/parallelio')

    manifest = read(run / 'manifest.json')
    manifest.update(run_type='baseline_candidate', release_tag=args.tag, source_repository=str(source),
                    build_mode=build_mode, parallelio={'source': str(pio), 'tag': pio_tag, 'commit': pio_commit})
    (run / 'README.md').write_text(
        f'# {args.case} baseline candidate\n\n'
        'The release tag, exact commit, and test setup are recorded in `manifest.json`.\n'
        'The PBS script builds the staged source and runs the control in this directory.\n'
        'The PBS job ID is saved in `submission.json`. Check it with `qstat -xf JOB_ID`.\n'
        'After the job finishes, review the `execution` entry in `manifest.json`,\n'
        '`baseline_validation.json`, and the logs.\n'
        'After approving the results, register this directory with `tools/register_baseline`.\n')
    write(run / 'manifest.json', manifest)
    if args.prepare_only:
        return 0
    return submit_baseline(run, manifest['account'])


def reuse_prepared(args, run):
    if args.prepare_only:
        print(f'Warning: baseline run ID already exists at {run}. Skipping.', file=sys.stderr)
        return 0

    started = ('submission.json', 'execution.json', 'baseline_validation.json',
               'logs/job.log', 'logs/build.log')
    if any(os.path.lexists(run / name) for name in started):
        print(f'Warning: baseline already submitted or started at {run}. Skipping.', file=sys.stderr)
        return 0

    manifest_path = run / 'manifest.json'
    job = run / 'job.submit'
    manifest = read(manifest_path) if manifest_path.is_file() else {}
    if 'execution' in manifest:
        print(f'Warning: baseline already submitted or started at {run}. Skipping.', file=sys.stderr)
        return 0
    if manifest.get('run_type') != 'baseline_candidate' or not job.is_file():
        raise ValueError(f'Baseline workspace at {run} is incomplete. Use a new --run-id.')

    source = Path(args.source).expanduser().resolve()
    expected = {'case': args.case, 'release_tag': args.tag, 'toolchain_id': args.toolchain,
                'variant': args.variant, 'configuration': args.configuration,
                'source_repository': str(source)}
    mismatches = [key for key, value in expected.items() if manifest.get(key) != value]
    if args.module and manifest['modules'] != args.module:
        mismatches.append('module')
    if args.build_mode and manifest.get('build_mode', 'fast') != args.build_mode:
        mismatches.append('build mode')
    directives = job.read_text().splitlines()
    if args.queue and f'#PBS -q {args.queue}' not in directives:
        mismatches.append('queue')
    if args.walltime and f'#PBS -l walltime={args.walltime}' not in directives:
        mismatches.append('walltime')
    if mismatches:
        raise ValueError(f'Prepared baseline differs in {", ".join(mismatches)}. Use a new --run-id.')

    with (run / 'settings/run.control').open(encoding='utf-8', newline='') as stream:
        control = stream.read()
    rules = read(ROOT / 'manifests/control_compatibility.json')
    rendered, _ = render_control(control, {}, rules['release_control_additions'],
                                 removals=rules.get('release_control_removals'), release_tag=args.tag,
                                 source=run / 'source', commit=manifest['candidate_commit'])
    if rendered != control:
        raise ValueError('The staged control disagrees with the current release compatibility rules. '
                         'Prepare a new workspace with --run-id.')

    account = args.account or manifest.get('account') or resolve_account(None)
    if not account:
        raise ValueError('Set PBS_ACCOUNT in mizuRoute.env or pass --account before submitting.')
    print(f'Using prepared baseline workspace: {run}', flush=True)
    return submit_baseline(run, account)


def submit_baseline(run, account):
    command = ['qsub', '-A', account, 'job.submit']
    submission_path = run / 'submission.json'
    submission = {'state': 'SUBMITTING', 'command': command}
    try:
        with submission_path.open('x') as stream:
            json.dump(submission, stream)
    except FileExistsError:
        print(f'Warning: baseline already submitted or started at {run}. Skipping.', file=sys.stderr)
        return 0

    try:
        result = subprocess.run(command, cwd=run, text=True, capture_output=True)
    except OSError as error:
        write(submission_path, {**submission, 'state': 'ERROR', 'error': str(error)})
        raise
    job_id = result.stdout.strip() or None
    state = 'SUBMISSION_FAILED' if result.returncode else 'SUBMITTED'
    write(submission_path, {**submission, 'state': state, 'pbs_job_id': job_id,
                            'returncode': result.returncode,
                            'stdout': result.stdout, 'stderr': result.stderr})
    if result.returncode:
        raise ValueError(f'PBS submission failed (qsub exit {result.returncode}). See {submission_path}.')
    print(f'Submitted PBS job {job_id}.' if job_id else f'PBS accepted the job. See {submission_path}.')
    return 0


def checkout_at(source, commit, destination):
    checked(['git', 'clone', '--quiet', '--no-checkout', '--', str(source), str(destination)])
    checked(['git', '-C', str(destination), 'checkout', '--quiet', '--detach', commit])


def build(run, manifest):
    checkout = run / 'source'
    revisions = {checkout: manifest['candidate_commit'],
                 checkout / 'libraries/parallelio': manifest['parallelio']['commit']}
    for directory, revision in revisions.items():
        git = ['git', '-C', str(directory)]
        commit = checked(git + ['rev-parse', 'HEAD'], capture_output=True).stdout.strip()
        dirty = checked(git + ['status', '--porcelain', '--untracked-files=all'],
                        capture_output=True).stdout.strip()
        if commit != revision or dirty:
            raise ValueError(f'Staged source no longer matches its release commit: {directory}')
    roots = {name: os.environ.get(name) for name in ('NETCDF', 'PNETCDF')}
    if not all(roots.values()):
        raise ValueError('Load compatible NetCDF and parallel-netCDF modules.')
    route = checkout / 'route'
    compiler = manifest.get('toolchain')
    if compiler is None:
        # Workspaces staged by the original baseline command used Intel.
        compiler = {**toolchain_profile('intel_cray-mpich'), 'modules': manifest['modules']}
        manifest.update(toolchain_id='intel_cray-mpich', toolchain=compiler)
    wrapper = compiler['mpi_fortran']
    build_mode = manifest.get('build_mode', 'fast')
    command = ['gmake', f'FC={compiler["make_compiler"]}', f'FC_EXE={wrapper}',
               f'F_MASTER={route}/', f'NCDF_PATH={roots["NETCDF"]}',
               f'PNETCDF_PATH={roots["PNETCDF"]}', f'MODE={build_mode}', 'EXE=route_runoff']
    compiler_version = checked([wrapper, '--version'], capture_output=True).stdout.strip()
    mpi_version = checked([compiler['launcher'][0], '--version'],
                          capture_output=True).stdout.strip()
    (route / 'build/lib/piolib').mkdir(parents=True, exist_ok=True)
    log = run / 'logs/build.log'
    with log.open('x') as stream:
        print(shlex.join(command), file=stream, flush=True)
        result = subprocess.run(command, cwd=route / 'build', stdout=stream,
                                stderr=subprocess.STDOUT)
        if result.returncode:
            raise ValueError(f'Build failed (exit {result.returncode}). See {log}.')
    executable = route / 'bin/route_runoff'
    manifest.update(executable=str(executable), executable_sha256=checksum(executable),
                    build_mode=build_mode,
                    build={'command': command, 'modules': os.environ.get('LOADEDMODULES', ''),
                           'compiler_version': compiler_version,
                           'mpi_version': mpi_version, 'netcdf': roots})
    write(run / 'manifest.json', manifest)


def validate_outputs(run, expected):
    errors = []
    hashes = {}
    for name in expected:
        path = run / 'output' / name
        history = '.h.' in name
        coordinate = 'time' if history else 'restart_time'
        result = subprocess.run(['ncdump', '-i', '-v', coordinate, str(path)],
                                text=True, capture_output=True)
        if result.returncode:
            errors.append(f'{name}: {result.stderr.strip()}')
            continue
        header, _, data = result.stdout.partition('\ndata:\n')
        required = ('reachID', 'basinID', 'time_bounds', 'basRunoff', 'instRunoff',
                    'dlayRunoff') if history else ('reachID', 'history_file', 'history_time')
        variables = set(re.findall(r'^\s*\w+\s+(\w+)\s*[(;]', header, flags=re.M))
        missing = set(required) - variables
        if history and not ({'RoutedRunoff', 'DWroutedRunoff'} & variables):
            missing.add('RoutedRunoff or DWroutedRunoff')
        if missing:
            errors.append(f'{name}: missing variables: {", ".join(sorted(missing))}')
        stamp = name.split('.h.' if history else '.r.')[1]
        if history:
            year, month = map(int, stamp[:7].split('-'))
            days = monthrange(year, month)[1]
            if month == 2 and re.search(r'\btime:calendar\s*=\s*"(?:noleap|365_day)"', header):
                days = 28
            dates = [date(year, month, day).isoformat()
                     for day in range(1, days + 1)]
        else:
            dates = [stamp[:10]]
        actual = [datetime.fromisoformat(value) for value in re.findall(
            r'"(\d{4}-\d{2}-\d{2}(?:T\d{2}:\d{2}:\d{2}(?:\.\d+)?)?)"', data)]
        if actual != [datetime.fromisoformat(value) for value in dates]:
            errors.append(f'{name}: expected {len(dates)} timestamp(s) at midnight '
                          f'from {dates[0]} to {dates[-1]}, found {len(actual)} timestamp(s)'
                          + (f' from {actual[0]} to {actual[-1]}' if actual else ''))
        hashes[name] = checksum(path)
    return {'status': 'FAIL' if errors else 'PASS', 'errors': errors, 'output_sha256': hashes}


def baseline_job(args):
    run = Path(args.run).resolve()
    if not os.environ.get('PBS_JOBID'):
        raise ValueError('Run baseline-job inside a PBS allocation.')
    manifest = read(run / 'manifest.json')
    if manifest.get('run_type') != 'baseline_candidate':
        raise ValueError('This workspace is not a baseline candidate.')
    if 'execution' in manifest or (run / 'execution.json').exists():
        raise ValueError('Baseline already executed. Use a new --run-id.')
    build(run, manifest)
    if execute(args):
        return 1
    validation = validate_outputs(run, manifest['expected_outputs'])
    write(run / 'baseline_validation.json', validation)
    for error in validation['errors']:
        print(error, file=sys.stderr)
    return int(validation['status'] != 'PASS')


def add_commands(sub, cases):
    p = sub.add_parser('baseline', help='Build and run a tagged baseline candidate in PBS.')
    p.add_argument('--case', default='GF_conus', choices=cases)
    p.add_argument('--variant-setting', '--variant', dest='variant', type=token,
                   help='Named setup in cases.json. Omit to use the default case settings.')
    p.add_argument('--configuration', type=token, default='derecho_mpi-32', metavar='NAME',
                   help='MPI ranks and OpenMP threads from manifests/cases.json. '
                        'Default: derecho_mpi-32 (32 ranks, one thread per rank).')
    p.add_argument('--toolchain', type=token, default='intel_cray-mpich',
                   help='Compiler and MPI profile from manifests/toolchains.json.')
    p.add_argument('--build-mode', choices=['fast', 'debug'],
                   help='Makefile build mode. Defaults to fast for new runs.')
    p.add_argument('--source', help='Local mizuRoute Git repository. Defaults to SOURCE in mizuRoute.env.')
    p.add_argument('--tag', required=True, type=token)
    p.add_argument('--run-id', type=token,
                   help='Workspace ID. Defaults to CASE_TAG_TOOLCHAIN_CONFIGURATION_VARIANT, '
                        'with default for an unnamed control setup.')
    p.add_argument('--account', type=token, help='PBS account. Defaults to PBS_ACCOUNT in mizuRoute.env.')
    p.add_argument('--module', action='append', help='Override the selected profile’s module list. Repeat in load order.')
    p.add_argument('--queue', choices=['main', 'develop'],
                   help='PBS queue for the workspace. Defaults to develop for new runs.')
    p.add_argument('--walltime', help='PBS limit as HH:MM:SS. Defaults to 00:30:00 for new runs.')
    p.add_argument('--prepare-only', action='store_true', help='Stage the workspace without submitting.')
    p.set_defaults(func=generate)
    p = sub.add_parser('baseline-job', help='Run the build and simulation inside PBS.')
    p.add_argument('--run', required=True)
    p.set_defaults(func=baseline_job)

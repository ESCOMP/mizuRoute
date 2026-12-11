"""Prepare, run, and compare mizuRoute regression tests."""
import argparse
from calendar import monthrange
from datetime import datetime, timedelta, timezone
import hashlib
import json
import os
from pathlib import Path
import re
from selectors import DefaultSelector, EVENT_READ
import shlex
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

from control_compatibility import CONTROL_KEY, git_output, release_version, render_control

ROOT = Path(__file__).resolve().parent.parent
DIAGNOSTIC_BYTES_PER_STREAM = 4 * 1024
REPORT_HEADER_BYTES = 1024 * 1024
OUTPUT_METADATA_BYTES = 1024 * 1024
MODEL_LOG_TAIL_BYTES = 64 * 1024

def read(path):
    return json.loads(Path(path).read_text())

def write(path, value):
    path = Path(path)
    temporary = path.with_suffix(path.suffix + '.tmp')
    temporary.write_text(json.dumps(value, indent=2) + '\n')
    temporary.replace(path)

def checksum(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(8 * 1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()

def token(value):
    if not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]*', value):
        raise argparse.ArgumentTypeError('Use letters, digits, dots, underscores, or hyphens.')
    return value

def env_setting(name):
    try:
        lines = (ROOT / 'mizuRoute.env').read_text().splitlines()
    except FileNotFoundError:
        return None

    assignment = ''
    for line in lines:
        match = re.match(rf'^\s*(?:export\s+)?{re.escape(name)}\s*=(.*)$', line)
        if match:
            assignment = match[1]
    try:
        values = shlex.split(assignment, comments=True)
        if not values or values == ['']:
            return None
        if len(values) == 1:
            return values[0]
    except ValueError:
        pass
    raise ValueError(f'Set {name} in mizuRoute.env to a single value. Quote it if it contains spaces.')


def resolve_account(explicit):
    if explicit is not None:
        return explicit
    account = env_setting('PBS_ACCOUNT')
    try:
        return token(account) if account is not None else None
    except argparse.ArgumentTypeError as error:
        raise ValueError('Set PBS_ACCOUNT in mizuRoute.env to a valid PBS account key.') from error


def initial_report():
    return {'execution': 'NOT_RUN', 'output_validation': 'NOT_RUN',
            'historical_comparison': 'UNCOMPARED', 'restart_continuation': 'NOT_RUN',
            'overall': 'INCOMPLETE', 'details': [],
            'limitations': ['Restart continuation is not yet implemented.']}

def overall(report):
    checks = [report[k] for k in ('execution', 'output_validation', 'historical_comparison', 'restart_continuation')]
    if 'FAIL' in checks:
        return 'FAIL'
    if any(x in ('NOT_RUN', 'NOT_VALIDATED') for x in checks):
        return 'INCOMPLETE'
    return 'UNCOMPARED' if 'UNCOMPARED' in checks else 'PASS'

def toolchain_profile(name):
    profiles = read(ROOT / 'manifests/toolchains.json')['toolchains']
    if name not in profiles:
        raise ValueError(f'Unknown toolchain {name}. Available: {", ".join(profiles)}.')
    return profiles[name]


def module_setup(modules):
    init = Path(os.environ.get('MODULESHOME', '')) / 'init/bash'
    if not init.is_absolute() or not init.is_file():
        raise ValueError('Initialize Derecho environment modules before preparing a named toolchain.')
    return ['source ' + shlex.quote(str(init)), 'module purge',
            'module load ' + shlex.join(modules)]


def pbs_request(resources, queue, walltime):
    ranks = resources['mpi_tasks']
    threads = resources['openmp_threads']
    ncpus = ranks * threads if queue == 'develop' else 128
    select = f'1:ncpus={ncpus}:mpiprocs={ranks}:ompthreads={threads}'
    if queue == 'develop':
        select += f":mem={resources.get('develop_memory_gb', 55)}gb"
    return {'queue': queue, 'walltime': walltime, 'select': select}


def baseline_mpi_tasks(baseline, catalog):
    if 'mpi_tasks' in baseline:
        return baseline['mpi_tasks']
    path = Path(baseline['output_directory']).parent / 'manifest.json'
    if path.is_file():
        ranks = read(path).get('resources', {}).get('mpi_tasks')
        if ranks is not None:
            return ranks
    name = baseline['configuration']
    canonical = catalog.get('configuration_aliases', {}).get(name, name)
    if canonical not in catalog['configurations']:
        raise ValueError(f'Cannot determine the MPI rank count for baseline configuration {name}.')
    return catalog['configurations'][canonical]['mpi_tasks']


def configured_directory(name):
    value = env_setting(name)
    if value is None:
        return None
    path = Path(value).expanduser()
    return (ROOT / path).resolve()


def runs_directory():
    return configured_directory('RUNS_DIR') or (ROOT / 'runs').resolve()


def test_output_path(run, control, run_root):
    scratch = os.environ.get('SCRATCH')
    if not scratch:
        raise ValueError('Set SCRATCH before preparing a test run.')
    root = Path(scratch).expanduser().resolve(strict=True)
    if not root.is_dir():
        raise ValueError(f'SCRATCH must point to a directory: {root}')
    settings = {key: value.strip() for key, value in CONTROL_KEY.findall(control)}
    for key, default in (('output_dir', ''), ('restart_dir', 'output')):
        if Path(settings.get(key, default)) != Path('output'):
            raise ValueError(f'Set <{key}> to ./output/ for a test run.')
    storage = root / 'mizuRoute_regression'
    destination = storage / run.relative_to(run_root) / 'output'
    if os.path.lexists(destination):
        raise ValueError(f'Scratch output already exists at {destination}. Use a new --run-id.')
    resolved = destination.resolve()
    if not resolved.is_relative_to(storage):
        raise ValueError(f'Test output must stay under {storage}.')
    return resolved


def prepare(args, job_action='execute', walltime='00:10:00', require_account=False,
            run_dir=None, queue='main', release_tag=None, source_repository=None):
    account = resolve_account(args.account)
    if require_account and not account:
        raise ValueError('Set PBS_ACCOUNT in mizuRoute.env or pass --account before submitting.')
    catalog = read(ROOT / 'manifests/cases.json')
    case = catalog['cases'][args.case]
    variant = args.variant
    variants = case.get('variants', {})
    if variant and variant not in variants:
        available = ', '.join(variants) or '(none)'
        raise ValueError(f'Unknown variant setting {variant!r} for {args.case}. Available: {available}.')
    overrides = dict(case.get('control_overrides', {}))
    if variant:
        overrides.update(variants[variant].get('control_overrides', {}))
        case = {**case, **variants[variant]}
    baseline = None
    if args.baseline:
        if not release_tag and source_repository is None:
            raise ValueError('Specify the candidate --release-tag or --source with --commit before comparing with a baseline.')
        baseline = read(ROOT / 'manifests/baselines.json')['baselines'][args.baseline]
        if baseline['status'] != 'approved' or baseline['case'] != args.case:
            raise ValueError('Baseline must be approved and match the selected case.')
        if baseline.get('variant', variant) != variant:
            expected = baseline['variant']
            setup = f'--variant-setting {expected}' if expected else 'the default template (omit --variant-setting)'
            raise ValueError(f'Baseline uses {setup}. Use the same setup to compare.')
    toolchain_id = args.toolchain
    profile = None
    if toolchain_id:
        profile = toolchain_profile(toolchain_id)
    elif baseline and baseline.get('toolchain'):
        toolchain_id, profile = baseline['toolchain_id'], baseline['toolchain']
    if profile is not None and args.module:
        profile = {**profile, 'modules': args.module}
    modules = profile['modules'] if profile is not None else args.module
    module_lines = (module_setup(modules) if profile is not None else
                    ['module load ' + shlex.quote(module) for module in modules])

    aliases = catalog.get('configuration_aliases', {})
    default_configuration = 'derecho_mpi-32' if toolchain_id else 'intel_derecho_mpi-32'
    if baseline:
        reference_configuration = baseline['configuration']
        default_configuration = aliases.get(reference_configuration, reference_configuration)
    configuration = args.configuration or default_configuration
    canonical = aliases.get(configuration, configuration)
    if canonical not in catalog['configurations']:
        raise ValueError(f'Unknown execution configuration: {configuration}')
    config = catalog['configurations'][canonical]
    if baseline:
        baseline['mpi_tasks'] = baseline_mpi_tasks(baseline, catalog)
    launcher = profile['launcher'] if profile is not None else ['mpiexec', '-n']
    config = {**config, 'launcher': [*launcher, str(config['mpi_tasks'])]}
    source = ROOT / 'cases' / args.case
    for relative in case['assets']:
        if not (source / relative).is_file():
            raise ValueError('Required input is missing: ' + relative)
    exe = str(Path(args.executable).expanduser().resolve(strict=True)) if args.executable else None
    if exe and not os.access(exe, os.X_OK):
        raise ValueError('Executable is not executable: ' + exe)
    run_root = runs_directory()
    run = run_dir
    if run is None:
        if args.candidate == 'baselines':
            raise ValueError('Choose another candidate label. runs/baselines is reserved.')
        run = run_root / args.candidate / args.run_id / args.case / configuration
    template = source / case['control_template']
    with template.open(encoding='utf-8', newline='') as stream:
        control = stream.read()
    rules = read(ROOT / 'manifests/control_compatibility.json')
    control, compatibility = render_control(control, overrides, rules['release_control_additions'],
                                            removals=rules.get('release_control_removals'), release_tag=release_tag,
                                            source=source_repository, commit=args.commit)
    scratch_output = test_output_path(run, control, run_root) if job_action == 'execute' else None
    run.mkdir(parents=True, exist_ok=False)
    if scratch_output is None:
        (run / 'output').mkdir()
    else:
        scratch_created = False
        try:
            scratch_output.mkdir(parents=True, exist_ok=False)
            scratch_created = True
            (run / 'output').symlink_to(scratch_output, target_is_directory=True)
        except OSError:
            if scratch_created:
                scratch_output.rmdir()
            run.rmdir()
            raise
    for name in ('settings', 'ancillary_data', 'input', 'logs'):
        (run / name).mkdir()
    fingerprints = {}
    for relative in case['assets']:
        original = source / relative
        target = run / relative
        if original.suffix == '.nc':
            target.symlink_to(original.resolve())
        else:
            shutil.copy2(original.resolve(), target)
        fingerprints[relative] = {'sha256': checksum(target), 'resolved_path': str(target.resolve())}
    (run / 'settings/run.control').write_text(control, encoding='utf-8', newline='')
    pbs = pbs_request(config, queue, walltime)
    manifest = {'schema_version': 1, 'prototype': True, 'case': args.case,
                'candidate_label': args.candidate, 'candidate_commit': args.commit,
                'run_id': args.run_id, 'created_utc': datetime.now(timezone.utc).isoformat(),
                'configuration': configuration, 'variant': variant, 'resources': config,
                'toolchain_id': toolchain_id, 'toolchain': profile,
                'executable': exe, 'executable_sha256': checksum(exe) if exe else None,
                'account': account, 'pbs': pbs, 'modules': modules,
                'baseline_id': args.baseline, 'baseline': baseline,
                'control_sha256': checksum(run / 'settings/run.control'),
                'control_compatibility': compatibility,
                'assets': fingerprints, 'expected_outputs': case['expected_outputs']}
    if scratch_output is not None:
        manifest['output_directory'] = str(scratch_output)
    write(run / 'manifest.json', manifest)
    if job_action == 'execute':
        write(run / 'comparison.json', initial_report())
    script = ['#!/bin/bash', f'#PBS -N {args.case}', f"#PBS -q {pbs['queue']}",
              f"#PBS -l walltime={pbs['walltime']}",
              f"#PBS -l select={pbs['select']}",
              '#PBS -j oe']
    if account:
        script.append('#PBS -A ' + account)
    script += ['set -eo pipefail', 'cd ' + shlex.quote(str(run)),
               'exec > logs/job.log 2>&1', *module_lines,
               'exec ' + shlex.join([sys.executable, str(ROOT / 'tools/run_tests'),
                                     job_action, '--run', str(run)])]
    (run / 'job.submit').write_text('\n'.join(script) + '\n')
    (run / 'job.submit').chmod(0o755)
    (run / 'README.md').write_text(
        f'# Prepared {args.case} run\n\n'
        'Inspect `settings/run.control`, `manifest.json`, and `job.submit`.\n'
        'This workspace contains the continuous run only. No simulation has been launched.\n'
        'If executable/account are unset, prepare a new run with those options.\n'
        'Load the matching compiler/MPI/NetCDF modules, or supply --module when preparing.\n'
        'Submit with `qsub job.submit`. Supply `-A YOUR_ACCOUNT` if the script has no PBS account.\n'
        'After the job finishes, run `tools/compare_outputs --run THIS_DIRECTORY`\n'
        'from the regression root. The prototype cannot award an overall PASS.\n')
    return run

def execute(args):
    run = Path(args.run).resolve()
    manifest_path = run / 'manifest.json'
    manifest = read(manifest_path)
    is_baseline = manifest.get('run_type') == 'baseline_candidate'
    execution_path = run / 'execution.json'
    report_path = run / 'comparison.json'
    if is_baseline and ('execution' in manifest or execution_path.exists()):
        raise ValueError('Baseline already executed. Use a new --run-id.')
    report = None if is_baseline else read(report_path)
    job_id = os.environ.get('PBS_JOBID')
    execution = {'pbs_job_id': job_id}
    try:
        if not is_baseline and execution_path.exists():
            raise ValueError('Run already executed; prepare a fresh run.')
        if not job_id:
            raise ValueError('Execute inside a PBS allocation; submit job.submit.')
        exe = manifest['executable']
        if not exe:
            raise ValueError('No executable selected; prepare a new run with --executable.')
        if checksum(exe) != manifest['executable_sha256']:
            raise ValueError('Executable changed after preparation.')
        if checksum(run / 'settings/run.control') != manifest['control_sha256']:
            raise ValueError('Control changed after preparation; prepare a fresh run.')
        for relative, entry in manifest['assets'].items():
            if checksum(run / relative) != entry['sha256']:
                raise ValueError('Input changed: ' + relative)
        output = run / 'output'
        expected_output = manifest.get('output_directory')
        if expected_output and (not output.is_symlink() or output.resolve() != Path(expected_output)):
            raise ValueError('The output link changed after preparation. Prepare a new test run.')
        if not output.is_dir():
            raise ValueError(f'Output directory is unavailable: {output}')
        if any(output.iterdir()):
            raise ValueError('Output directory is not empty; prepare a fresh run.')
        resources = manifest['resources']
        command = resources['launcher'] + [exe, 'settings/run.control']
        env = dict(os.environ, OMP_NUM_THREADS=str(resources['openmp_threads']))
        execution.update(command=command, state='RUNNING', started_utc=datetime.now(timezone.utc).isoformat(),
                         environment={'OMP_NUM_THREADS': env['OMP_NUM_THREADS']})
        if is_baseline:
            manifest['execution'] = execution
            execution_path, record = manifest_path, manifest
        else:
            execution['toolchain_id'] = manifest.get('toolchain_id')
            execution['environment']['LOADEDMODULES'] = env.get('LOADEDMODULES')
            record = execution
        write(execution_path, record)
        with (run / 'logs/model.log').open('w') as stream:
            result = subprocess.run(command, cwd=run, env=env, stdout=stream, stderr=subprocess.STDOUT)
        execution.update(state='FINISHED', returncode=result.returncode,
                         finished_utc=datetime.now(timezone.utc).isoformat())
        write(execution_path, record)
        if report is not None:
            # The scheduler and model completion are checked after the job finishes.
            report['execution'] = 'NOT_VALIDATED' if result.returncode == 0 else 'FAIL'
            report['details'].append('Model exit code: ' + str(result.returncode))
            report['overall'] = overall(report)
            write(report_path, report)
        return 0 if result.returncode == 0 else 1
    except (OSError, ValueError) as error:
        if is_baseline:
            if job_id:
                execution.update(state='FAILED', error=str(error), finished_utc=datetime.now(timezone.utc).isoformat())
                manifest['execution'] = execution
                write(manifest_path, manifest)
        else:
            report['execution'] = 'FAIL'
            report['details'].append(str(error))
            report['overall'] = overall(report)
            write(report_path, report)
        raise

def capture_diagnostics(command, *, stdout_limit=DIAGNOSTIC_BYTES_PER_STREAM):
    captured = {'stdout': bytearray(), 'stderr': bytearray()}
    truncated = False
    with subprocess.Popen(command, stdout=subprocess.PIPE, stderr=subprocess.PIPE) as process:
        with DefaultSelector() as selector:
            selector.register(process.stdout, EVENT_READ, 'stdout')
            selector.register(process.stderr, EVENT_READ, 'stderr')
            # Drain both streams so the child can exit and report its status even after the cap.
            while selector.get_map():
                for pipe, _ in selector.select():
                    chunk = os.read(pipe.fd, 4096)
                    if not chunk:
                        selector.unregister(pipe.fileobj)
                        continue
                    buffer = captured[pipe.data]
                    limit = stdout_limit if pipe.data == 'stdout' else DIAGNOSTIC_BYTES_PER_STREAM
                    remaining = limit - len(buffer)
                    buffer.extend(chunk[:remaining])
                    truncated |= len(chunk) > remaining
        returncode = process.wait()
    return {'command': command, 'returncode': returncode,
            **{name: data.decode('utf-8', errors='replace') for name, data in captured.items()},
            'diagnostics_truncated': truncated}


def expected_timestamps(name, header):
    history = re.search(r'\.h\.(\d{4})-(\d{2})\.nc$', name)
    if history:
        year, month = map(int, history.groups())
        days = monthrange(year, month)[1]
        if month == 2 and re.search(r'\btime:calendar\s*=\s*"(?:noleap|365_day)"', header):
            days = 28
        return [datetime(year, month, day) for day in range(1, days + 1)]
    restart = re.search(r'\.r\.(\d{4}-\d{2}-\d{2})-(\d{5})\.nc$', name)
    if restart:
        day, second = restart.groups()
        if int(second) < 86400:
            return [datetime.fromisoformat(day) + timedelta(seconds=int(second))]
    raise ValueError('Expected a history filename ending in .h.YYYY-MM.nc or a restart filename ending in '
                     '.r.YYYY-MM-DD-SSSSS.nc with seconds since midnight.')


def validate_outputs(run, expected, *, hash_outputs=False):
    errors = []
    hashes = {}
    if not expected:
        errors.append('No expected outputs were listed in the run manifest.')
    for name in expected:
        path = run / 'output' / name
        if not path.is_file():
            errors.append(f'Missing output: {name}')
            continue
        history = '.h.' in name
        coordinate = 'time' if history else 'restart_time'
        result = capture_diagnostics(['ncdump', '-i', '-v', coordinate, str(path)],
                                     stdout_limit=OUTPUT_METADATA_BYTES)
        if result['returncode']:
            detail = result['stderr'].strip() or f'ncdump exited with status {result["returncode"]}.'
            if result['diagnostics_truncated']:
                detail += ' [diagnostics truncated]'
            errors.append(f'{name}: {detail}')
            continue
        if result['diagnostics_truncated']:
            errors.append(f'{name}: NetCDF header and timestamps exceed the validation output limit.')
            continue

        header, _, data = result['stdout'].partition('\ndata:\n')
        required = ('reachID', 'basinID', 'time_bounds', 'basRunoff', 'instRunoff',
                    'dlayRunoff') if history else ('reachID', 'history_file', 'history_time')
        variables = set(re.findall(r'^\s*\w+\s+(\w+)\s*[(;]', header, flags=re.M))
        missing = set(required) - variables
        if history and not ({'RoutedRunoff', 'DWroutedRunoff'} & variables):
            missing.add('RoutedRunoff or DWroutedRunoff')
        if missing:
            errors.append(f'{name}: missing variables: {", ".join(sorted(missing))}')
        try:
            timestamps = expected_timestamps(name, header)
            actual = [datetime.fromisoformat(value) for value in re.findall(
                r'"(\d{4}-\d{2}-\d{2}(?:T\d{2}(?::\d{2}(?::\d{2}(?:\.\d+)?)?)?)?)"', data)]
        except ValueError as error:
            errors.append(f'{name}: {error}')
            continue
        if actual != timestamps:
            errors.append(f'{name}: expected {len(timestamps)} timestamp(s) '
                          f'from {timestamps[0]} to {timestamps[-1]}, found {len(actual)} timestamp(s)'
                          + (f' from {actual[0]} to {actual[-1]}' if actual else ''))
        if hash_outputs:
            hashes[name] = checksum(path)
    return {'status': 'FAIL' if errors else 'PASS', 'errors': errors, 'output_sha256': hashes}


def compare_file(candidate, reference, entry):
    for flags in ('-dsN', '-m'):
        check = capture_diagnostics(['nccmp', flags, str(candidate), str(reference)])
        returncode = check['returncode']
        check['status'] = {0: 'PASS', 1: 'MISMATCH'}.get(returncode, 'ERROR')
        if returncode == 1:
            check['stopped_at_first_mismatch'] = True
        elif returncode < 0:
            check['error'] = f'Comparator terminated by signal {-returncode}.'
        elif returncode:
            check['error'] = f'Comparator exited with status {returncode}.'
        entry['checks'].append(check)
    entry['status'] = 'PASS' if all(c['status'] == 'PASS' for c in entry['checks']) else 'FAIL'


def compare_history(candidate, reference, entry):
    try:
        from nc_reorder import reorder
    except ImportError as error:
        raise ValueError('Cross-MPI history comparison needs Python with netCDF4 and NumPy.') from error
    with TemporaryDirectory(prefix='.compare-', dir=candidate.parent) as directory:
        aligned = Path(directory) / candidate.name
        changed = reorder(candidate, reference, aligned, {'seg': 'reachID', 'hru': 'basinID'})
        entry['reordered_dimensions'] = changed
        compare_file(aligned if changed else candidate, reference, entry)


def comparison_status(results):
    if not results:
        return 'NOT_RUN'
    statuses = {result['status'] for result in results}
    if 'FAIL' in statuses:
        return 'FAIL'
    return 'NOT_VALIDATED' if 'NOT_VALIDATED' in statuses else 'PASS'


def pbs_completion(job_id, previous):
    if previous.get('job_id') == job_id and previous.get('state') == 'F' and isinstance(previous.get('exit_status'), int):
        return previous
    evidence = {'job_id': job_id}
    if not job_id:
        evidence['reason'] = 'No PBS job ID was recorded.'
        return evidence
    try:
        result = subprocess.run(['qstat', '-xf', job_id], capture_output=True, text=True, timeout=10)
    except FileNotFoundError:
        evidence['reason'] = 'qstat is unavailable.'
        return evidence
    except subprocess.TimeoutExpired:
        evidence['reason'] = 'The PBS job lookup timed out.'
        return evidence
    except OSError as error:
        evidence['reason'] = f'qstat could not be run: {error}'
        return evidence
    if result.returncode:
        detail = result.stderr.strip()[:DIAGNOSTIC_BYTES_PER_STREAM]
        evidence['reason'] = 'PBS job history is unavailable.' + (f' {detail}' if detail else '')
        return evidence
    fields = dict(re.findall(r'(?m)^[ \t]*(job_state|Exit_status)[ \t]*=[ \t]*(\S+)', result.stdout))
    evidence['state'] = fields.get('job_state')
    exit_status = fields.get('Exit_status', '')
    if evidence['state'] == 'F' and re.fullmatch(r'-?\d+', exit_status):
        evidence['exit_status'] = int(exit_status)
        evidence['checked_utc'] = datetime.now(timezone.utc).isoformat()
    elif evidence['state']:
        evidence['reason'] = f'PBS has no terminal exit status for job state {evidence["state"]}.'
    else:
        evidence['reason'] = 'PBS did not return a job state.'
    return evidence


def model_completion(path):
    with path.open('rb') as stream:
        size = stream.seek(0, os.SEEK_END)
        stream.seek(max(0, size - MODEL_LOG_TAIL_BYTES))
        tail = stream.read(MODEL_LOG_TAIL_BYTES).decode('utf-8', errors='replace')
    completed = False
    for line in reversed(tail.splitlines()):
        line = line.strip()
        if line == 'SUCCESSFUL EXECUTION':
            completed = True
        elif completed:
            fields = line.split()
            if len(fields) == 5 and len(fields[0]) == 4 and all(re.fullmatch(r'\d+', field) for field in fields):
                return completed, datetime(*map(int, fields))
    return completed, None


def validate_execution(run, report):
    evidence = {}
    execution_path = run / 'execution.json'

    def outcome(status, reason):
        evidence['reason'] = reason
        return status, evidence

    if not execution_path.is_file():
        if report['execution'] == 'FAIL':
            return outcome('FAIL', 'The runner reported an error before recording model execution.')
        return outcome('NOT_RUN', 'No model execution was recorded.')

    execution = read(execution_path)
    evidence['model_state'] = state = execution.get('state')
    evidence['model_exit_code'] = model_exit_code = execution.get('returncode')
    previous = report.get('execution_validation', {}).get('pbs', {})
    evidence['pbs'] = scheduler = pbs_completion(execution.get('pbs_job_id'), previous)
    pbs_exit_code = scheduler.get('exit_status')
    if model_exit_code is not None and model_exit_code != 0:
        return outcome('FAIL', f'The model exited with code {model_exit_code}.')
    if pbs_exit_code is not None and pbs_exit_code != 0:
        return outcome('FAIL', f'PBS reported exit status {pbs_exit_code} for the simulation job.')
    if state != 'FINISHED' or model_exit_code != 0:
        if report['execution'] == 'FAIL':
            return outcome('FAIL', 'The runner reported an error before recording the model exit code.')
        return outcome('NOT_VALIDATED', 'The runner has not recorded a completed model process.')

    try:
        control = (run / 'settings/run.control').read_text()
        end_time = next((value.strip() for key, value in CONTROL_KEY.findall(control) if key == 'sim_end'), '')
        expected = datetime.fromisoformat(end_time)
    except (OSError, ValueError):
        return outcome('NOT_VALIDATED', 'The configured end time could not be read from settings/run.control.')
    evidence['expected_end'] = expected.isoformat(sep=' ')
    try:
        completed, last_time = model_completion(run / 'logs/model.log')
    except (OSError, ValueError):
        return outcome('NOT_VALIDATED', 'The completion evidence could not be read from logs/model.log.')
    evidence['model_completion_marker'] = completed
    if last_time is not None:
        evidence['last_logged_timestep'] = last_time.isoformat(sep=' ')
    if not completed or last_time is None:
        return outcome('NOT_VALIDATED', 'The model log lacks a completion marker or final timestep.')
    if expected.tzinfo is not None:
        return outcome('NOT_VALIDATED', 'The model log does not record a time zone.')
    if last_time != expected.replace(second=0, microsecond=0):
        return outcome('FAIL', 'The final logged timestep differs from the configured end time.')
    if expected.second or expected.microsecond:
        return outcome('NOT_VALIDATED', 'The model log records timesteps to minute precision.')
    if pbs_exit_code is None:
        return outcome('NOT_VALIDATED', scheduler['reason'])
    return outcome('PASS', 'The model and PBS exited successfully and the final timestep matched the configured end time.')


def read_report_for_comparison(path):
    with path.open('rb') as stream:
        contents = stream.read(REPORT_HEADER_BYTES + 1)
    if len(contents) <= REPORT_HEADER_BYTES:
        return json.loads(contents)
    # Keep execution evidence when the file diagnostics are too large to read.
    header, separator, _ = contents.partition(b'\n  "file_comparisons":')
    if not separator:
        header, separator, _ = contents.partition(b'\n  "comparator_version":')
    if not separator:
        raise ValueError(f'Could not read the header of the oversized comparison report: {path}')
    return json.loads(header.rstrip().removesuffix(b',') + b'\n}')


def compare(args):
    run = Path(args.run).resolve()
    manifest = read(run / 'manifest.json')
    if manifest.get('run_type') == 'baseline_candidate':
        raise ValueError('Use compare_outputs with a test run. See README.md for comparing two baselines.')
    report = read_report_for_comparison(run / 'comparison.json')
    report['execution'], report['execution_validation'] = validate_execution(run, report)
    if not shutil.which('nccmp') or not shutil.which('ncdump'):
        raise ValueError('nccmp and ncdump must be available in PATH.')
    version = capture_diagnostics(['nccmp', '-V'])
    report['comparator_version'] = (version['stdout'] or version['stderr']).strip()
    validation = validate_outputs(run, manifest['expected_outputs'])
    report['output_validation'] = validation['status']
    report['output_errors'] = validation['errors']
    baseline = manifest['baseline']
    results = []
    candidate_ranks = manifest.get('resources', {}).get('mpi_tasks')
    reference_ranks = None
    obsolete_limitations = {'Time coverage and expected variables are not yet validated.',
                            'Cross-MPI reach alignment is not yet implemented.'}
    report['limitations'] = [item for item in report.get('limitations', []) if item not in obsolete_limitations]
    if baseline:
        reference_ranks = baseline.get('mpi_tasks')
        if reference_ranks is None:
            reference_ranks = baseline_mpi_tasks(baseline, read(ROOT / 'manifests/cases.json'))
        if candidate_ranks is None:
            raise ValueError('Cannot determine the test run MPI rank count from manifest.json.')
        cross_mpi = candidate_ranks != reference_ranks
        mapping = baseline['files']
        reference_hashes = baseline.get('output_sha256')
        for name in manifest['expected_outputs']:
            candidate = run / 'output' / name
            reference_name = mapping.get(name)
            reference = Path(baseline['output_directory']) / (reference_name or '__MISSING__')
            entry = {'candidate': name, 'reference': str(reference), 'checks': []}
            if not reference_name or not candidate.is_file() or not reference.is_file():
                entry['status'] = 'FAIL'
                entry['error'] = 'Missing candidate, reference, or explicit filename mapping.'
            elif reference_hashes is not None and checksum(reference) != reference_hashes.get(reference_name):
                entry['status'] = 'FAIL'
                entry['error'] = 'Reference output differs from the file approved at registration.'
            elif cross_mpi and '.r.' in name:
                entry['status'] = 'NOT_VALIDATED'
                entry['reason'] = 'Cross-MPI restart alignment is not yet supported.'
            else:
                try:
                    if cross_mpi:
                        compare_history(candidate, reference, entry)
                    else:
                        compare_file(candidate, reference, entry)
                except (OSError, RuntimeError, ValueError) as error:
                    entry['status'] = 'FAIL'
                    entry['error'] = str(error)
            results.append(entry)
        report['historical_comparison'] = comparison_status(results) if results else 'FAIL'
    else:
        report['historical_comparison'] = 'UNCOMPARED'
    report['mpi_tasks'] = {'candidate': candidate_ranks, 'baseline': reference_ranks}
    report['history_comparison'] = comparison_status([entry for entry in results if '.r.' not in entry['candidate']])
    report['restart_comparison'] = comparison_status([entry for entry in results if '.r.' in entry['candidate']])
    report['toolchains'] = {
        'candidate': {'id': manifest.get('toolchain_id'), 'profile': manifest.get('toolchain')},
        'baseline': {'id': baseline.get('toolchain_id'), 'profile': baseline.get('toolchain')}
        if baseline else None,
    }
    report['file_comparisons'] = results
    report['overall'] = overall(report)
    write(run / 'comparison.json', report)
    print(json.dumps({k: report[k] for k in ('execution', 'output_validation', 'historical_comparison',
                                           'history_comparison', 'restart_comparison', 'restart_continuation', 'overall')}, indent=2))
    return 1 if report['overall'] == 'FAIL' else 0

def prepare_main(args):
    source_path = args.source
    if source_path is None and args.commit:
        source_path = env_setting('SOURCE')
    source = Path(source_path).expanduser().resolve(strict=True) if source_path else None
    if source is not None:
        if not args.commit and not args.release_tag:
            raise ValueError('Supply --commit or --release-tag to select the candidate source with --source.')
        tag_commit = None
        if args.release_tag:
            tag_commit = git_output(source, 'rev-parse', '--verify',
                                    f'refs/tags/{args.release_tag}^{{commit}}').strip()
        if args.commit:
            args.commit = git_output(source, 'rev-parse', '--verify', '--end-of-options',
                                     f'{args.commit}^{{commit}}').strip()
            if tag_commit and tag_commit != args.commit:
                raise ValueError('--release-tag and --commit point to different source revisions.')
        else:
            args.commit = tag_commit
        if not args.release_tag:
            tags = git_output(source, 'tag', '--points-at', args.commit).splitlines()
            releases = [tag for tag in tags if release_version(tag)]
            args.release_tag = max(releases, key=release_version, default=None)
    print(prepare(args, release_tag=args.release_tag, source_repository=source))

def run_main():
    from baseline import add_commands
    parser = argparse.ArgumentParser(description='Prepare or launch a mizuRoute test or baseline run.')
    sub = parser.add_subparsers(dest='action', required=True)
    cases = read(ROOT / 'manifests/cases.json')['cases']
    p = sub.add_parser('prepare')
    p.add_argument('--case', default='GF_conus', choices=cases)
    p.add_argument('--configuration', type=token, metavar='NAME',
                   help='MPI ranks and OpenMP threads from manifests/cases.json. '
                        'Uses the approved baseline configuration when --baseline is specified.')
    p.add_argument('--candidate', required=True, type=token, help='Code label; not a verified Git identity.')
    p.add_argument('--commit', help='Candidate Git commit.')
    p.add_argument('--release-tag', type=token, help='Release of the candidate executable, e.g. v3.1.0.')
    p.add_argument('--source', help='Local mizuRoute Git repository for control validation. '
                   'With --commit, defaults to SOURCE in mizuRoute.env.')
    p.add_argument('--run-id', default=datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S%fZ'), type=token)
    p.add_argument('--executable')
    p.add_argument('--account', type=token, help='PBS account. Defaults to PBS_ACCOUNT in mizuRoute.env.')
    p.add_argument('--toolchain', type=token,
                   help='Named runtime profile. Defaults to the selected baseline profile when recorded.')
    p.add_argument('--module', action='append', default=[],
                   help='Override the module list. Repeat in load order.')
    p.add_argument('--baseline', type=token)
    p.add_argument('--variant-setting', '--variant', dest='variant', type=token,
                   help='Named setup in cases.json. Omit to use the default case settings.')
    p.set_defaults(func=prepare_main)
    p = sub.add_parser('execute')
    p.add_argument('--run', required=True)
    p.set_defaults(func=execute)
    add_commands(sub, cases)
    args = parser.parse_args()
    return args.func(args) or 0

def compare_main():
    parser = argparse.ArgumentParser(description='Compare expected outputs; incomplete checks cannot yield overall PASS.')
    parser.add_argument('--run', required=True)
    return compare(parser.parse_args())

def entry(function):
    try:
        sys.exit(function())
    except (OSError, ValueError, KeyError) as error:
        print('ERROR: ' + str(error), file=sys.stderr)
        sys.exit(2)

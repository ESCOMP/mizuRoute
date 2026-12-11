"""Render control settings for the selected mizuRoute source or release."""
from decimal import Decimal, InvalidOperation
import re
import subprocess


CONTROL_KEY = re.compile(r'^[ \t]*<([^<>\r\n]+)>[ \t]*([^!\r\n]*)', re.M)


def git_output(source, *args):
    result = subprocess.run(['git', '-C', str(source), *args], text=True, capture_output=True)
    if result.returncode:
        raise ValueError(f'Cannot read mizuRoute source at {source}: {result.stderr.strip()}')
    return result.stdout


def release_version(tag):
    match = re.fullmatch(r'v(\d+)\.(\d+)\.(\d+)', tag or '')
    return tuple(map(int, match.groups())) if match else None


def same_value(left, right):
    try:
        return Decimal(str(left).lower().replace('d', 'e')) == Decimal(str(right).lower().replace('d', 'e'))
    except InvalidOperation:
        return str(left).strip() == str(right).strip()


def omit_key(control, key):
    return re.sub(rf'(?m)^[ \t]*<{re.escape(key)}>[^\r\n]*(?:\r?\n|$)', '', control)


def render_control(control, overrides, rules, *, removals=None, release_tag=None, source=None, commit=None):
    known_keys = None
    if source is not None:
        reader = git_output(source, 'show', f'{commit}:route/build/src/read_control.f90')
        cases = re.findall(r'^[ \t]*case[ \t]*\(([^)]*)\)', reader, re.I | re.M)
        known_keys = {key for group in cases
                      for key in re.findall(r"""['"]<([^<>\r\n]+)>['"]""", group)}
        if not known_keys:
            raise ValueError(f'No control keys found in the mizuRoute reader at {commit}.')
    version = release_version(release_tag)
    if release_tag and version is None and known_keys is None:
        raise ValueError('Use a release tag such as v3.1.0, or supply the matching --source.')

    overrides = dict(overrides)
    changes = []
    omitted = set()
    target = release_tag or commit
    for key, rule in (removals or {}).items():
        removed_in = rule.get('removed_in')
        removed = release_version(removed_in)
        if removed is None:
            raise ValueError(f'Invalid removed_in tag for <{key}> in control_compatibility.json.')
        introduced = release_version(rules.get(key, {}).get('introduced_in'))
        if introduced is not None and removed <= introduced:
            raise ValueError(f'<{key}> must be removed after it was introduced.')
        if version is not None:
            applies = version >= removed
        else:
            applies = known_keys is not None and key not in known_keys
        if not applies:
            continue
        if known_keys is not None and key in known_keys:
            raise ValueError(f'<{key}> is still accepted by {target}, but its rule says it was removed in {removed_in}.')
        if key in overrides:
            raise ValueError(f'{target} does not accept <{key}>. Remove its override for this run.')
        control = omit_key(control, key)
        omitted.add(key)
        change = {'key': key, 'removed_in': removed_in,
                  'action': 'removed' if version is not None else 'omitted_unsupported'}
        if 'reason' in rule:
            change['reason'] = rule['reason']
        changes.append(change)

    newline = '\r\n' if '\r\n' in control else '\n'
    for key, rule in rules.items():
        if key in omitted:
            continue
        introduced = release_version(rule['introduced_in'])
        if introduced is None:
            raise ValueError(f'Invalid introduced_in tag for <{key}> in control_compatibility.json.')
        legacy = rule['legacy_value']
        pattern = rf'(?m)^([ \t]*<{re.escape(key)}>[ \t]*)([^!\r\n]*)'
        matches = list(re.finditer(pattern, control))
        if len(matches) > 1:
            raise ValueError(f'Control contains more than one <{key}>.')
        current = matches[0][2].strip() if matches else None
        if version is None and known_keys is None:
            if key in overrides:
                raise ValueError(f'Specify --release-tag or --source with --commit to set <{key}>.')
            continue
        requested = overrides.pop(key, current if current is not None else legacy)
        supported = key in known_keys if known_keys is not None else version >= introduced
        if supported:
            if matches and not same_value(current, requested):
                start, end = matches[0].span()
                control = control[:start] + f'{matches[0][1]}{requested}  ' + control[end:]
            elif not matches:
                if not control.endswith(('\n', '\r')):
                    control += newline
                control += f'<{key}>  {requested}  ! release compatibility setting{newline}'
            action = 'explicit'
        else:
            if version is None or version >= introduced:
                raise ValueError(f'<{key}> is absent from the control reader for {target}. '
                                 'Review the compatibility rule before running.')
            if not same_value(requested, legacy):
                raise ValueError(f'{target} has a fixed <{key}> value of {legacy} '
                                 f'and cannot represent {requested}.')
            if matches:
                control = omit_key(control, key)
            action = 'implicit_legacy'
        changes.append({'key': key, 'introduced_in': rule['introduced_in'],
                        'action': action, 'value': requested if supported else legacy})

    for key, value in overrides.items():
        pattern = rf'(?m)^([ \t]*<{re.escape(key)}>[ \t]+)[^!\r\n]+'
        control, matches = re.subn(pattern, lambda match: f'{match[1]}{value}  ', control)
        if matches != 1:
            raise ValueError(f'Expected one <{key}> in the control template.')

    if known_keys is not None:
        unknown = sorted({match[1] for match in CONTROL_KEY.finditer(control)} - known_keys)
        if unknown:
            keys = ', '.join(f'<{key}>' for key in unknown)
            raise ValueError(f'Unsupported control keys for {release_tag or commit}: {keys}.')
    return control, {
        'release_tag': release_tag,
        'checked_against': 'source' if known_keys is not None else ('release_tag' if version else 'none'),
        'settings': changes,
    }

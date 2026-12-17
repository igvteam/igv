#!/usr/bin/env python3
"""
Smoke test of the IGV desktop application.  See README.md.  Requires Python 3 and a Java 21 JDK, no other packages.
"""
import argparse
import html
import json
import os
import re
import shutil
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from urllib.parse import quote

SMOKE_DIR = os.path.dirname(os.path.abspath(__file__))
IGV_DIR = os.path.dirname(os.path.dirname(SMOKE_DIR))
SESSION_DIRS = ['test/sessions', 'test/data']

# Preferences for every run.  The command port is disabled so a running IGV is not disturbed.  Connections to the UCSC
# host time out immediately, so its backup host (on AWS) is used and results do not depend on the state of the former.
PREFERENCES = ['PORT_ENABLED=false', 'IGV.Bounds=0,0,1400,900', 'UCSC_CONNECT_TIMEOUT=1']
LEGACY_LAYOUT = 'IGV.legacy.panel.layout=true'

# Messages logged at the error level in normal operation
IGNORED_LOG = re.compile(r'flatlaf|Null chromosome: $|Error parsing line: chr\tstart')


def main():
    parser = argparse.ArgumentParser(description='Smoke test of the IGV desktop application')
    parser.add_argument('--out', default=os.path.join(IGV_DIR, 'build', 'smoke'), help='output directory, default build/smoke')
    parser.add_argument('--data', default=os.path.join(os.path.dirname(IGV_DIR), 'igv-data', 'data', 'test'),
                        help='igv-data test directory, default ../igv-data/data/test')
    parser.add_argument('--baseline', help='git tag or commit to compare with, e.g. v3.0.0-beta.9')
    parser.add_argument('--only', choices=['sessions', 'scenarios', 'probe'], action='append', help='run this check only, can be repeated')
    parser.add_argument('--filter', default='', help='run only sessions and scenarios with a path matching this regular expression')
    parser.add_argument('--jobs', type=int, default=4, help='number of IGV instances to run at once, default 4')
    parser.add_argument('--timeout', type=int, default=600, help='seconds allowed for each IGV run, default 600')
    args = parser.parse_args()
    args.out = os.path.abspath(args.out)
    args.data = os.path.abspath(args.data)
    checks = args.only or ['sessions', 'scenarios', 'probe']

    if sys.platform == 'darwin':
        subprocess.Popen(['caffeinate', '-i', '-w', str(os.getpid())])  # No idle sleep until this process exits

    files_before = git_untracked(args)
    lib = build(IGV_DIR)
    baseline_lib = build(export(args.baseline, args.out)) if args.baseline else None

    results = []
    with ThreadPoolExecutor(args.jobs) as pool:
        futures = []
        sessions, skipped = find_sessions(args)
        if 'sessions' in checks:
            futures += [pool.submit(run_session, args, s, lib, baseline_lib) for s in sessions]
        if 'scenarios' in checks:
            futures += [pool.submit(run_scenario, args, *s, lib, baseline_lib) for s in find_scenarios(args)]
        if 'probe' in checks:
            classes = compile_probe(args, lib)
            futures += [pool.submit(run_probe, args, s, lib, classes) for s in sessions]
        for future in futures:
            result = future.result()
            results.append(result)
            print(f"{'FAIL' if result['failures'] else 'ok':5}{result['check']:10}{result['name']}", flush=True)
            for failure in result['failures']:
                print('          ' + failure)

    compare_images(results)
    report = write_report(args, results, skipped)
    failed = sum(1 for r in results if r['failures'])
    print(f'\n{len(results)} runs, {failed} failed, {len(skipped)} sessions skipped\nReport: {report}')
    for path in sorted(git_untracked(args) - files_before):
        print(f'Note: new file created during the run: {path}')
    sys.exit(1 if failed else 0)


# ---------------------------------------------------------------- setup

def build(source_dir):
    print(f'Building {source_dir}', flush=True)
    gradlew = 'gradlew.bat' if os.name == 'nt' else './gradlew'
    subprocess.run([os.path.join(source_dir, gradlew), '-q', '--console=plain', 'createDist'], cwd=source_dir, check=True)
    return os.path.join(source_dir, 'build', 'IGV-dist', 'lib')


def export(ref, out):
    """Export a version of the source to a directory of its own, the checkout is not touched"""
    commit = subprocess.run(['git', 'rev-parse', '--short', ref + '^{commit}'], cwd=IGV_DIR, check=True,
                            capture_output=True, text=True).stdout.strip()
    target = os.path.join(out, 'source', commit)
    if not os.path.exists(target):
        os.makedirs(target)
        archive = os.path.join(out, 'source', commit + '.tar')
        subprocess.run(['git', 'archive', '-o', archive, commit], cwd=IGV_DIR, check=True)
        shutil.unpack_archive(archive, target)
        os.remove(archive)
    return target


def compile_probe(args, lib):
    classes = os.path.join(args.out, 'classes')
    os.makedirs(classes, exist_ok=True)
    subprocess.run(['javac', '-d', classes, '-cp', os.path.join(lib, '*'), os.path.join(SMOKE_DIR, 'SmokeProbe.java')], check=True)
    return classes


def git_untracked(args):
    """Some files are indexed when loaded, and the index is written next to the file"""
    files = set()
    for directory in (IGV_DIR, args.data):
        r = subprocess.run(['git', 'ls-files', '--others', '--exclude-standard', '--full-name'], cwd=directory,
                           capture_output=True, text=True) if os.path.isdir(directory) else None
        if r and r.returncode == 0:
            files.update(os.path.join(directory, f) for f in r.stdout.splitlines())
    return files


def find_sessions(args):
    """Return the sessions to run, and those which cannot be run with the reason"""
    sessions, skipped = [], []
    for directory in [os.path.join(IGV_DIR, d) for d in SESSION_DIRS] + [args.data]:
        for parent, _, files in os.walk(directory):
            if os.sep + 'out' in parent:
                continue  # Output of the unit tests
            for path in (os.path.join(parent, f) for f in sorted(files) if f.endswith(('.xml', '.json'))):
                with open(path, errors='replace') as f:
                    text = f.read()
                if not is_session(path, text) or not re.search(args.filter, path):
                    continue
                missing = [p for p in re.findall(r'(?:path|url|"url"|"file")\s*[=:]\s*"(/[^"]+)"', text)
                           if not os.path.exists(p) and not p.endswith('session.xml')]
                if missing:
                    skipped.append((path, 'missing file ' + missing[0]))
                elif 'gs://' in text:
                    skipped.append((path, 'requires a Google sign in'))
                else:
                    sessions.append(path)
    return sorted(sessions), skipped


def is_session(path, text):
    if path.endswith('.xml'):
        return '<Session' in text or '<Global' in text
    return '"tracks"' in text and ('"reference"' in text or '"genome"' in text) and 'session' in path


def find_scenarios(args):
    scenarios = []
    for name in sorted(os.listdir(os.path.join(SMOKE_DIR, 'scenarios'))):
        path = os.path.join(SMOKE_DIR, 'scenarios', name)
        if re.search(args.filter, path):
            with open(path) as f:
                text = f.read()
            scenarios.append((name[:-4], text, []))
            if '# layouts: both' in text:
                scenarios.append((name[:-4] + '_2x_layout', text, [LEGACY_LAYOUT]))
    return scenarios


# ---------------------------------------------------------------- running IGV

def run_igv(args, directory, *run_args, **options):
    """Run IGV and return a list of failures.  A stalled download is not unusual, so try again if it times out"""
    failures = run_igv_once(args, directory, *run_args, **options)
    if failures and failures[0].startswith('timed out'):
        failures = run_igv_once(args, directory, *run_args, **options)
    return failures


def run_igv_once(args, directory, lib, script=None, preferences=(), probe=None):
    """Run IGV in its own process, with its own igv directory"""
    shutil.rmtree(directory, ignore_errors=True)
    igv_directory = os.path.join(directory, 'igv')
    os.makedirs(igv_directory)
    preference_file = os.path.join(directory, 'prefs.properties')
    write(preference_file, '\n'.join(PREFERENCES + list(preferences)) + '\n')
    classpath = os.path.join(lib, '*')
    main_class = ['org.igv.ui.Main']
    if probe:
        classes, session = probe
        classpath = classes + os.pathsep + classpath
        main_class = ['SmokeProbe', os.path.join(directory, 'loaded.png')]
        script = f'load "{session}"\nsnapshot loaded.png'
    command = ['java', '-Xmx4g', '@' + os.path.join(os.path.dirname(lib), 'igv.args'),
               '-Dapple.awt.UIElement=true',  # No Dock icon, and does not take the focus, on macOS
               '-cp', classpath] + main_class + ['--igvDirectory', igv_directory, '-o', preference_file]
    if script:
        script_file = os.path.join(directory, 'script.txt')
        write(script_file, f'snapshotDirectory {directory}\n{script.strip()}\n' + ('' if probe else 'exit\n'))
        command += ['-b', script_file]
    with open(os.path.join(directory, 'console.txt'), 'w') as console:
        process = subprocess.Popen(command, stdout=console, stderr=subprocess.STDOUT, cwd=directory)
        try:
            code = process.wait(args.timeout)
        except subprocess.TimeoutExpired:
            with open(directory + '_threads.txt', 'w') as threads:
                subprocess.run(['jstack', str(process.pid)], stdout=threads, stderr=subprocess.STDOUT)
            process.kill()
            process.wait()
            return [f'timed out after {args.timeout} seconds, see {directory}_threads.txt']
    return [f'exit code {code}'] if code else []


def run_session(args, session, lib, baseline_lib):
    """Load a session, save it, then load the saved copy.  The two should have the same tracks in the same order"""
    directory = os.path.join(args.out, 'sessions', name_of(session, args))
    before, after = os.path.join(directory, 'before.json'), os.path.join(directory, 'after.json')
    failures = run_igv(args, directory, lib, f'load "{session}"\nsnapshot before.png\nsaveSession {before}\nnew\n'
                                             f'load {before}\nsnapshot after.png\nsaveSession {after}')
    failures += missing_files(directory, ['before.png', 'before.json', 'after.png', 'after.json'])
    failures += batch_errors(directory)
    images = [('loaded', 'before.png'), ('saved and restored', 'after.png')]
    if not failures:
        failures += compare_sessions(before, after)
    result = new_result('sessions', name_of(session, args), directory, failures, images)
    if baseline_lib:
        baseline = os.path.join(args.out, 'baseline', 'sessions', name_of(session, args))
        run_igv(args, baseline, baseline_lib, f'load "{session}"\nsnapshot before.png')
        result['baseline'] = baseline
    return result


def run_scenario(args, name, text, preferences, lib, baseline_lib):
    directory = os.path.join(args.out, 'scenarios', name)

    def run(directory, lib):
        def expand(s):
            return s.replace('${IGV}', IGV_DIR).replace('${DATA}', args.data).replace('${OUT}', inputs)
        inputs = directory + '_files'
        shutil.rmtree(inputs, ignore_errors=True)
        os.makedirs(inputs)
        for path in re.findall(r'^# copy: (.*)$', text, re.M):
            shutil.copy(expand(path), inputs)
        return run_igv(args, directory, lib, expand(text), preferences)

    snapshots = re.findall(r'^snapshot (\S+)', text, re.M)
    failures = run(directory, lib) + missing_files(directory, snapshots)
    if '# expect-errors' not in text:
        failures += batch_errors(directory)
    result = new_result('scenarios', name, directory, failures, [(s[:-4], s) for s in snapshots])
    if baseline_lib:
        result['baseline'] = os.path.join(args.out, 'baseline', 'scenarios', name)
        run(result['baseline'], baseline_lib)
    return result


def run_probe(args, session, lib, classes):
    directory = os.path.join(args.out, 'probe', name_of(session, args))
    failures = run_igv(args, directory, lib, probe=(classes, session))
    lines = console_lines(directory)
    failures += [line[len('PROBE-FAIL '):] for line in lines if line.startswith('PROBE-FAIL')]
    if not failures and not any(line.startswith('PROBE-DONE') for line in lines):
        failures.append('did not complete')
    return new_result('probe', name_of(session, args), directory, failures, [])


# ---------------------------------------------------------------- checking results

def new_result(check, name, directory, failures, images):
    return {'check': check, 'name': name, 'directory': directory, 'failures': failures, 'images': images,
            'baseline': None, 'differences': {}, 'log': logged_errors(directory)}


def missing_files(directory, names):
    return [f'{n} was not written' for n in names if not os.path.exists(os.path.join(directory, n))]


def console_lines(directory):
    with open(os.path.join(directory, 'console.txt'), errors='replace') as f:
        return f.read().splitlines()


def batch_errors(directory):
    """Commands with a result other than OK"""
    return [line.split('[BatchRunner]', 1)[1].strip() for line in console_lines(directory)
            if '[BatchRunner]' in line and ' => ' in line]


def logged_errors(directory):
    """Distinct errors in the log.  Many are from remote servers, these are reported but are not failures"""
    errors = [re.sub(r'\[[^]]*\d\d:\d\d\] ', '', line) for line in console_lines(directory)
              if line.startswith('SEVERE') and not IGNORED_LOG.search(line)]
    return list(dict.fromkeys(errors))


def compare_sessions(before, after):
    tracks = [session_tracks(f) for f in (before, after)]
    if sorted(tracks[0]) != sorted(tracks[1]):
        lost = [t for t in tracks[0] if t not in tracks[1]]
        added = [t for t in tracks[1] if t not in tracks[0]]
        return [f'tracks differ after save and restore, lost: {lost} added: {added}']
    if tracks[0] != tracks[1]:
        return [f'track order differs after save and restore: {tracks[0]} became {tracks[1]}'[:500]]
    return []


def session_tracks(path):
    """The names of the tracks of a saved session, in display order.  Genome annotations are saved with the reference"""
    with open(path) as f:
        session = json.load(f)
    reference = session.get('reference')
    tracks = session.get('tracks', []) + (reference.get('tracks', []) if isinstance(reference, dict) else [])
    visible = [t for t in tracks if not t.get('hidden')]
    return [t.get('name') or t.get('type') or '' for t in sorted(visible, key=lambda t: t.get('order', 0))]


def compare_images(results):
    pairs = []
    for r in results:
        for _, image in r['images']:
            current = os.path.join(r['directory'], image)
            if r['baseline']:
                pairs.append((r, image, current, os.path.join(r['baseline'], image)))
        if r['check'] == 'sessions':
            pairs.append((r, 'after.png', os.path.join(r['directory'], 'before.png'), os.path.join(r['directory'], 'after.png')))
    pairs = [p for p in pairs if os.path.exists(p[2]) and os.path.exists(p[3])]
    if pairs:
        output = subprocess.run(['java', os.path.join(SMOKE_DIR, 'ImageDiff.java')], check=True, capture_output=True, text=True,
                                input=''.join(f'{a}\t{b}\n' for _, _, a, b in pairs)).stdout
        for (r, image, _, _), percent in zip(pairs, output.split()):
            r['differences'][image] = float(percent)


# ---------------------------------------------------------------- report

def write_report(args, results, skipped):
    path = os.path.join(args.out, 'report.html')

    def image(file):
        if not os.path.exists(file):
            return '<td>none</td>'
        url = quote(os.path.relpath(file, args.out).replace(os.sep, '/'))
        return f'<td><a href="{url}"><img loading="lazy" src="{url}"></a></td>'

    def largest_difference(r):
        return max(r['differences'].values(), default=0)

    rows = []
    for r in sorted(results, key=lambda r: (not r['failures'], -largest_difference(r))):
        if not r['failures'] and not r['images']:
            continue
        rows.append(f"<h3 class={'fail' if r['failures'] else 'ok'}>{r['check']}: {html.escape(r['name'])}</h3>")
        rows += [f'<p class=fail>{html.escape(f)}</p>' for f in r['failures']]
        if r['log']:
            rows.append(f"<details><summary>{len(r['log'])} logged errors</summary><pre>{html.escape(chr(10).join(r['log']))}</pre></details>")
        rows.append('<table>')
        for label, name in r['images']:
            difference = f"<br>{r['differences'][name]}% different" if name in r['differences'] else ''
            rows.append(f"<tr><td>{html.escape(label)}{difference}</td>{image(os.path.join(r['directory'], name))}"
                        + (image(os.path.join(r['baseline'], name)) if r['baseline'] and name != 'after.png' else '') + '</tr>')
        rows.append('</table>')
    failed = sum(1 for r in results if r['failures'])
    skipped_rows = ''.join(f'<li>{html.escape(p)}: {html.escape(reason)}</li>' for p, reason in skipped)
    write(path, f"""<!DOCTYPE html><html><head><meta charset="utf-8"><title>IGV smoke test</title><style>
body {{ font-family: sans-serif; margin: 20px }} img {{ width: 600px; max-height: 450px; object-fit: cover; object-position: top; border: 1px solid #ccc }}
td {{ vertical-align: top; padding: 4px }} .fail {{ color: #b00020 }} pre {{ white-space: pre-wrap }}
</style></head><body><h1>IGV smoke test</h1>
<p>{time.strftime('%Y-%m-%d %H:%M')}. {len(results)} runs, {failed} failed. Baseline: {html.escape(args.baseline or 'none')}.</p>
<p>Failures are first, then the remaining runs by the size of the largest difference between images. With a baseline it is
the column on the right. Alignments are downsampled at random, so deep alignment tracks differ between any two runs.</p>
<details><summary>{len(skipped)} sessions skipped</summary><ul>{skipped_rows}</ul></details>
{chr(10).join(rows)}</body></html>""")
    return path


def name_of(path, args):
    for prefix, root in (('igv-data', args.data), ('igv', IGV_DIR)):
        if path.startswith(root + os.sep):
            path = prefix + os.sep + path[len(root) + 1:]
            break
    return re.sub(r'[^\w.-]+', '_', path)


def write(path, text):
    with open(path, 'w') as f:
        f.write(text)


if __name__ == '__main__':
    main()

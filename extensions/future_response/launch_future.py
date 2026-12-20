import argparse, datetime, hashlib, json, os, pathlib, re, shutil, subprocess, sys, time
sys.stdout.reconfigure(encoding='utf-8', errors='replace')
p = argparse.ArgumentParser(description='Run a named analysis.')
p.add_argument('run_id')
p.add_argument('--mode', choices=['modules', 'smoke', 'full', 'timing', 'figure', 'warnings', 'conditions'], default='full')
p.add_argument('--source-run', default='response_updates', help='Completed full run for timing/figure/warnings/conditions')
p.add_argument('--matlab', default=os.environ.get('MATLAB_EXECUTABLE') or shutil.which('matlab'), help='Executable; defaults to MATLAB_EXECUTABLE or PATH')
p.add_argument('--evidence-root', type=pathlib.Path, help='Parent for fresh evidence directories; default: this extension/evidence')
a = p.parse_args()
for value in (a.run_id, a.source_run):
    if not re.fullmatch('[A-Za-z0-9][A-Za-z0-9_-]*', value):
        p.error('Run identifiers must use letters, digits, underscore or hyphen')
if not a.matlab:
    p.error('Specify --matlab PATH, set MATLAB_EXECUTABLE, or put MATLAB on PATH')
matlab = pathlib.Path(a.matlab).expanduser().resolve()
if not matlab.is_file():
    p.error(f'MATLAB executable not found: {matlab}')
ext = pathlib.Path(__file__).resolve().parent
if (ext / 'results' / a.run_id).exists():
    p.error('The result run already exists; choose a fresh run identifier')
derived = a.mode in ('timing', 'figure', 'warnings', 'conditions')
if derived and (not (ext / 'results' / a.source_run / 'summary.json').is_file()):
    p.error('The source full-run summary is missing')
evidence = (a.evidence_root.resolve() if a.evidence_root else ext / 'evidence') / a.run_id
evidence.mkdir(parents=True, exist_ok=False)
runtime = evidence / 'runtime'
runtime.mkdir()
prefs = runtime / 'prefs'
prefs.mkdir()
tmp = runtime / 'tmp'
tmp.mkdir()
env = os.environ.copy()
env.update(TEMP=str(tmp), TMP=str(tmp), MATLAB_PREFDIR=str(prefs))
entry = {'timing': 'future_response_timing', 'figure': 'future_response_figure', 'warnings': 'future_warning_recheck', 'conditions': 'future_reference_conditions'}.get(a.mode, 'run_future_response')
call = f"{entry}('{a.run_id}','{a.source_run}')" if derived else f"{entry}('{a.run_id}','{a.mode}')"
batch = f"addpath('{ext.as_posix().replace(chr(39), chr(39) * 2)}'); {call};"
cmd = [str(matlab)] + (['-wait'] if os.name == 'nt' else []) + ['-nosplash', '-nodesktop', '-batch', batch]
sha = lambda path: hashlib.sha256(path.read_bytes()).hexdigest()
sources = [dict(path=f.name, sha256=sha(f)) for f in sorted(ext.iterdir()) if f.is_file() and f.suffix in ('.m', '.py', '.json', '.md')]
pre = dict(timestamp=datetime.datetime.now().astimezone().isoformat(), command=cmd, cwd=str(ext), mode=a.mode, source_run=a.source_run if derived else None, protocol_sha256=sha(ext / 'PROTOCOL.md'), config_sha256=sha(ext / 'config.json'), runtime=str(runtime), source_manifest=sources)
(evidence / 'pre_execution.json').write_text(json.dumps(pre, indent=2), encoding='utf-8')
t = time.perf_counter()
with (evidence / 'matlab_console.log').open('w', encoding='utf-8') as log:
    proc = subprocess.run(cmd, cwd=ext, env=env, stdout=log, stderr=subprocess.STDOUT, creationflags=subprocess.CREATE_NO_WINDOW if os.name == 'nt' else 0)
result = dict(returncode=proc.returncode, elapsed_seconds=time.perf_counter() - t, completed=datetime.datetime.now().astimezone().isoformat())
(evidence / 'execution.json').write_text(json.dumps(result, indent=2), encoding='utf-8')
print(json.dumps(result))
print((evidence / 'matlab_console.log').read_text(encoding='utf-8', errors='replace')[-12000:])
raise SystemExit(proc.returncode)

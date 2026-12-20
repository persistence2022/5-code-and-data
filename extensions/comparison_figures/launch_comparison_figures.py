import argparse, datetime, hashlib, json, os, pathlib, re, shutil, subprocess, sys, time
sys.stdout.reconfigure(encoding='utf-8', errors='replace')
p = argparse.ArgumentParser(description='Run a named analysis.')
p.add_argument('run_id')
p.add_argument('--matlab', default=os.environ.get('MATLAB_EXECUTABLE') or shutil.which('matlab'), help='Executable; defaults to MATLAB_EXECUTABLE or PATH')
p.add_argument('--evidence-root', type=pathlib.Path, help='Parent for launch evidence; default: this extension/evidence')
a = p.parse_args()
if not re.fullmatch('[A-Za-z0-9][A-Za-z0-9_-]*', a.run_id):
    p.error('Run identifiers must use letters, digits, underscore or hyphen')
if not a.matlab:
    p.error('Specify --matlab PATH, set MATLAB_EXECUTABLE, or put MATLAB on PATH')
matlab = pathlib.Path(a.matlab).expanduser().resolve()
if not matlab.is_file():
    p.error(f'MATLAB executable not found: {matlab}')
ext = pathlib.Path(__file__).resolve().parent
if (ext / 'results' / a.run_id).exists():
    p.error('Choose a fresh figure run identifier')
ev = (a.evidence_root.resolve() if a.evidence_root else ext / 'evidence') / a.run_id
ev.mkdir(parents=True, exist_ok=False)
tmp = ev / 'tmp'
tmp.mkdir()
prefs = ev / 'prefs'
prefs.mkdir()
env = os.environ.copy()
env.update(TEMP=str(tmp), TMP=str(tmp), MATLAB_PREFDIR=str(prefs))
batch = f"addpath('{ext.as_posix().replace(chr(39), chr(39) * 2)}'); run_comparison_figures('{a.run_id}');"
cmd = [str(matlab)] + (['-wait'] if os.name == 'nt' else []) + ['-nosplash', '-nodesktop', '-batch', batch]
sha = lambda path: hashlib.sha256(path.read_bytes()).hexdigest()
source_manifest = [dict(path=f.name, sha256=sha(f)) for f in sorted(ext.iterdir()) if f.is_file()]
(ev / 'command.json').write_text(json.dumps(dict(command=cmd, started=datetime.datetime.now().astimezone().isoformat(), source_manifest=source_manifest), indent=2), encoding='utf-8')
t = time.perf_counter()
with (ev / 'execution.log').open('w', encoding='utf-8') as f:
    r = subprocess.run(cmd, cwd=ext, env=env, stdout=f, stderr=subprocess.STDOUT, creationflags=subprocess.CREATE_NO_WINDOW if os.name == 'nt' else 0)
rec = dict(returncode=r.returncode, seconds=time.perf_counter() - t)
(ev / 'execution.json').write_text(json.dumps(rec, indent=2), encoding='utf-8')
print(rec)
print((ev / 'execution.log').read_text(encoding='utf-8', errors='replace')[-10000:])
raise SystemExit(r.returncode)

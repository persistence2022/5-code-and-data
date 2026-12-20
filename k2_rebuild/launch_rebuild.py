from pathlib import Path
import argparse, datetime, json, os, subprocess, hashlib, sys
S = Path(__file__).resolve().parent
p = argparse.ArgumentParser()
p.add_argument('run_id')
p.add_argument('--matlab', default='matlab')
a = p.parse_args()
assert a.run_id.replace('_', '').replace('-', '').isalnum()
result = S / 'results' / a.run_id
work = S / 'work' / a.run_id
ev = S / 'evidence' / a.run_id
assert not result.exists() and (not work.exists()) and (not ev.exists()), 'Choose a fresh run identifier.'
manifest = json.loads((S / 'input_manifest.json').read_text(encoding='utf-8'))
sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
for r in manifest['inputs']:
    assert sha(S / r['path']) == r['sha256'], r
code = S / 'code/run_k2_rebuild.m'
before = sha(code)
for d in [result.parent, work, ev]:
    d.mkdir(parents=True, exist_ok=True)
env = os.environ.copy()
for key, sub in [('TEMP', 'temp'), ('TMP', 'temp'), ('MATLAB_PREFDIR', 'prefs')]:
    path = work / sub
    path.mkdir(exist_ok=True)
    env[key] = str(path)
quote = lambda s: str(s).replace("'", "''")
argv = [a.matlab, '-batch', f"addpath('{quote(S / 'code')}','-begin');run_k2_rebuild('{a.run_id}');"]
rec = dict(start=datetime.datetime.now().astimezone().isoformat(), argv=argv, cwd=str(work), environment_overrides={k: env[k] for k in ['TEMP', 'TMP', 'MATLAB_PREFDIR']}, code_sha256=before, scope='Actual MATLAB construction if returncode=0 and summary.passed; elapsed times are not controlled performance measurements.')
(ev / 'preflight.json').write_text(json.dumps(rec, ensure_ascii=False, indent=2), encoding='utf-8')
with (ev / 'execution.log').open('xb') as f:
    r = subprocess.run(argv, cwd=work, env=env, stdout=f, stderr=subprocess.STDOUT)
rec.update(end=datetime.datetime.now().astimezone().isoformat(), returncode=r.returncode, code_unchanged=sha(code) == before, inputs_unchanged=all((sha(S / x['path']) == x['sha256'] for x in manifest['inputs'])))
(ev / 'execution.json').write_text(json.dumps(rec, ensure_ascii=False, indent=2), encoding='utf-8')
print(json.dumps(rec, ensure_ascii=False, indent=2))
sys.exit(r.returncode)

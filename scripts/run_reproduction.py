from pathlib import Path
import argparse, os, subprocess, json, datetime, shutil, hashlib
P = Path(__file__).resolve().parents[1]
p = argparse.ArgumentParser()
p.add_argument('mode', choices=['modules', 'smoke', 'formal', 'external', 'joint', 'interpretation', 'threshold', 'mechanism'])
p.add_argument('run_id')
p.add_argument('--reference', default='preload_analysis')
p.add_argument('--matlab', default=os.environ.get('MATLAB_EXE') or shutil.which('matlab'))
a = p.parse_args()
assert a.matlab and Path(a.matlab).is_file(), 'Supply --matlab with the installed MATLAB executable, or set MATLAB_EXE.'
assert all((x.replace('_', '').replace('-', '').isalnum() for x in [a.run_id, a.reference]))
out = P / 'results' / a.run_id
assert not out.exists(), 'Use a fresh run identifier; existing results remain unchanged.'
w = P / 'work' / a.run_id
assert not w.exists()
w.mkdir(parents=True)
env = os.environ.copy()
for key, name in [('TEMP', 'temp'), ('TMP', 'temp'), ('MATLAB_PREFDIR', 'preferences')]:
    q = w / name
    q.mkdir(exist_ok=True)
    env[key] = str(q)
(P / 'evidence').mkdir(exist_ok=True)
log = P / 'evidence' / f'{a.run_id}_portable.log'
record = P / 'evidence' / f'{a.run_id}_portable.json'
assert not log.exists() and (not record.exists())
quote = lambda x: str(x).replace("'", "''")
cmd = [a.matlab, '-batch', f"addpath('{quote(P / 'code')}');run_all('{a.mode}','{a.run_id}','{a.reference}');"]
before = datetime.datetime.now().astimezone().isoformat()
with log.open('xb') as f:
    r = subprocess.run(cmd, cwd=w, env=env, stdout=f, stderr=subprocess.STDOUT)
record.write_text(json.dumps(dict(start=before, end=datetime.datetime.now().astimezone().isoformat(), argv=cmd, returncode=r.returncode, environment_overrides={k: env[k] for k in ['TEMP', 'TMP', 'MATLAB_PREFDIR']}, launcher_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(), scope='Actual entry invocation; inspect result summary for scientific acceptance'), indent=2), encoding='utf-8')
raise SystemExit(r.returncode)

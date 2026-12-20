from pathlib import Path
import argparse, shutil, os, subprocess, json, datetime, sys
S = Path(__file__).resolve().parents[1]
p = argparse.ArgumentParser()
p.add_argument('mode', choices=['modules', 'smoke', 'formal', 'external', 'joint', 'interpretation', 'threshold', 'mechanism', 'figures'])
p.add_argument('run_id')
p.add_argument('--reference', default='preload_analysis')
p.add_argument('--matlab', default=os.environ.get('MATLAB_EXE') or shutil.which('matlab'))
a = p.parse_args()
assert a.reference.replace('_', '').replace('-', '').isalnum()
assert a.run_id.replace('_', '').replace('-', '').isalnum()
assert a.matlab, 'Set MATLAB_EXE or pass --matlab.'
(S / 'evidence').mkdir(exist_ok=True)
w = S / 'work'
w.mkdir(exist_ok=True)
env = os.environ.copy()
for key, name in [('TEMP', 'temp'), ('TMP', 'temp'), ('MATLAB_PREFDIR', 'matlab_preferences')]:
    d = w / name
    d.mkdir(exist_ok=True)
    env[key] = str(d)
log = S / 'evidence' / f'{a.run_id}_execution.log'
rec = S / 'evidence' / f'{a.run_id}_execution.json'
assert not log.exists() and (not rec.exists()), 'Preserve prior run logs; choose a new run_id.'
q = lambda s: str(s).replace("'", "''")
cmd = [a.matlab, '-batch', f"addpath('{q(S / 'code')}');run_all('{a.mode}','{a.run_id}','{a.reference}');"]
start = datetime.datetime.now().astimezone().isoformat()
with log.open('xb') as f:
    r = subprocess.run(cmd, cwd=w, env=env, stdout=f, stderr=subprocess.STDOUT)
v = dict(start=start, end=datetime.datetime.now().astimezone().isoformat(), argv=cmd, cwd=str(w), environment_overrides={k: env[k] for k in ['TEMP', 'TMP', 'MATLAB_PREFDIR']}, returncode=r.returncode)
rec.write_text(json.dumps(v, ensure_ascii=False, indent=2), encoding='utf-8')
print(json.dumps(v, ensure_ascii=False))
sys.exit(r.returncode)

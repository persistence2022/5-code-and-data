from pathlib import Path
import argparse, shutil, datetime, json, os, subprocess, sys
S = Path(__file__).resolve().parents[1]
p = argparse.ArgumentParser()
p.add_argument('mode', choices=['threshold', 'mechanism'])
p.add_argument('run_id')
p.add_argument('--formal', default='preload_analysis')
p.add_argument('--smoke', action='store_true')
p.add_argument('--matlab', default=os.environ.get('MATLAB_EXE') or shutil.which('matlab'))
a = p.parse_args()
assert all((x.replace('_', '').replace('-', '').isalnum() for x in [a.run_id, a.formal]))
assert a.matlab, 'Set MATLAB_EXE or pass --matlab.'
(S / 'evidence').mkdir(exist_ok=True)
env = os.environ.copy()
w = S / 'work' / a.run_id
w.mkdir(parents=True, exist_ok=True)
for key, folder in [('TEMP', 'temp'), ('TMP', 'temp'), ('MATLAB_PREFDIR', 'preferences')]:
    d = w / folder
    d.mkdir(exist_ok=True)
    env[key] = str(d)
log = S / 'evidence' / f'{a.run_id}_execution.log'
record = S / 'evidence' / f'{a.run_id}_execution.json'
assert not log.exists() and (not record.exists())
quote = lambda s: str(s).replace("'", "''")
entry = f"run_all('{a.mode}','{a.run_id}','{a.formal}');"
if a.smoke:
    entry = f"run_response_mechanism('{a.run_id}','smoke');" if a.mode == 'mechanism' else f"run_threshold_analysis('{a.formal}','{a.run_id}','smoke');"
cmd = [a.matlab, '-batch', f"addpath('{quote(S / 'code')}');{entry}"]
start = datetime.datetime.now().astimezone().isoformat()
with log.open('xb') as f:
    r = subprocess.run(cmd, cwd=w, env=env, stdout=f, stderr=subprocess.STDOUT)
record.write_text(json.dumps(dict(start=start, end=datetime.datetime.now().astimezone().isoformat(), argv=cmd, cwd=str(w), environment_overrides={k: env[k] for k in ['TEMP', 'TMP', 'MATLAB_PREFDIR']}, returncode=r.returncode, scope='Actual MATLAB R2024b execution'), ensure_ascii=False, indent=2), encoding='utf-8')
print(record.read_text(encoding='utf-8'))
sys.exit(r.returncode)

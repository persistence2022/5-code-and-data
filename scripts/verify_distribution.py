from pathlib import Path
import hashlib
import csv
import sys

root=Path(__file__).resolve().parents[1]
def check():
    seen=set()
    missing=[]
    checked=0
    total=0
    with (root/'file_digests.csv').open('r', encoding='utf-8-sig', newline='') as f:
        for row in csv.DictReader(f):
            name=row['file']
            path=(root/name).resolve()
            if not path.is_relative_to(root) or name in seen or path==root/'file_digests.csv':
                raise ValueError(name)
            seen.add(name)
            if not path.is_file() or path.stat().st_size!=int(row['bytes']):
                missing.append(name)
                continue
            with path.open('rb') as h:
                if hashlib.file_digest(h,'sha256').hexdigest()!=row['sha256']:
                    missing.append(name)
                    continue
            checked+=1
            total+=int(row['bytes'])
    if missing or checked==0:
        print(*missing,sep='\n',file=sys.stderr)
        raise SystemExit('Missing or inconsistent files.')
    print(f'Checked {checked} files ({total} bytes).')
if __name__=='__main__':
    check()

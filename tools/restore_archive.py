"""Recover omitted historical data from a local Git object database, without overwrites."""
import argparse
import csv
import hashlib
import os
from pathlib import Path
import subprocess

ROOT = Path(__file__).resolve().parents[1]
REV = '423ed2f4ebb3bfde2d7c0efff262f9afeacbc198'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--repo', type=Path, required=True)
    parser.add_argument('--prefix', required=True, help='One file or directory from the audit, using / separators')
    parser.add_argument('--apply', action='store_true', help='Default is a preview')
    args = parser.parse_args()
    prefix = args.prefix.rstrip('/')
    if not prefix or '..' in prefix.split('/') or prefix.startswith('/'):
        parser.error('Supply a relative file or folder')
    with (ROOT/'audit/main.csv').open(encoding='utf8',newline='') as stream:
        rows = [r for r in csv.DictReader(stream) if r['action']=='ARCHIVE'
                and (r['path']==prefix or r['path'].startswith(prefix+'/'))]
    if not rows:
        parser.error('No archived data matched')
    git = ['git','-C',str(args.repo)]
    env = dict(os.environ, GIT_NO_LAZY_FETCH='1', GIT_NO_REPLACE_OBJECTS='1')
    tree = subprocess.check_output(git+['ls-tree','-r','-z',REV],env=env)
    blobs = {}
    for entry in tree.split(b'\0'):
        if entry:
            header, name = entry.split(b'\t',1)
            mode, kind, oid = header.decode().split()
            if kind=='blob' and mode=='100644':
                blobs[name.decode('utf8')] = oid
    todo = []
    for r in rows:
        name = r['path']
        dst = ROOT/name
        if blobs.get(name)!=r['git_blob'] or not dst.resolve().is_relative_to(ROOT) or dst.resolve()!=dst:
            raise ValueError('Unexpected target or Git object: '+name)
        if dst.exists():
            data = dst.read_bytes()
            if hashlib.sha1(b'blob '+str(len(data)).encode()+b'\0'+data).hexdigest()!=blobs[name]:
                raise FileExistsError('Local file differs: '+name)
            continue
        todo.append((dst,blobs[name]))
    print(len(todo),'files to restore under',prefix)
    if not args.apply or not todo:
        return
    with subprocess.Popen(git+['cat-file','--batch'],stdin=subprocess.PIPE,stdout=subprocess.PIPE,env=env) as proc:
        try:
            for dst, oid in todo:
                proc.stdin.write(oid.encode()+b'\n')
                proc.stdin.flush()
                got, kind, size = proc.stdout.readline().split()
                if got.decode()!=oid or kind!=b'blob':
                    raise ValueError('Unexpected Git response')
                data = proc.stdout.read(int(size))
                if proc.stdout.read(1)!=b'\n' or hashlib.sha1(b'blob '+size+b'\0'+data).hexdigest()!=oid:
                    raise ValueError('Git blob mismatch')
                dst.parent.mkdir(parents=True,exist_ok=True)
                with dst.open('xb') as f:
                    f.write(data)
        finally:
            proc.stdin.close()
    if proc.returncode:
        raise RuntimeError('Git read failed')


if __name__=='__main__':
    main()

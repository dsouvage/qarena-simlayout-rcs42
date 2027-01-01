"""Check unmodified files, and optionally all public ZIP downloads, against the manifest."""
from pathlib import Path
from hashlib import sha256
from zipfile import ZipFile
import json,sys

base=Path(__file__).resolve().parent
m=json.loads((base/'manifest.json').read_text(encoding='utf-8'))
def require(ok,reason):
    if not ok:raise SystemExit(reason)
def digest(x):return {'bytes':len(x),'sha256':sha256(x).hexdigest()}
def main():
    files=m['files']
    for n,d in files.items():
        p=base/'proof'/n
        require(p.is_file() and not p.is_symlink() and digest(p.read_bytes())==d,'Missing or changed file '+n)
    if len(sys.argv)>1:
        provided={p.name:p for p in map(Path,sys.argv[1:])}
        require(len(sys.argv)-1==len(provided)==len(m['archives']),'Provide every original ZIP exactly once.')
        actual={}
        for item in m['archives']:
            key=item['url'].split('/')[-1]
            require(key in provided and digest(provided[key].read_bytes())==item['digest'],'Wrong or missing ZIP '+key)
            with ZipFile(provided[key])as z:
                for entry in z.infolist():
                    if entry.is_dir():continue
                    require(entry.filename not in actual,'Repeated filename in ZIP set')
                    actual[entry.filename]=digest(z.read(entry))
        require(actual==files,'Archived files differ from manifest')
        print('All ZIP files match the public downloads.')
    print('Checked',len(files),'files. See the replay instructions for the mathematical tests.')
if __name__=='__main__':main()

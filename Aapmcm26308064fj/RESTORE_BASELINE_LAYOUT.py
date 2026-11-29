"""Restore identical snapshot paths from packaged sources after adding data ZIP."""
from pathlib import Path
import json,hashlib,shutil
H=Path(__file__).resolve().parent
V=H/'APMCM_Q3_Revision_20261129'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
    info=json.loads((V/'baseline/BASELINE.json').read_text(encoding='utf8'));copied=0;missing=[]
    for r in info['source_files']:
        src=(H/r['file']).resolve();dst=(V/r['snapshot']).resolve()
        assert src.is_relative_to(H.resolve()) and dst.is_relative_to(V.resolve())
        if not src.is_file():missing.append(r['file']);continue
        assert sha(src)==r['sha256'],r['file']
        if dst.exists():assert sha(dst)==r['sha256'];continue
        dst.parent.mkdir(exist_ok=True,parents=True);shutil.copy2(src,dst);copied+=1
    print(json.dumps(dict(snapshot_files_restored=copied,missing_inputs=missing,data_supplement_needed=bool(missing)),indent=2))
if __name__=='__main__':main()

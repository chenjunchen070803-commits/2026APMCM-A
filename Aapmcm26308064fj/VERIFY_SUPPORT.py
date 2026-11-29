"""Read-only archive checks. No model, training script or simulation is executed."""
from pathlib import Path
import ast,csv,json,hashlib,tokenize,re,collections
H=Path(__file__).resolve().parent
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for block in iter(lambda:f.read(4*1024*1024),b''):h.update(block)
    return h.hexdigest()
def readcsv(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def main():
    manifest=readcsv(H/'FILE_MANIFEST.csv');bad=[]
    for r in manifest:
        p=H/r['file']
        if not p.is_file() or sha(p)!=r['sha256']:bad.append(r['file'])
    assert not bad,('File hash mismatch',bad)
    syntax=[];py=list(H.rglob('*.py'))
    for p in py:
        try:
            with tokenize.open(p) as f:ast.parse(f.read(),filename=str(p))
        except Exception as e:syntax.append(dict(file=p.relative_to(H).as_posix(),error=str(e)))
    assert not syntax,syntax
    entries=['APMCM_A/scripts/stage6_q1_features.py','APMCM_Q1_Overall_Official/supplement/replayed_cv_20261128/run_cv.py','APMCM_Q2_Official/python/run_q2.py','APMCM_Q2_Official/python/predict_q2_npz.py','APMCM_Q3_Official/code/04_water_and_change.py','APMCM_Q3_Revision_20261129/scripts/model_study.py','APMCM_Q4_Official/python/assess_flood.py','APMCM_Q5_Official/python/controller.py','APMCM_Q5_Official/python/run_rescue.py']
    assert all((H/p).is_file() for p in entries)
    required_models=['rf22.joblib','normalized_unet.pt','area_unet.pt']
    assert all((H/'APMCM_Q2_Official/models'/p).is_file() for p in required_models)
    A=json.loads((H/'APMCM_Q3_Revision_20261129/baseline/BASELINE.json').read_text(encoding='utf8'))['area_km2']
    assert abs(A['pre']-A['persistent']-A['retreat'])<1e-10
    assert abs(A['post']-A['persistent']-A['new_raw_central'])<1e-10
    assert abs(A['new_raw_central']-A['core']-A['unresolved'])<1e-10
    assert abs(A['post']-A['pre']+.636)<1e-10
    S={r['policy']:r for r in readcsv(H/'APMCM_Q5_Official/results/policy_summary.csv')}
    fixed=float(S['Fixed']['weighted_backlog_mean']);det=float(S['Det-Fair']['weighted_backlog_mean'])
    improvement=(fixed-det)/fixed*100
    assert abs(improvement-11.46)<.01
    runs=readcsv(H/'APMCM_Q5_Official/results/policy_runs.csv')
    counts=collections.Counter(r['policy'] for r in runs if r['scenario']=='random')
    assert counts['Fixed']==24 and counts['Det-Fair']==24
    secret=[]
    patterns=[re.compile(rb'sk-[A-Za-z0-9_-]{24,}'),re.compile(rb'-----BEGIN (?:RSA |EC |OPENSSH )?PRIVATE KEY-----')]
    for p in H.rglob('*'):
        if p.is_file() and p.suffix.lower() in {'.py','.m','.ps1','.json','.txt','.md','.yaml','.yml'} and p.stat().st_size<2*1024*1024:
            b=p.read_bytes()
            if any(x.search(b) for x in patterns):secret.append(p.relative_to(H).as_posix())
    assert not secret,('Potential secret markers',secret)
    result=dict(passed=True,files_hash_checked=len(manifest),python_sources_syntax_checked=len(py),matlab_sources=len(list(H.rglob('*.m'))),five_question_entrypoints_present=True,frozen_models_present=True,
                q3_area_identities_pass=True,q5_paired_random_cases=24,q5_weighted_backlog_reduction_percent=improvement,secret_marker_scan_pass=True,
                scope='Archive integrity, Python syntax and selected saved-result identities only. No retraining, fresh target-label accuracy or independent human review is claimed.')
    print(json.dumps(result,indent=2))
if __name__=='__main__':main()

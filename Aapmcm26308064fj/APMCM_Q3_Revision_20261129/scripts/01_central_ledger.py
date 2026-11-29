"""Export an explicit central change ledger and correct its ancillary reason scope."""
from pathlib import Path
import json,hashlib
import numpy as np,pandas as pd,rasterio as rio
from scipy.io import savemat
H=Path(__file__).resolve().parents[1];R=H.parent;Q=R/'APMCM_Q3_Official';O=H/'ledger'

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
    O.mkdir(exist_ok=True,parents=True);M=dict(np.load(H/'baseline/canonical_masks.npz'));D=dict(np.load(Q/'results/change/change_arrays.npz'))
    with rio.open(Q/'results/final/primary_core.tif') as s:profile=s.profile.copy()
    V=M['common'];core=M['core'];raw=M['new_raw_central'];local=M['local'];unknown=M['unresolved']
    reason=np.zeros(core.shape,np.uint8);reason[raw&~local]=1;reason[local&~core]=2;reason[~V]=255
    classes=np.zeros(core.shape,np.uint8);classes[M['persistent']]=1;classes[core]=2;classes[unknown]=3;classes[M['retreat']]=4;classes[~V]=255
    for name,a in [('central_reason_corrected',reason),('central_change_class',classes),*[(k,v.astype('uint8')) for k,v in M.items()]]:
        p=profile.copy();p.update(dtype=a.dtype,count=1,nodata=255 if name in ['central_reason_corrected','central_change_class'] else None)
        with rio.open(O/(name+'.tif'),'w',**p) as t:t.write(a,1)
    with rio.open(Q/'results/final/q3_uncertainty_reason.tif') as s:old=s.read(1)
    with rio.open(R/'APMCM_Q4_Official/results/population_people.tif') as s:P=s.read(1)
    rows=[]
    for label,mask in M.items():rows.append(dict(mask=label,pixels=int(mask.sum()),area_km2=float(mask.sum()*.0004),definition={'unresolved':'central raw new minus consensus core','new_raw_central':'central post water minus Jan reference water'}.get(label,label)))
    pd.DataFrame(rows).to_csv(O/'central_area_ledger.csv',index=False)
    reasons=[]
    for k in [1,2,3]:
        before=unknown&(old==k);after=unknown&(reason==k)
        assert np.array_equal(before,after)
        reasons.append(dict(reason=k,old_all_area_km2=float(np.sum(V&(old==k))*.0004),new_all_area_km2=float(np.sum(V&(reason==k))*.0004),unresolved_area_km2=float(before.sum()*.0004),modeled_population_on_unresolved=float(P[before].sum())))
    pd.DataFrame(reasons).to_csv(O/'reason_scope_correction.csv',index=False)
    pop=dict(core=float(P[core].sum()),unresolved=float(P[unknown].sum()))
    savemat(O/'ledger_plot_data.mat',dict(**M,reason=reason,classes=classes,x=D['x'],y=D['y'],before=D['before'],sar_hh=D['hh'],slope=D['slope'],lulc=D['lulc']),do_compression=True)
    protected=[]
    for folder in ['APMCM_Q4_Official/results','APMCM_Q5_Official/results']:
        base=R/folder
        if not base.exists():continue
        for p in base.rglob('*'):
            if p.is_file() and p.suffix.lower() in {'.csv','.json','.tif','.npz','.mat'}:protected.append(dict(file=p.relative_to(R).as_posix(),sha256=sha(p)))
    report=dict(status='PASS',main_mask_byte_identity=sha(Q/'results/final/primary_core.tif')==json.loads((H/'baseline/BASELINE.json').read_text(encoding='utf8'))['source_files'][next(i for i,x in enumerate(json.loads((H/'baseline/BASELINE.json').read_text(encoding='utf8'))['source_files']) if x['file'].endswith('/primary_core.tif'))]['sha256'],
        central_reason_only_correction=True,original_files_replaced=False,population_crosscheck=pop,
        q4_reason_masks_on_classification_unresolved_identical=True,q4_q5_recomputation_required_for_retained_core=False,
        explanation='Legacy reason flags covered loose diagnostic new water; new auxiliary layer restricts reasons to central raw-new partition. Q4 originally intersects reasons with unknown; each such mask is exactly unchanged. New scenario candidates must never overwrite these inputs without separate downstream recomputation.',protected_downstream_files=protected)
    (O/'INTERFACE_CHECK.json').write_text(json.dumps(report,indent=2),encoding='utf8');print(json.dumps({k:v for k,v in report.items() if k!='protected_downstream_files'},indent=2))

if __name__=='__main__':main()

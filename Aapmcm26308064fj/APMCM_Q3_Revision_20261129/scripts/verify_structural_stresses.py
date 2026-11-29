"""Verify the DN-coupled and four full-chain shift scenario ledgers."""
from pathlib import Path
import hashlib,json
import numpy as np
import pandas as pd
import rasterio as rio
from scipy.ndimage import label,shift,distance_transform_edt

ROOT=Path(__file__).resolve().parents[1];PROJECT=ROOT.parent;OUT=ROOT/"model_study";Q3=PROJECT/"APMCM_Q3_Official"
sha=lambda p:hashlib.sha256(Path(p).read_bytes()).hexdigest()
checks=[]


def check(name,condition,detail=None):
    checks.append(dict(name=name,passed=bool(condition),detail=detail));assert condition,name


def small(a):
    labels,_=label(a,np.ones((3,3)));count=np.bincount(labels.ravel());keep=count>=5;keep[0]=False
    return keep[labels]


def main():
    base=json.loads((ROOT/"baseline/BASELINE.json").read_text())
    snapshots=[]
    for entry in base["source_files"]:
        path=ROOT/entry["snapshot"]
        snapshots.append(sha(path)==entry["sha256"])
    check("all baseline snapshots unchanged",all(snapshots),len(snapshots))
    canonical=dict(np.load(ROOT/"baseline/canonical_masks.npz",allow_pickle=False))
    D=dict(np.load(Q3/"results/change/change_arrays.npz",allow_pickle=False))
    with rio.open(PROJECT/"APMCM_Q4_Official/results/population_people.tif") as f:pop=np.maximum(f.read(1),0)
    with rio.open(PROJECT/"APMCM_Q4_Official/results/population_support_fraction.tif") as f:ps=np.clip(f.read(1),0,1)
    C=OUT/"coupled_dn_convention";coupled=dict(np.load(C/"coupled_arrays.npz",allow_pickle=False))
    table=pd.read_csv(C/"coupled_comparison.csv").set_index("case")
    check("coupled original core exact",np.array_equal(coupled["oldlocal_oldscreen"],canonical["core"]))
    context=[];locations=[]
    for name in ["oldlocal_oldscreen","newlocal_oldscreen_local_only","oldlocal_newscreen_model_only","newlocal_newscreen_coupled"]:
        mask=coupled[name]
        check("coupled area/"+name,abs(mask.sum()*.0004-table.loc[name,"core_km2"])<1e-10)
        for direction,delta in [("added",mask&~canonical["core"]),("removed",canonical["core"]&~mask)]:
            for code in sorted(np.unique(D["lulc"][canonical["common"]])):
                take=delta&(D["lulc"]==code)
                context.append(dict(case=name,direction=direction,lulc_code=int(code),area_km2=float(take.sum()*.0004),
                                    population_supported_area_km2=float(ps[take].sum()*.0004),
                                    population_unsupported_area_km2=float((1-ps[take]).sum()*.0004),
                                    modeled_population_in_source_support=float(pop[take].sum())))
            r,c=np.nonzero(delta)
            for y,x in zip(r,c):locations.append(dict(case=name,direction=direction,row=int(y),col=int(x),x_m=float(D["x"][y,x]),y_m=float(D["y"][y,x]),lulc_code=int(D["lulc"][y,x])))
    pd.DataFrame(context).to_csv(C/"difference_context.csv",index=False)
    pd.DataFrame(locations).to_csv(C/"difference_locations.csv",index=False)
    frozen=json.loads((PROJECT/"APMCM_Q2_Official/results/FROZEN_SELECTION.json").read_text())
    for folder,prefix in [(C,"intensity_cdf_hh")]:
        info=json.loads((folder/(prefix+"_predictions.json")).read_text(encoding="utf8"))
        check("coupled input hash",info["input_sha256"]==sha(folder/(prefix+"_patches.npz")))
        check("coupled encoding hash",info["encoding_sha256"]==sha(folder/(prefix+"_encoding.json")))
        check("coupled checkpoint IDs",info["model_sha256"]==frozen["model_sha256"])
    F=OUT/"fullchain_shift";arrays=dict(np.load(F/"fullchain_shift_arrays.npz",allow_pickle=False))
    shifts=json.loads((OUT/"FULLCHAIN_SHIFT_PROTOCOL.json").read_text())["cases"]
    origins=pd.read_csv(Q3/"results/q2_transfer/patch_origins.csv")
    before=D["before"];vpre=D["roi"].astype(bool)&np.isfinite(before).all(0)&(before.max(0)>0)
    weight=np.maximum(np.outer(np.hanning(256),np.hanning(256)),.05).astype(np.float32)
    rows=pd.read_csv(F/"paired_fullchain_shift.csv").set_index("case")
    check("exactly four posthoc cases",len(rows)==len(shifts)==4)
    for name,rc in shifts.items():
        image=np.stack([shift(a,rc,order=0,mode="constant",cval=np.nan) for a in before])
        vv=shift(vpre.astype(np.uint8),rc,order=0,mode="constant",cval=0).astype(bool)
        paired=canonical["common"]&vv&np.isfinite(image).all(0)
        check("paired support/"+name,np.array_equal(paired,arrays[name+"_paired_support"]))
        check("paired support area/"+name,abs(paired.sum()*.0004-rows.loc[name,"paired_support_km2"])<1e-10)
        post=small((D["postscore"]>=.8)&paired&(D["slope"]<=10))
        inputs={}
        for branch,im,valid in [("zero",before,vpre),("shift",image,vv)]:
            prefix=name+"_"+branch
            with np.load(F/(prefix+"_inputs.npz"),allow_pickle=False) as z:
                inputs[branch]=z["inputs"]
                expected=np.stack([paired[int(r.row):int(r.row)+256,int(r.col):int(r.col)+256] for r in origins.itertuples()])
                check("same paired support in model input/"+prefix,np.array_equal(z["valid"],expected))
            record=json.loads((F/(prefix+"_predictions.json")).read_text(encoding="utf8"))
            check("frozen checkpoints/"+prefix,record["model_sha256"]==frozen["model_sha256"])
            check("frozen input hashes/"+prefix,record["input_sha256"]==sha(F/(prefix+"_inputs.npz")) and record["encoding_sha256"]==sha(F/(prefix+"_encoding.json")))
            with np.load(F/(prefix+"_predictions.npz"),allow_pickle=False) as z:
                check("patch fusion formula/"+prefix,np.array_equal(z["p_fused"],z["p_rf"]+(2/7)*(z["p_nn"]-z["p_rf"])))
                mosaic=np.zeros(paired.shape,np.float32);weights=np.zeros_like(mosaic)
                for i,r in enumerate(origins.itertuples()):
                    y,x=int(r.row),int(r.col);mosaic[y:y+256,x:x+256]+=z["p_fused"][i]*weight;weights[y:y+256,x:x+256]+=weight
                mosaic/=weights;mosaic[~paired]=np.nan
            check("mosaic reconstruction/"+prefix,np.array_equal(mosaic,arrays[prefix+"_fused"],equal_nan=True))
            c=(im[1]-im[3])/np.maximum(im[1]+im[3],1e-6);pre=small((c>0)&valid)
            local=small(post&~pre&(distance_transform_edt(~pre)*20>80)&(c<-.05))
            check("reconstructed Jan/local gates/"+prefix,np.array_equal(local,arrays[prefix+"_local"]))
            check("reconstructed fullchain core/"+prefix,np.array_equal(local&(mosaic>.5166666666666666)&paired,arrays[prefix+"_core"]))
        check("fixed SAR input channel zero-vs-shift/"+name,np.array_equal(inputs["zero"][:,:,:,3],inputs["shift"][:,:,:,3]))
    result=dict(passed=all(c["passed"] for c in checks),checks=checks,
                interpretation="Structural scenario arithmetic and checkpoint replay only, not flood accuracy or positional confidence")
    (OUT/"STRUCTURAL_STRESS_VERIFICATION.json").write_text(json.dumps(result,indent=2),encoding="utf8")
    print(json.dumps(dict(passed=result["passed"],checks=len(checks))))


if __name__=="__main__":main()

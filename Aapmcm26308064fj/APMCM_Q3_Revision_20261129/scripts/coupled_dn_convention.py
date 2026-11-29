"""One frozen coupled encoding/local structural scenario, not a correction fit."""
from pathlib import Path
import hashlib,json,subprocess,time

import numpy as np
import pandas as pd
import rasterio as rio
from scipy.ndimage import uniform_filter,label,distance_transform_edt
from scipy.io import savemat
from sklearn.mixture import GaussianMixture
from threadpoolctl import threadpool_limits

ROOT=Path(__file__).resolve().parents[1];PROJECT=ROOT.parent
OUT=ROOT/"model_study/coupled_dn_convention";Q3=PROJECT/"APMCM_Q3_Official";Q2=PROJECT/"APMCM_Q2_Official"


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def small(mask):
    labels,_=label(mask,np.ones((3,3)));counts=np.bincount(labels.ravel());keep=counts>=5;keep[0]=False
    return keep[labels]


def main():
    OUT.mkdir(exist_ok=True)
    assert not (OUT/"COMPLETE.json").exists(),"Completed coupled scenario protected"
    amendment=ROOT/"model_study/STRUCTURAL_ENCODING_AMENDMENT.json"
    assert sha(amendment)==(ROOT/"model_study/STRUCTURAL_ENCODING_AMENDMENT.sha256").read_text().split()[0]
    spec=json.loads(amendment.read_text())
    path=ROOT/spec["input"]
    assert sha(path)==spec["input_sha256"]
    D=dict(np.load(path,allow_pickle=False));old=dict(np.load(Q3/"results/change/change_arrays.npz",allow_pickle=False))
    registration=dict(np.load(Q3/"results/registration/registered_arrays.npz",allow_pickle=False))
    hh2=10*np.log10(uniform_filter(10**(D["hh_log_meanDN2_20m"]/10),3))
    hv2=10*np.log10(uniform_filter(10**(D["hv_log_meanDN2_20m"]/10),3))
    assert np.array_equal(hh2,old["hh"],equal_nan=True) and np.array_equal(hv2,old["hv"],equal_nan=True)
    valid=old["common"].astype(bool);H,W=valid.shape;before=old["before"]
    rgb=before[[2,1,0]]
    reference_path=Q2/"data/training_input_cdf.csv";reference=pd.read_csv(reference_path)
    names=["optical_storage1","optical_storage2","optical_storage3","sar"]
    if names[-1] not in set(reference.channel):names[-1]=next(x for x in reference.channel.unique() if "sar" in x.lower())
    origins=pd.read_csv(Q3/"results/q2_transfer/patch_origins.csv")

    def encode(hh):
        raw=np.concatenate([rgb,hh[None]],axis=0);encoded=np.zeros((H,W,4),np.uint8)
        for c in range(4):
            ref=reference[reference.channel==names[c]].sort_values("value_uint8")
            values=raw[c][valid];unique,count=np.unique(values,return_counts=True);cdf=np.cumsum(count)/count.sum()
            rank=np.interp(raw[c],unique,cdf);mapped=np.interp(rank,ref.cdf.to_numpy(),ref.value_uint8.to_numpy())
            encoded[:,:,c]=np.uint8(np.round(np.clip(np.nan_to_num(mapped),0,255)))
        patches=np.stack([encoded[int(r.row):int(r.row)+256,int(r.col):int(r.col)+256] for r in origins.itertuples()])
        return encoded,patches

    encoded2,patches2=encode(hh2)
    with np.load(Q3/"results/q2_transfer/pre_cdf_hh_patches.npz",allow_pickle=False) as z:
        assert np.array_equal(patches2,z["inputs"]),"Baseline CDF encoder bitwise gate failed"
        masks=z["valid"].copy();ids=z["ids"].copy()
    encoded1,patches1=encode(D["hh_log_meanDN_smoothed3"])
    assert np.array_equal(patches1[:,:,:,:3],patches2[:,:,:,:3])
    np.savez_compressed(OUT/"intensity_cdf_hh_patches.npz",inputs=patches1,valid=masks,ids=ids)
    info=json.loads((Q3/"results/q2_transfer/pre_cdf_hh_encoding.json").read_text())
    info["sar_transform"]="Conditional10log10(meanDN)20m then3x3linear-intensity mean, CDF-matched to original551training SAR uint8; structural DN convention scenario, not radiometric correction"
    info["structural_stress"]=spec
    info["local_validation_status"]="Unvalidated structural interpretation; no target labels or parameter tuning; originalweights/threshold unchanged"
    info["baseline_encoder_bitwise_reproduced"]=True
    (OUT/"intensity_cdf_hh_encoding.json").write_text(json.dumps(info,indent=2))
    command=[str(Q2/".venv/Scripts/python.exe"),str(Q2/"python/predict_q2_npz.py"),
             "--input",str(OUT/"intensity_cdf_hh_patches.npz"),"--output",str(OUT/"intensity_cdf_hh_predictions.npz"),
             "--encoding-json",str(OUT/"intensity_cdf_hh_encoding.json")]
    if (OUT/"intensity_cdf_hh_predictions.npz").exists():
        cached=json.loads((OUT/"intensity_cdf_hh_predictions.json").read_text(encoding="utf8"))
        assert cached["input_sha256"]==sha(OUT/"intensity_cdf_hh_patches.npz")
        assert cached["encoding_sha256"]==sha(OUT/"intensity_cdf_hh_encoding.json")
    else:
        run=subprocess.run(command,capture_output=True,text=True,encoding="utf8",errors="replace")
        (OUT/"inference_run.log").write_text(run.stdout+"\nSTDERR\n"+run.stderr,encoding="utf8")
        assert run.returncode==0,run.stderr
    threadpool_limits(limits=2)
    vpost=registration["roi"].astype(bool)&np.isfinite(registration["hh"])&np.isfinite(registration["hv"])
    X=np.column_stack([D["hh_log_meanDN_smoothed3"][vpost],D["hv_log_meanDN_smoothed3"][vpost]])
    center=np.median(X,axis=0);scale=np.maximum(np.percentile(X,75,axis=0)-np.percentile(X,25,axis=0),1e-3)
    Z=(X-center)/scale
    sel=np.load(ROOT/"model_study/fit_sample.npz")["sar_valid_indices"]
    gm=GaussianMixture(3,covariance_type="full",random_state=20261128,n_init=3,reg_covar=1e-5,max_iter=300).fit(Z[sel])
    means=gm.means_*scale+center;water=int(np.argmin(means.sum(1)))
    posterior=np.full((H,W),np.nan,np.float32);posterior[vpost]=gm.predict_proba(Z)[:,water]
    post=small((posterior>=.8)&valid&(old["slope"]<=10))
    distance=distance_transform_edt(~old["prewater"].astype(bool))*20
    local=small(post&~old["prewater"].astype(bool)&(distance>80)&(old["precontrast"]<-.05))
    with rio.open(ROOT/"sensor_geometry/conditional_DN_exponent1_local.tif") as f:peer=f.read(1)>0
    assert np.array_equal(local,peer),"Conditional local model differs from sensor audit"
    patchweight=np.maximum(np.outer(np.hanning(256),np.hanning(256)),.05).astype(np.float32)
    weight=np.zeros((H,W),np.float32);mosaics={k:np.zeros((H,W),np.float32) for k in ["p_rf","p_nn","p_fused"]}
    with np.load(OUT/"intensity_cdf_hh_predictions.npz",allow_pickle=False) as z:
        assert np.array_equal(z["p_fused"],z["p_rf"]+(2/7)*(z["p_nn"]-z["p_rf"]))
        for i,r in enumerate(origins.itertuples()):
            y,x=int(r.row),int(r.col);weight[y:y+256,x:x+256]+=patchweight
            for key in mosaics:mosaics[key][y:y+256,x:x+256]+=z[key][i]*patchweight
    masks_new={}
    for key in mosaics:
        mosaics[key]/=weight;mosaics[key][~valid]=np.nan
        masks_new[key]=(mosaics[key]>(.5166666666666666 if key=="p_fused" else .5))&valid
    with rio.open(Q3/"results/q2_transfer/pre_cdf_hh_p_fused.tif") as f:oldmodel=(f.read(1)>.5166666666666666)&valid
    oldlocal=old["newcentral"].astype(bool)
    cases={"oldlocal_oldscreen":oldlocal&oldmodel,"newlocal_oldscreen_local_only":local&oldmodel,
           "oldlocal_newscreen_model_only":oldlocal&masks_new["p_fused"],"newlocal_newscreen_coupled":local&masks_new["p_fused"]}
    rows=[]
    for name,mask in cases.items():
        rows.append(dict(case=name,core_km2=float(mask.sum()*.0004),added_vs_baseline_km2=float((mask&~cases["oldlocal_oldscreen"]).sum()*.0004),
                         removed_vs_baseline_km2=float((cases["oldlocal_oldscreen"]&~mask).sum()*.0004)))
    for key,mask in masks_new.items():rows.append(dict(case="newencoding_"+key,model_positive_km2=float(mask.sum()*.0004),core_km2=float((local&mask).sum()*.0004)))
    pd.DataFrame(rows).to_csv(OUT/"coupled_comparison.csv",index=False)
    with rio.open(Q3/"results/geography/roi_valid.tif") as f:profile=f.profile.copy()
    for name,mask in cases.items():
        p=profile.copy();p.update(count=1,dtype="uint8",nodata=None,compress="deflate")
        with rio.open(OUT/(name+".tif"),"w",**p) as f:
            f.write(mask.astype(np.uint8),1);f.update_tags(interpretation="DN-convention structural scenario, not independently verified flood mask")
    np.savez_compressed(OUT/"coupled_arrays.npz",**cases,local=local,post=post,posterior=posterior,**mosaics,common=valid)
    savemat(OUT/"coupled_dn_bundle.mat",dict(**cases,local=local,post=post,posterior=posterior,**mosaics,x=old["x"],y=old["y"],common=valid),do_compression=True)
    check=dict(baseline_smoothing_bitwise=True,baseline_encoder_bitwise=True,RGB_unchanged=True,
               peer_local_mask_exact=True,local_only_km2=float(cases["newlocal_oldscreen_local_only"].sum()*.0004),
               coupled_km2=float(cases["newlocal_newscreen_coupled"].sum()*.0004),
               encoded_SAR_changed_pixels=int(np.count_nonzero(encoded1[:,:,3]!=encoded2[:,:,3])),
               encoding_RMSE_uint8=float(np.sqrt(np.mean((encoded1[:,:,3][valid].astype(float)-encoded2[:,:,3][valid])**2))),
               gmm_BIC=float(gm.bic(Z[sel])),gmm_means_log_dn=means.tolist(),gmm_weights=gm.weights_.tolist(),water_component=water,
               amendment_sha256=sha(amendment),source_cache_sha256=sha(path),checkpoint_manifest=json.loads((OUT/"intensity_cdf_hh_predictions.json").read_text(encoding="utf8")),
               independent_accuracy_claim=False,baseline_replaced=False)
    (OUT/"COMPLETE.json").write_text(json.dumps(check,indent=2))
    print(pd.DataFrame(rows).to_string(index=False));print("baseline encoding exact; peer local exact; coupled scenario complete")


if __name__=="__main__":main()

"""Four registered post-hoc Jan-image shift pairs; all model weights fixed."""
from pathlib import Path
import json,hashlib,subprocess
import numpy as np
import pandas as pd
from scipy.ndimage import shift,label,distance_transform_edt
from scipy.io import savemat
import rasterio as rio

ROOT=Path(__file__).resolve().parents[1];PROJECT=ROOT.parent
OUT=ROOT/"model_study/fullchain_shift";Q3=PROJECT/"APMCM_Q3_Official";Q2=PROJECT/"APMCM_Q2_Official"
sha=lambda p:hashlib.sha256(Path(p).read_bytes()).hexdigest()


def small(mask):
    z,_=label(mask,np.ones((3,3)));c=np.bincount(z.ravel());keep=c>=5;keep[0]=False
    return keep[z]


def main():
    OUT.mkdir(exist_ok=True);assert not (OUT/"COMPLETE.json").exists()
    protocol_path=ROOT/"model_study/FULLCHAIN_SHIFT_PROTOCOL.json"
    assert sha(protocol_path)==(ROOT/"model_study/FULLCHAIN_SHIFT_PROTOCOL.sha256").read_text().split()[0]
    protocol=json.loads(protocol_path.read_text())
    D=dict(np.load(Q3/"results/change/change_arrays.npz",allow_pickle=False))
    R=dict(np.load(Q3/"results/registration/registered_arrays.npz",allow_pickle=False))
    before=D["before"];common=D["common"].astype(bool);H,W=common.shape
    vpre=R["roi"].astype(bool)&np.isfinite(before).all(0)&(before.max(0)>0)
    old_manifest=json.loads((Q3/"results/q2_transfer/pre_cdf_hh_encoding.json").read_text())
    C=pd.read_csv(Q2/"data/training_input_cdf.csv")
    channels=["optical_storage1","optical_storage2","optical_storage3","sar"]
    if channels[-1] not in set(C.channel):channels[-1]=next(c for c in C.channel.unique() if "sar" in c.lower())
    origins=pd.read_csv(Q3/"results/q2_transfer/patch_origins.csv")
    weight=np.maximum(np.outer(np.hanning(256),np.hanning(256)),.05).astype(np.float32)

    def encode(image,valid):
        raw=np.concatenate([image[[2,1,0]],D["hh"][None]],axis=0)
        encoded=np.zeros((H,W,4),np.uint8)
        for channel in range(4):
            ref=C[C.channel==channels[channel]].sort_values("value_uint8")
            unique,counts=np.unique(raw[channel][valid],return_counts=True)
            ranks=np.interp(raw[channel],unique,np.cumsum(counts)/counts.sum())
            mapped=np.interp(ranks,ref.cdf.to_numpy(),ref.value_uint8.to_numpy())
            encoded[:,:,channel]=np.uint8(np.round(np.clip(np.nan_to_num(mapped),0,255)))
        return np.stack([encoded[int(r.row):int(r.row)+256,int(r.col):int(r.col)+256] for r in origins.itertuples()])

    with np.load(Q3/"results/q2_transfer/pre_cdf_hh_patches.npz",allow_pickle=False) as z:
        assert np.array_equal(encode(before,common),z["inputs"]),"Original-domain encoder bitwise gate"
    model_records=[]

    def infer(name,image,valid):
        inputs=encode(image,valid)
        masks=np.stack([valid[int(r.row):int(r.row)+256,int(r.col):int(r.col)+256] for r in origins.itertuples()])
        np.savez_compressed(OUT/(name+"_inputs.npz"),inputs=inputs,valid=masks,ids=np.arange(len(origins)))
        info=old_manifest.copy();info["optical_transform"]+="; four-direction post-hoc20m full-chain stress "+name
        info["absolute_coregistration_status"]="Intentional synthetic Jan-image shift; common coordinate-grid verified, no physical alignment/GCP accuracy claimed"
        info["local_validation_status"]="Post-hoc structural stress, no target labels or model/threshold changes"
        info["paired_support_pixels"]=int(valid.sum());info["posthoc_protocol_sha256"]=sha(protocol_path)
        (OUT/(name+"_encoding.json")).write_text(json.dumps(info,indent=2))
        command=[str(Q2/".venv/Scripts/python.exe"),str(Q2/"python/predict_q2_npz.py"),"--input",str(OUT/(name+"_inputs.npz")),
                 "--output",str(OUT/(name+"_predictions.npz")),"--encoding-json",str(OUT/(name+"_encoding.json"))]
        run=subprocess.run(command,capture_output=True,text=True,encoding="utf8",errors="replace")
        (OUT/(name+"_run.log")).write_text(run.stdout+"\nSTDERR:\n"+run.stderr,encoding="utf8")
        assert run.returncode==0,run.stderr
        P=np.load(OUT/(name+"_predictions.npz"),allow_pickle=False)
        assert np.array_equal(P["p_fused"],P["p_rf"]+(2/7)*(P["p_nn"]-P["p_rf"]))
        models={k:np.zeros((H,W),np.float32) for k in ["p_rf","p_nn","p_fused"]};weights=np.zeros((H,W),np.float32)
        for i,r in enumerate(origins.itertuples()):
            y,x=int(r.row),int(r.col);weights[y:y+256,x:x+256]+=weight
            for key in models:models[key][y:y+256,x:x+256]+=P[key][i]*weight
        for key in models:models[key]/=weights;models[key][~valid]=np.nan
        record=json.loads((OUT/(name+"_predictions.json")).read_text(encoding="utf8"))
        assert record["input_sha256"]==sha(OUT/(name+"_inputs.npz")) and record["fusion"]["alpha"]==2/7
        assert record["fusion"]["threshold"]==.5166666666666666
        model_records.append(dict(case=name,input_sha256=record["input_sha256"],encoding_sha256=record["encoding_sha256"],model_sha256=record["model_sha256"]))
        return models

    arrays={};rows=[]
    with rio.open(Q3/"results/geography/roi_valid.tif") as f:profile=f.profile.copy()
    for name,rc in protocol["cases"].items():
        image=np.stack([shift(band,rc,order=0,mode="constant",cval=np.nan) for band in before])
        vshift=shift(vpre.astype(np.uint8),rc,order=0,mode="constant",cval=0).astype(bool)
        paired=common&vshift&np.isfinite(image).all(0)
        post=small((D["postscore"]>=.8)&paired&(D["slope"]<=10))
        values={}
        for branch,im,vv in [("zero",before,vpre),("shift",image,vshift)]:
            contrast=(im[1]-im[3])/np.maximum(im[1]+im[3],1e-6)
            pre=small((contrast>0)&vv)
            distance=distance_transform_edt(~pre)*20
            local=small(post&~pre&(distance>80)&(contrast<-.05))
            models=infer(name+"_"+branch,im,paired)
            core=local&(models["p_fused"]>.5166666666666666)&paired
            values[branch]=dict(local=local,core=core,models=models)
            arrays[name+"_"+branch+"_pre"]=pre&paired
            arrays[name+"_"+branch+"_local"]=local
            arrays[name+"_"+branch+"_core"]=core
            arrays[name+"_"+branch+"_fused"]=models["p_fused"]
            pp=profile.copy();pp.update(count=1,dtype="uint8",nodata=None,compress="deflate")
            with rio.open(OUT/(name+"_"+branch+"_core.tif"),"w",**pp) as f:f.write(core.astype(np.uint8),1)
        arrays[name+"_paired_support"]=paired
        row=dict(case=name,row_shift_cells=rc[0],col_shift_cells=rc[1],dx_m=rc[1]*20,dy_m=-rc[0]*20,
                 paired_support_km2=float(paired.sum()*.0004),zero_local_km2=float(values["zero"]["local"].sum()*.0004),
                 shifted_local_km2=float(values["shift"]["local"].sum()*.0004),zero_core_km2=float(values["zero"]["core"].sum()*.0004),
                 shifted_core_km2=float(values["shift"]["core"].sum()*.0004),
                 core_added_km2=float((values["shift"]["core"]&~values["zero"]["core"]).sum()*.0004),
                 core_removed_km2=float((values["zero"]["core"]&~values["shift"]["core"]).sum()*.0004),
                 source_positive_zero_km2=float(((values["zero"]["models"]["p_fused"]>.5166666666666666)&paired).sum()*.0004),
                 source_positive_shift_km2=float(((values["shift"]["models"]["p_fused"]>.5166666666666666)&paired).sum()*.0004))
        rows.append(row);print(name,row,flush=True)
    pd.DataFrame(rows).to_csv(OUT/"paired_fullchain_shift.csv",index=False)
    np.savez_compressed(OUT/"fullchain_shift_arrays.npz",**arrays)
    savemat(OUT/"FULLCHAIN_SHIFT_BUNDLE.mat",dict(**arrays,x=D["x"],y=D["y"]),do_compression=True,long_field_names=True)
    (OUT/"MODEL_HASHES.json").write_text(json.dumps(model_records,indent=2))
    (OUT/"COMPLETE.json").write_text(json.dumps(dict(complete=True,cases=4,inference_runs=8,original_encoder_bitwise=True,
                                                    protocol_sha256=sha(protocol_path),baseline_replaced=False,
                                                    independent_accuracy_claim=False),indent=2))


if __name__=="__main__":main()

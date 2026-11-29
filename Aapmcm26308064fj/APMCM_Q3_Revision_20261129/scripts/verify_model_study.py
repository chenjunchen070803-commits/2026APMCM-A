"""Independent replay/likelihood/set accounting checks; no refitting."""
from pathlib import Path
import hashlib,json
import numpy as np
import pandas as pd
import rasterio as rio
from scipy.special import logsumexp

ROOT=Path(__file__).resolve().parents[1];PROJECT=ROOT.parent;OUT=ROOT/"model_study";Q3=PROJECT/"APMCM_Q3_Official"
checks=[]
sha=lambda p:hashlib.sha256(Path(p).read_bytes()).hexdigest()


def check(name,condition,detail=None):
    checks.append(dict(name=name,passed=bool(condition),detail=detail));assert condition,name


def main():
    hashes=json.loads((OUT/"source_hashes.json").read_text())
    check("all recorded sources unchanged",all(sha(p)==h for p,h in hashes.items()))
    canonical=dict(np.load(ROOT/"baseline/canonical_masks.npz",allow_pickle=False))
    masks=dict(np.load(OUT/"gmm_masks.npz",allow_pickle=False))
    old=dict(np.load(Q3/"results/change/change_arrays.npz",allow_pickle=False))
    reg=dict(np.load(Q3/"results/registration/registered_arrays.npz",allow_pickle=False))
    valid=reg["roi"].astype(bool)&np.isfinite(reg["hh"])&np.isfinite(reg["hv"])
    X=np.column_stack([old["hh"][valid],old["hv"][valid]])
    models=json.loads((OUT/"gmm_models.json").read_text())
    sample=np.load(OUT/"fit_sample.npz",allow_pickle=False)
    expected=np.sort(np.random.default_rng(20261128).choice(len(X),min(100000,len(X)),replace=False))
    check("shared fitting sample RNG exact",np.array_equal(sample["sar_valid_indices"],expected))
    check("sample coordinates correspond to valid pixels",np.array_equal(sample["linear_indices"],np.flatnonzero(valid)[expected]))
    for k in [2,3,4]:
        m=models[str(k)];means=np.array(m["means_standardized"]);cov=np.array(m["covariance_standardized"]);weights=np.array(m["weights"])
        scale=np.array(m["scale"]);center=np.array(m["center"]);Z=(X[expected]-center)/scale
        check(f"component weights sum1/k{k}",abs(weights.sum()-1)<1e-12 and np.all(weights>0))
        check(f"water component independent mean rule/k{k}",np.argmin(np.array(m["means_log_dn"]).sum(1))==m["water_component"])
        logps=[]
        for component in range(k):
            sign,logdet=np.linalg.slogdet(cov[component]);check(f"positive covariance/k{k}/c{component}",sign>0)
            delta=Z-means[component]
            logps.append(np.log(weights[component])-.5*(2*np.log(2*np.pi)+logdet+np.sum((delta@np.linalg.inv(cov[component]))*delta,1)))
        logps=np.stack(logps,axis=1);ll=logsumexp(logps,axis=1)
        bic=-2*ll.sum()+(6*k-1)*np.log(len(expected))
        check(f"BIC from archived parameters/k{k}",abs(bic-m["BIC"])<1e-6,float(bic))
        posterior=np.exp(logps-ll[:,None])
        with np.load(OUT/f"posterior_k{k}.npz",allow_pickle=False) as z:
            saved=z["posterior"][:,sample["row"],sample["col"]].T
            check(f"posterior density reconstruction/k{k}",np.max(abs(saved-posterior))<1e-7,float(np.max(abs(saved-posterior))))
        post=masks[f"gmm_k{k}_post"];raw=masks[f"gmm_k{k}_raw"];local=masks[f"gmm_k{k}_local"];core=masks[f"gmm_k{k}_core"]
        check(f"canonical raw definition/k{k}",np.array_equal(raw,post&~canonical["pre"]))
        check(f"nested source sets/k{k}",not np.any(core&~local) and not np.any(local&~raw))
    for key,alias in [("gmm_k3_post","post"),("gmm_k3_raw","new_raw_central"),("gmm_k3_local","local"),("gmm_k3_core","core")]:
        check("central baseline exact/"+alias,np.array_equal(masks[key],canonical[alias]))
    rows=pd.read_csv(OUT/"gmm_scenarios.csv")
    for r in rows.itertuples():
        for stage,column in [("post","post_km2"),("raw","raw_central_km2"),("local","local_km2"),("core","core_km2")]:
            value=masks[r.scenario+"_"+stage].sum()*.0004
            check("scenario area/"+r.scenario+"/"+stage,abs(value-getattr(r,column))<1e-10)
    oldlegacy=old["rawnew"].sum()*.0004
    check("loose diagnostic not central",abs(oldlegacy-3.0908)<1e-10 and abs(canonical["new_raw_central"].sum()*.0004-1.6104)<1e-10)
    context=pd.read_csv(OUT/"difference_context.csv")
    for (name,direction),z in context.groupby(["scenario","direction"]):
        total=z[z.context=="all"].difference_area_km2.iloc[0]
        for family in ["lulc","Janwater_distance","built_distance"]:
            check("difference strata partition/"+name+"/"+direction+"/"+family,abs(z[z.context==family].difference_area_km2.sum()-total)<1e-10)
    # Population support is a separate recorded quantity; unsupported is not true0.
    with rio.open(PROJECT/"APMCM_Q4_Official/results/population_support_fraction.tif") as f:support=np.clip(f.read(1),0,1)
    with rio.open(PROJECT/"APMCM_Q4_Official/results/population_people.tif") as f:pop=np.maximum(f.read(1),0)
    support_rows=[]
    for name in context.scenario.unique():
        scenario=masks[name+"_core"] if name+"_core" in masks else masks[name]
        for direction,mask in [("scenario_only",scenario&~canonical["core"]),("baseline_only",canonical["core"]&~scenario)]:
            support_rows.append(dict(scenario=name,direction=direction,difference_area_km2=float(mask.sum()*.0004),
                                     population_covered_area_km2=float(support[mask].sum()*.0004),
                                     population_unsupported_area_km2=float((1-support[mask]).sum()*.0004),
                                     modeled_population_in_source_support=float(pop[mask].sum())))
    pd.DataFrame(support_rows).to_csv(OUT/"difference_population_support.csv",index=False)
    # Input-marginal diagnostics are construction checks, not transfer validation.
    C=pd.read_csv(PROJECT/"APMCM_Q2_Official/data/training_input_cdf.csv")
    origins=pd.read_csv(Q3/"results/q2_transfer/patch_origins.csv")
    H,W=canonical["common"].shape;diagnostics=[];sar_histograms=[]
    channels=["optical_storage1","optical_storage2","optical_storage3","sar"]
    if channels[-1] not in set(C.channel):channels[-1]=next(c for c in C.channel.unique() if "sar" in c.lower())
    for variant in ["pre_cdf_hh","pre_linear_hh","pre_cdf_hv"]:
        with np.load(Q3/"results/q2_transfer"/(variant+"_patches.npz"),allow_pickle=False) as z:
            encoded=np.zeros((H,W,4),np.uint8);covered=np.zeros((H,W),bool)
            for i,r in enumerate(origins.itertuples()):
                y,x=int(r.row),int(r.col);known=covered[y:y+256,x:x+256]
                check(f"consistent overlap/{variant}/{i}",not np.any(known) or np.array_equal(encoded[y:y+256,x:x+256][known],z["inputs"][i][known]))
                encoded[y:y+256,x:x+256]=z["inputs"][i];covered[y:y+256,x:x+256]=True
        for j,channel in enumerate(channels):
            ref=C[C.channel==channel].sort_values("value_uint8")
            target=np.bincount(encoded[:,:,j][canonical["common"]],minlength=256).astype(float);target/=target.sum()
            source_pdf=ref["count"].to_numpy(dtype=float);source_pdf/=source_pdf.sum()
            if j==3:
                sar_histograms += [dict(variant=variant,value_uint8=value,target_probability=float(target[value]),
                                        training_probability=float(source_pdf[value])) for value in range(256)]
            diagnostics.append(dict(variant=variant,channel=channel,
                                    descriptive_CDF_max_difference=float(np.max(abs(np.cumsum(target)-np.cumsum(source_pdf)))),
                                    histogram_total_variation=float(.5*abs(target-source_pdf).sum()),
                                    target_fraction0=float(target[0]),target_fraction255=float(target[-1]),
                                    training_fraction0=float(source_pdf[0]),training_fraction255=float(source_pdf[-1]),
                                    semantic_validation=False))
    pd.DataFrame(diagnostics).to_csv(OUT/"encoding_marginal_diagnostics.csv",index=False)
    h=pd.DataFrame(sar_histograms);h.to_csv(OUT/"encoding_SAR_histograms.csv",index=False)
    hh_pdf=h[h.variant=="pre_cdf_hh"].target_probability.to_numpy()
    hv_pdf=h[h.variant=="pre_cdf_hv"].target_probability.to_numpy()
    (OUT/"CDF_HH_HV_marginal_comparison.json").write_text(json.dumps(dict(
        target_SAR_histograms_exactly_equal=bool(np.array_equal(hh_pdf,hv_pdf)),
        target_SAR_histogram_total_variation=float(.5*abs(hh_pdf-hv_pdf).sum()),
        interpretation="Nearly equal marginals do not imply equal spatial prediction or target accuracy"),indent=2))
    pairwise=[]
    for a,b in [(2,3),(2,4),(3,4)]:
        x,y=masks[f"gmm_k{a}_core"],masks[f"gmm_k{b}_core"]
        pairwise.append(dict(k_a=a,k_b=b,intersection_km2=float((x&y).sum()*.0004),union_km2=float((x|y).sum()*.0004),
                             descriptive_agreement_IoU=float((x&y).sum()/(x|y).sum()),independent_accuracy=False))
    pd.DataFrame(pairwise).to_csv(OUT/"gmm_core_pairwise_agreement.csv",index=False)
    result=dict(passed=all(c["passed"] for c in checks),checks=checks,
                executed_script_hashes={str(p.relative_to(ROOT)):sha(p) for p in (ROOT/"scripts").glob("*.py")},
                scope="No refitting, threshold change, model selection or independent target accuracy")
    (OUT/"INDEPENDENT_VERIFICATION.json").write_text(json.dumps(result,indent=2),encoding="utf8")
    print(json.dumps(dict(passed=result["passed"],checks=len(checks))))


if __name__=="__main__":main()

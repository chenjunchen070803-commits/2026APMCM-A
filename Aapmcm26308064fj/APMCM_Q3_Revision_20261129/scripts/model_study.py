"""Fixed Q3 GMM, frozen-model and gate diagnostics; no baseline replacement."""
import os
os.environ.setdefault("OMP_NUM_THREADS", "2")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
from pathlib import Path
from datetime import datetime
import csv
import hashlib
import json
import time

import numpy as np
import pandas as pd
import rasterio as rio
from scipy.ndimage import uniform_filter, label, distance_transform_edt, shift
from scipy.io import savemat
from sklearn.mixture import GaussianMixture
from threadpoolctl import threadpool_limits

ROOT = Path(__file__).resolve().parents[1]
PROJECT = ROOT.parent
SOURCE = PROJECT / "APMCM_Q3_Official"
OUT = ROOT / "model_study"
AREA = .0004
SOURCES = {}
CHECKS = []


def sha(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for block in iter(lambda:f.read(1048576), b""):
            h.update(block)
    return h.hexdigest()


def source(path):
    path = Path(path)
    SOURCES[str(path.resolve())] = sha(path)
    return path


def js(path, value):
    Path(path).write_text(json.dumps(value, indent=2, allow_nan=False), encoding="utf-8")


def log(*args):
    text = " ".join(str(x) for x in args)
    print(text, flush=True)
    with (OUT/"run_log.txt").open("a", encoding="utf-8") as f:
        f.write(datetime.now().astimezone().isoformat()+" "+text+"\n")


def check(name, condition, detail=None):
    CHECKS.append(dict(name=name, passed=bool(condition), detail=detail))
    assert condition, name


def small(mask):
    labels, _ = label(mask, np.ones((3,3)))
    count = np.bincount(labels.ravel()); keep = count >= 5; keep[0] = False
    return keep[labels]


def area(mask):
    return float(np.count_nonzero(mask)*AREA)


def main():
    assert not (OUT/"COMPLETE.json").exists(), "Completed model study protected"
    path = source(OUT/"PROTOCOL.json")
    check("protocol frozen", sha(path) == (OUT/"PROTOCOL.sha256").read_text().split()[0])
    p = json.loads(path.read_text())
    threadpool_limits(limits=2)
    start = time.monotonic()
    D = dict(np.load(source(SOURCE/"results/registration/registered_arrays.npz"), allow_pickle=False))
    canonical = dict(np.load(source(ROOT/"baseline/canonical_masks.npz"), allow_pickle=False))
    old_change = dict(np.load(source(SOURCE/"results/change/change_arrays.npz"), allow_pickle=False))
    baseline = json.loads(source(ROOT/"baseline/BASELINE.json").read_text())
    source(SOURCE/"code/04_water_and_change.py"); source(SOURCE/"code/06_encode_q2_transfer.py")
    source(SOURCE/"code/07_mosaic_and_compare_q2.py")
    roi = D["roi"].astype(bool); shape = roi.shape
    with rio.open(source(SOURCE/"results/geography/roi_valid.tif")) as f:
        profile = f.profile.copy(); transform = f.transform
    check("canonical grid", shape == tuple(baseline["grid"]["shape"]) and transform.a == 20 and transform.e == -20)
    vpre = roi & np.isfinite(D["before"]).all(0) & (D["before"].max(0)>0)
    vpost = roi & np.isfinite(D["hh"]) & np.isfinite(D["hv"])
    common = vpre & vpost
    cpre = (D["before"][1]-D["before"][3])/np.maximum(D["before"][1]+D["before"][3], 1e-6)
    pre = small((cpre > 0) & vpre)
    distance = distance_transform_edt(~pre)*20
    check("canonical common exact", np.array_equal(common, canonical["common"]))
    check("canonical pre exact", np.array_equal(pre & common, canonical["pre"]))
    hh = 10*np.log10(uniform_filter(10**(D["hh"]/10), 3))
    hv = 10*np.log10(uniform_filter(10**(D["hv"]/10), 3))
    check("original saved smoothed HH exact", np.array_equal(hh, old_change["hh"], equal_nan=True))
    check("original saved smoothed HV exact", np.array_equal(hv, old_change["hv"], equal_nan=True))
    X = np.column_stack([hh[vpost], hv[vpost]])
    center = np.median(X, axis=0)
    scale = np.maximum(np.percentile(X,75,axis=0)-np.percentile(X,25,axis=0), 1e-3)
    Z = (X-center)/scale
    check("finite GMM features", np.isfinite(Z).all())
    sel = np.sort(np.random.default_rng(20261128).choice(len(X), min(100000,len(X)), replace=False))
    linear = np.flatnonzero(vpost)[sel]; rr, cc = np.unravel_index(linear, shape)
    np.savez_compressed(OUT/"fit_sample.npz", sar_valid_indices=sel, linear_indices=linear, row=rr, col=cc)
    pd.DataFrame(dict(row=rr,col=cc,linear_index=linear,x_m=D["x"][rr,cc],y_m=D["y"][rr,cc])).to_csv(OUT/"fit_sample.csv",index=False)
    models, components, scores = {}, [], {}
    for k in [2,3,4]:
        tick = time.monotonic()
        gm = GaussianMixture(k, covariance_type="full", random_state=20261128,
                             n_init=3, reg_covar=1e-5, max_iter=300).fit(Z[sel])
        means = gm.means_*scale+center
        water = int(np.argmin(means.sum(1)))
        posterior = gm.predict_proba(Z)
        cube = np.full((k,)+shape, np.nan, np.float32)
        for j in range(k): cube[j,vpost] = posterior[:,j]
        scores[k] = cube[water]
        cov_log = gm.covariances_*scale[None,:,None]*scale[None,None,:]
        models[str(k)] = dict(k=k, seed=20261128, n_init=3, fit_rows=len(sel), water_component=water,
                              means_standardized=gm.means_.tolist(), means_log_dn=means.tolist(),
                              covariance_standardized=gm.covariances_.tolist(), covariance_log_dn=cov_log.tolist(),
                              weights=gm.weights_.tolist(), center=center.tolist(), scale=scale.tolist(),
                              BIC=float(gm.bic(Z[sel])), AIC=float(gm.aic(Z[sel])),
                              converged=bool(gm.converged_), iterations=int(gm.n_iter_),
                              lower_bound=float(gm.lower_bound_), seconds=time.monotonic()-tick)
        for j in range(k):
            components.append(dict(k=k, component=j, water_component=j==water, weight=float(gm.weights_[j]),
                                   HH_mean_log_dn=float(means[j,0]), HV_mean_log_dn=float(means[j,1]),
                                   covariance_HH=float(cov_log[j,0,0]), covariance_HH_HV=float(cov_log[j,0,1]),
                                   covariance_HV=float(cov_log[j,1,1]), BIC=models[str(k)]["BIC"]))
        np.savez_compressed(OUT/f"posterior_k{k}.npz", posterior=cube, water_component=water,
                            common=common, sar_valid=vpost)
        check(f"posterior components sum1/k{k}", np.max(abs(posterior.sum(1)-1)) < 1e-10)
        log("GMM", k, "BIC", models[str(k)]["BIC"], "water", water, "seconds", models[str(k)]["seconds"])
    js(OUT/"gmm_models.json",models); pd.DataFrame(components).to_csv(OUT/"gmm_components.csv",index=False)
    check("k3 posterior source parity", np.nanmax(abs(scores[3]-old_change["postscore"])) < 1e-7,
          float(np.nanmax(abs(scores[3]-old_change["postscore"]))))
    # Replayed three encodings; no model weights or encoded inputs were changed.
    origins = pd.read_csv(source(SOURCE/"results/q2_transfer/patch_origins.csv"))
    patch_w = np.maximum(np.outer(np.hanning(256),np.hanning(256)),.05).astype("float32")
    weight_grid = np.zeros(shape,np.float32)
    for row in origins.itertuples(): weight_grid[int(row.row):int(row.row)+256,int(row.col):int(row.col)+256] += patch_w
    check("mosaic positive weight everywhere", np.min(weight_grid) > 0)
    variants, model_masks, replay_checks = {}, {}, []
    for variant in p["frozen_q2"]["variants"]:
        newpath = source(OUT/"inference_replay"/f"{variant}_predictions.npz")
        oldpath = source(SOURCE/"results/q2_transfer"/f"{variant}_predictions.npz")
        new = np.load(newpath,allow_pickle=False); old = np.load(oldpath,allow_pickle=False)
        info = json.loads(source(newpath.with_suffix(".json")).read_text())
        inp = source(SOURCE/"results/q2_transfer"/f"{variant}_patches.npz")
        enc = source(SOURCE/"results/q2_transfer"/f"{variant}_encoding.json")
        check(variant+" encoded input hash", sha(inp)==info["input_sha256"] and sha(enc)==info["encoding_sha256"])
        for name, filename in [("rf","rf22.joblib"),("ordinary","normalized_unet.pt"),("area","area_unet.pt")]:
            modelpath = source(PROJECT/"APMCM_Q2_Official/models"/filename)
            check(variant+" checkpoint "+name,sha(modelpath)==info["model_sha256"][name])
        check(variant+" frozen alpha/tau", info["fusion"]["alpha"] == 2/7 and info["fusion"]["threshold"] == .5166666666666666)
        patch_formula = new["p_rf"]+(2/7)*(new["p_nn"]-new["p_rf"])
        check(variant+" patch fusion exact", np.array_equal(patch_formula,new["p_fused"]))
        record = dict(variant=variant, input_sha256=sha(inp), encoding_sha256=sha(enc), model_sha256=info["model_sha256"])
        variants[variant] = {}
        for key in ["p_rf","p_nn","p_fused"]:
            difference = float(np.max(abs(new[key]-old[key])))
            check(variant+" replay "+key,difference < 1e-6,difference)
            image = np.zeros(shape,np.float32)
            for j,row in enumerate(origins.itertuples()):
                y,x=int(row.row),int(row.col)
                image[y:y+256,x:x+256] += new[key][j]*patch_w
            image /= weight_grid; image[~common] = np.nan
            with rio.open(source(SOURCE/"results/q2_transfer"/f"{variant}_{key}.tif")) as f: archived=f.read(1)
            mosaic_difference=float(np.nanmax(abs(image-archived)))
            check(variant+" mosaic "+key,mosaic_difference < 1e-6,mosaic_difference)
            threshold=.5166666666666666 if key=="p_fused" else .5
            model_masks[(variant,key)] = (image>threshold)&common
            check(variant+" hard replay "+key,np.array_equal(model_masks[(variant,key)],(archived>threshold)&common))
            variants[variant][key] = image
            record[key+"_patch_maxdiff"] = difference
            record[key+"_mosaic_maxdiff"] = mosaic_difference
        formula=(5*variants[variant]["p_rf"].astype(float)+2*variants[variant]["p_nn"].astype(float))/7
        record["mosaic_algebra_maxdiff"]=float(np.nanmax(abs(formula-variants[variant]["p_fused"])))
        check(variant+" rational fusion algebra",record["mosaic_algebra_maxdiff"] < 1e-6)
        check(variant+" rational threshold unchanged",np.array_equal((formula>.5166666666666666)&common,model_masks[(variant,"p_fused")]))
        replay_checks.append(record)
    js(OUT/"q2_replay_verification.json",replay_checks)
    pd.DataFrame([dict(variant=v,branch=b,model_positive_km2=area(m)) for (v,b),m in model_masks.items()]).to_csv(OUT/"source_positive_areas.csv",index=False)
    qscreen=model_masks[("pre_cdf_hh","p_fused")]
    # Context maps are reference associations only.
    lulc=D["lulc"].astype(int)
    built=lulc==7; built_distance=distance_transform_edt(~built)*20
    with rio.open(source(PROJECT/"APMCM_Q4_Official/results/population_people.tif")) as f:
        pop=f.read(1).astype(float); check("population grid",f.shape==shape and f.transform==transform)
        pop=np.where(np.isfinite(pop)&(pop>=0),pop,0)
    masks={"common":common,"pre":pre&common,"canonical_core":canonical["core"]}
    stage_rows, contexts, difference_stream = [], [], (OUT/"difference_locations.csv").open("w",newline="",encoding="utf-8")
    writer=csv.writer(difference_stream)
    writer.writerow(["scenario","direction","row","col","x_m","y_m","lon","lat","lulc_code","distance_to_Janwater_m","distance_to_built_m","modeled_population"])
    geodir=OUT/"scenario_geotiffs";geodir.mkdir(exist_ok=True)

    def geotiff(name,array):
        pp=profile.copy();pp.update(count=1,dtype=str(array.dtype),nodata=None,compress="deflate")
        with rio.open(geodir/(name+".tif"),"w",**pp) as f:
            f.write(array,1);f.update_tags(interpretation="Frozen-protocol structural scenario, not independently validated inundation")

    def difference(name,scenario,baseline_core=None,write_locations=True):
        base=canonical["core"] if baseline_core is None else baseline_core
        for direction,mask in [("scenario_only",scenario&~base),("baseline_only",base&~scenario)]:
            groups=[("all","all",common)]
            groups += [("lulc",str(c),common&(lulc==c)) for c in sorted(np.unique(lulc[common]))]
            groups += [("Janwater_distance",label_,common&selection) for label_,selection in [
                ("0-40m",distance<=40),("40-80m",(distance>40)&(distance<=80)),
                ("80-120m",(distance>80)&(distance<=120)),("over120m",distance>120)]]
            groups += [("built_distance",label_,common&selection) for label_,selection in [
                ("built_code7",built),("0-100m",(~built)&(built_distance<=100)),
                ("100-500m",(built_distance>100)&(built_distance<=500)),("over500m",built_distance>500)]]
            for kind,value,support in groups:
                take=mask&support
                contexts.append(dict(scenario=name,direction=direction,context=kind,value=value,
                                     context_support_km2=area(support),difference_area_km2=area(take),
                                     modeled_population_on_difference=float(pop[take].sum())))
            if write_locations:
                r,c=np.nonzero(mask)
                for y,x in zip(r,c):
                    writer.writerow([name,direction,int(y),int(x),float(D["x"][y,x]),float(D["y"][y,x]),
                                     float(D["lon"][y,x]),float(D["lat"][y,x]),int(lulc[y,x]),float(distance[y,x]),
                                     float(built_distance[y,x]),float(pop[y,x])])
        code=np.zeros(shape,np.uint8);code[base&~scenario]=1;code[scenario&~base]=2
        geotiff(name+"_difference",code)

    def register(name,post,raw,local,core,kind,**extra):
        check(name+" nested masks",not np.any(core&~local) and not np.any(local&~raw) and not np.any(raw&~post) and not np.any(post&~common))
        masks[name+"_post"]=post;masks[name+"_raw"]=raw;masks[name+"_local"]=local;masks[name+"_core"]=core
        row=dict(scenario=name,kind=kind,pre_km2=area(pre&common),post_km2=area(post),raw_central_km2=area(raw),
                 local_km2=area(local),core_km2=area(core),persistent_km2=area(post&pre),
                 retreat_km2=area(pre&common&~post),unresolved_km2=area(raw&~core),
                 core_added_km2=area(core&~canonical["core"]),core_removed_km2=area(canonical["core"]&~core),**extra)
        check(name+" post partition",abs(row["post_km2"]-row["persistent_km2"]-row["raw_central_km2"])<1e-10)
        stage_rows.append(row);geotiff(name+"_core",core.astype(np.uint8));difference(name,core)

    def local_case(score,threshold=.8,buffer=80,slope=10):
        post=small((score>=threshold)&common&(D["slope"]<=slope))
        raw=post&~pre
        local=small(raw&(distance>buffer)&(cpre<-.05))
        return post,raw,local,local&qscreen

    for k in [2,3,4]:
        outputs=local_case(scores[k]);register(f"gmm_k{k}",*outputs,"GMM_components",k=k,BIC=models[str(k)]["BIC"])
        if k==3:
            for name,array in zip(["post","new_raw_central","local","core"],[outputs[0],outputs[1],outputs[2],outputs[3]]):
                check("canonical k3 "+name,np.array_equal(array,canonical[name]))
    central=local_case(scores[3])
    loose=small((scores[3]>=.5)&common&(D["slope"]<=15))&~pre
    check("legacy loose raw diagnostic",np.array_equal(loose,old_change["rawnew"]))
    js(OUT/"raw_definition_audit.json",dict(canonical_raw_km2=area(central[1]),legacy_loose_raw_km2=area(loose),
                                          canonical_definition="central postwater AND NOT prewater",legacy_is_not_canonical=True))
    branch_rows=[]
    for k in [2,3,4]:
        local=local_case(scores[k])[2]
        for (variant,key),mask in model_masks.items():
            core=local&mask;name=f"k{k}_{variant}_{key}"
            masks[name]=core
            branch_rows.append(dict(k=k,encoding=variant,branch=key,model_positive_km2=area(mask),local_km2=area(local),
                                    core_km2=area(core),local_removed_by_screen_km2=area(local&~mask),
                                    core_added_vs_canonical_km2=area(core&~canonical["core"]),
                                    core_removed_vs_canonical_km2=area(canonical["core"]&~core)))
            if k==3: geotiff(name,core.astype(np.uint8));difference(name,core)
    pd.DataFrame(branch_rows).to_csv(OUT/"encoding_branch_ablation.csv",index=False)
    modules=[]
    for case in p["module_drop_cases"]:
        post=central[0].copy(); use_pre=True; use_buffer=True; use_contrast=True; use_min=True
        if case=="drop_slope":post=small((scores[3]>=.8)&common)
        if case=="drop_post_and_local_component_filter":post=(scores[3]>=.8)&common&(D["slope"]<=10);use_min=False
        if case=="drop_SAR_membership":post=small(common&(D["slope"]<=10))
        if case=="drop_pre_subtraction":use_pre=False
        if case=="drop_buffer":use_buffer=False
        if case=="drop_clearland_C24":use_contrast=False
        raw=post&~pre
        local=post.copy()
        if use_pre:local&=~pre
        if use_buffer:local&=distance>80
        if use_contrast:local&=cpre<-.05
        if use_min:local=small(local)
        core=local if case=="drop_Q2_screen" else local&qscreen
        # Local-only removal of pre remains nested because retained gates exclude it.
        register(case,post,raw,local,core,"module_drop")
        modules.append(stage_rows[-1])
    pd.DataFrame(modules).to_csv(OUT/"module_ablation.csv",index=False)
    one_factor=[]
    for factor,values in [("buffer",[40,120]),("threshold",[.7,.9]),("slope",[5,15])]:
        for value in values:
            opts={factor:value};name=f"onefactor_{factor}_{value}"
            outputs=local_case(scores[3],**opts);register(name,*outputs,"one_factor",factor=factor,value=value)
            one_factor.append(stage_rows[-1])
    pd.DataFrame(one_factor).to_csv(OUT/"one_factor_sensitivity.csv",index=False)
    paired=[];shift_masks={}
    for displacement in [0,40,80,120]:
        moves=[(0,0)] if displacement==0 else [(a,b) for a,b in [(0,displacement),(0,-displacement),(displacement,0),(-displacement,0),(displacement,displacement),(displacement,-displacement),(-displacement,displacement),(-displacement,-displacement)]]
        for dy,dx in moves:
            shift_rc=(dy/20,dx/20)
            shifted_pre=shift(pre.astype(np.uint8),shift_rc,order=0,mode="constant",cval=0).astype(bool)
            shifted_valid=shift(vpre.astype(np.uint8),shift_rc,order=0,mode="constant",cval=0).astype(bool)
            shifted_contrast=shift(cpre,shift_rc,order=0,mode="constant",cval=np.nan)
            support=common&shifted_valid&np.isfinite(shifted_contrast)
            post=small((scores[3]>=.8)&support&(D["slope"]<=10))
            base_local=small(post&~pre&(distance>80)&(cpre<-.05))
            shifted_distance=distance_transform_edt(~shifted_pre)*20
            new_local=small(post&~shifted_pre&(shifted_distance>80)&(shifted_contrast<-.05))
            base_core=base_local&qscreen;new_core=new_local&qscreen
            name=f"shift_dr{dy//20}_dc{dx//20}"
            shift_masks[name+"_support"]=support;shift_masks[name+"_local"]=new_local;shift_masks[name+"_core"]=new_core
            paired.append(dict(component_m=displacement,dx_m=dx,dy_map_m=-dy,euclidean_m=float(np.hypot(dx,dy)),
                               paired_support_km2=area(support),reference_local_km2=area(base_local),shift_local_km2=area(new_local),
                               reference_core_km2=area(base_core),shift_core_km2=area(new_core),
                               core_added_km2=area(new_core&~base_core),core_removed_km2=area(base_core&~new_core),
                               interpretation="matched-support baseline-gate-only stress; fixed Q2 screen"))
    pd.DataFrame(paired).to_csv(OUT/"paired_support_shift.csv",index=False)
    np.savez_compressed(OUT/"shift_masks.npz",**shift_masks)
    difference_stream.close()
    pd.DataFrame(contexts).to_csv(OUT/"difference_context.csv",index=False)
    pd.DataFrame(stage_rows).to_csv(OUT/"gmm_scenarios.csv",index=False)
    np.savez_compressed(OUT/"gmm_masks.npz",**masks)
    bundle={**masks,"x":D["x"],"y":D["y"],"lon":D["lon"],"lat":D["lat"],"lulc":lulc,
            "before":D["before"],"hh":hh,"hv":hv,"Janwater_distance_m":distance,
            "built_distance_m":built_distance,"population":pop,"resolution_m":20,
            "scenario_names":np.array([r["scenario"] for r in stage_rows],dtype=object),
            "BIC":np.array([models[str(k)]["BIC"] for k in [2,3,4]])}
    for k in [2,3,4]:bundle[f"water_posterior_k{k}"]=scores[k]
    for variant,images in variants.items():
        for branch,image in images.items():bundle[variant+"_"+branch]=image
    savemat(OUT/"model_study_bundle.mat",bundle,do_compression=True,long_field_names=True)
    check("all read source bytes unchanged",all(sha(p)==h for p,h in SOURCES.items()))
    js(OUT/"source_hashes.json",SOURCES)
    js(OUT/"VERIFICATION.json",dict(passed=all(c["passed"] for c in CHECKS),checks=CHECKS,
                                    seconds=time.monotonic()-start,baseline_unchanged=True,
                                    interpretation="Accounting and replay checks, not independent target accuracy"))
    js(OUT/"COMPLETE.json",dict(complete=True,baseline_unchanged=True,protocol_sha256=sha(OUT/"PROTOCOL.json"),
                               k3_core_km2=area(central[3]),legacy_loose_raw_not_central=True))
    log("COMPLETE",len(CHECKS),"checks",time.monotonic()-start,"seconds")


if __name__=="__main__":
    main()

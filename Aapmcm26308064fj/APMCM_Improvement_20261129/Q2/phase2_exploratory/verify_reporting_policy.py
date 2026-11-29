"""Recheck policy arithmetic, matched draws, grades and MATLAB transport."""
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.io import loadmat

import run_phase2 as phase2

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "policy_evaluation"
checks = []


def check(name, condition, detail=None):
    checks.append(dict(name=name, passed=bool(condition), detail=detail))
    assert condition, name


def main():
    policy = json.loads((ROOT / "REPORTING_POLICY.json").read_text())
    source = Path(phase2.protocol()["source_root"])
    names = policy["comparators"]
    check("OOF decision unchanged", phase2.sha(ROOT / "FROZEN_SELECTION.json") == policy["phase2_frozen_selection_sha256"])
    hashes = json.loads((OUT / "SOURCE_HASHES.json").read_text())
    check("policy inputs unchanged", all(phase2.sha(p) == h for p, h in hashes.items()))
    scalar = pd.read_csv(OUT / "scalar_per_tile.csv")
    metrics = pd.read_csv(OUT / "scalar_metrics.csv")
    units = pd.read_csv(OUT / "uncertainty_per_tile.csv")
    summaries = pd.read_csv(OUT / "uncertainty_summary.csv")
    blocks = pd.read_csv(OUT / "residual_block_choices.csv")
    mat = loadmat(OUT / "policy_plot_bundle.mat", squeeze_me=True)
    boundaries = json.loads((source / "data/EXPERIMENT_PROTOCOL.json").read_text())
    confusion, counts, cancellation = [], [], []
    with np.load(OUT / "joint_area_draws.npz", allow_pickle=False) as draws:
        check("five estimator transport order", draws["estimator_ids"].tolist() == names)
        for phase in ["development", "historical"]:
            n = {"development":110, "historical":157}[phase]
            check("joint draw dimensions/"+phase, draws[phase].shape == (2000, n, 5))
            check("MAT transport dimensions/"+phase, mat[phase+"_estimates_km2"].shape == (n, 5) and mat[phase+"_grade_probabilities"].shape == (n, 5, 4))
            all_regions = []
            for j, name in enumerate(names):
                z = scalar[(scalar.phase == phase) & (scalar.estimator == name)].sort_values("id")
                u = units[(units.phase == phase) & (units.estimator == name)].sort_values("id")
                check("complete unique IDs/"+phase+"/"+name, len(z) == z.id.nunique() == n and np.array_equal(z.id, draws[phase+"_ids"]))
                check("MAT values match CSV/"+phase+"/"+name, np.max(abs(mat[phase+"_estimates_km2"][:,j]-z.A_est_km2.to_numpy())) < 1e-10)
                if name == "anchor_half_RF_map":
                    check("exact fixedhalf formula/"+phase, np.max(abs(z.A_est_km2-.5*z.A_RF_km2-.5*z.A_map_km2)) < 1e-10)
                    e_rf=z.A_RF_km2-z.A_ref_km2; e_map=z.A_map_km2-z.A_ref_km2
                    cancellation.append(dict(phase=phase, opposed_RF_map_error_tiles=int((e_rf*e_map < 0).sum()),
                                             mean_gain_vs_mean_component_MAEs_km2=float((.5*(abs(e_rf)+abs(e_map))-abs(.5*(e_rf+e_map))).mean())))
                for region in ["all", "east", "west"]:
                    r = z if region == "all" else z[z.region == region]
                    e = r.A_est_km2-r.A_ref_km2
                    m = metrics[(metrics.phase == phase) & (metrics.estimator == name) & (metrics.region == region)].iloc[0]
                    check("scalar metric arithmetic/"+phase+"/"+name+"/"+region, max(abs(abs(e).mean()-m.mae_km2), abs(e.mean()-m.signedBias_km2), abs(e.sum()-m.totalBias_km2), abs(abs(e).sum()/r.A_ref_km2.sum()-m.RAE)) < 1e-10)
                array=draws[phase][:,:,j]
                low,high=np.quantile(array,[.05,.95],axis=0)
                check("quantile endpoints/"+phase+"/"+name, max(np.max(abs(low-u.interval_lower_km2)),np.max(abs(high-u.interval_upper_km2))) < 1e-10)
                g=np.maximum(1+np.searchsorted(boundaries["area_thresholds_km2"],array,side="right"),1+np.searchsorted(boundaries["fraction_thresholds"],array/u.S.to_numpy()[None],side="right"))
                for level in [1,2,3,4]:
                    check(f"grade probability/{phase}/{name}/{level}", np.max(abs((g==level).mean(0)-u[f"p_level{level}"].to_numpy())) < 1e-12)
                cover=float(np.mean((low<=u.y.to_numpy())&(u.y.to_numpy()<=high)))
                s=summaries[(summaries.phase==phase)&(summaries.estimator==name)&(summaries.region=="all")].iloc[0]
                check("coverage endpoints/"+phase+"/"+name,abs(cover-s.area_interval_coverage) < 1e-12)
                if name=="original_regional_L1":
                    with np.load(source/"cache"/f"{phase}_joint_area_draws.npz") as old:
                        check("published draw parity/"+phase,float(np.max(abs(old["draws"]-array))) < 1e-10)
                for kind,column in [("point","point_grade"),("modal","modal_grade")]:
                    for a in [1,2,3,4]:
                        for b in [1,2,3,4]:
                            confusion.append(dict(phase=phase,estimator=name,prediction_kind=kind,reference_grade=a,predicted_grade=b,tiles=int(((u.reference_grade==a)&(u[column]==b)).sum())))
                    for grade in [1,2,3,4]:
                        counts.append(dict(phase=phase,estimator=name,prediction_kind=kind,grade=grade,predicted_tiles=int((u[column]==grade).sum()),reference_tiles=int((u.reference_grade==grade).sum())))
                plan=blocks[(blocks.phase==phase)&(blocks.estimator==name)].sort_values(["region","draw"]).block.tolist()
                all_regions.append(plan)
            check("same random block stream allfive/"+phase, all(plan==all_regions[0] for plan in all_regions))
    pd.DataFrame(confusion).to_csv(OUT/"grade_confusion.csv",index=False)
    pd.DataFrame(counts).to_csv(OUT/"grade_counts.csv",index=False)
    pd.DataFrame(cancellation).to_csv(OUT/"error_cancellation.csv",index=False)
    check("no evaluated reference LevelIV", not any(r["grade"]==4 and r["reference_tiles"]>0 for r in counts))
    result=dict(passed=all(c["passed"] for c in checks),checks=checks,no_fitting=True,OOF_winner_unchanged=True)
    (OUT/"INDEPENDENT_VERIFICATION.json").write_text(json.dumps(result,indent=2),encoding="utf-8")
    print(json.dumps(dict(passed=result["passed"],checks=len(checks))))


if __name__=="__main__":
    main()

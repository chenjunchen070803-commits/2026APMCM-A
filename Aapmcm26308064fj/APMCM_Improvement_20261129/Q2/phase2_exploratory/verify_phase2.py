"""Read-only verification of frozen PhaseII arithmetic and role isolation."""
import json
from pathlib import Path

import numpy as np
import pandas as pd

import run_phase2 as study

ROOT = Path(__file__).resolve().parent
checks = []


def check(name, condition, detail=None):
    checks.append(dict(name=name, passed=bool(condition), detail=detail))
    assert condition, name


def main():
    frozen = json.loads((ROOT / "FROZEN_SELECTION.json").read_text())
    protocol = study.protocol()
    check("unchanged protocol/amendment/runner/source bytes", all(study.sha(p) == h for p, h in frozen["source_hashes"].items()))
    check("unchanged signed selection", study.sha(ROOT / "FROZEN_SELECTION.json") == (ROOT / "FROZEN_SELECTION.sha256").read_text().split()[0])
    check("exactly13 fixed candidates", len(frozen["candidates"]) == 13)
    fit = pd.read_csv(ROOT / "fusion_fit_scalar_inputs.csv")
    res = pd.read_csv(ROOT / "residual_only_scalar_inputs.csv")
    check("57fit and57residual IDs disjoint", len(fit) == len(res) == 57 and not set(fit.id) & set(res.id))
    oof = pd.read_csv(ROOT / "all13_oof_per_tile.csv")
    summary = pd.read_csv(ROOT / "all13_oof_candidate_summary.csv")
    folds = json.loads((ROOT / "new_fold_parameters.json").read_text())
    old_folds = json.loads((study.PHASE1 / "candidate_coefficients.json").read_text())
    scores = []
    for name, spec in frozen["candidates"].items():
        z = oof[oof.candidate == name].sort_values("id")
        check("57unique fitting-onlyOOF/"+name, len(z) == z.id.nunique() == 57 and set(z.id) == set(fit.id))
        e = z.A_est_km2-z.A_ref_km2
        value = abs(e).mean()+.5*abs(e.mean())+.5*z.assign(error=e).groupby("region").error.mean().abs().mean()
        saved = summary[(summary.estimator == name) & (summary.region == "all")].iloc[0]
        check("OOF score reconstructed/"+name, abs(value-saved.selection_score) < 1e-12, float(value))
        scores.append((round(value, 12), float(abs(e).mean()), spec["parameter_count"], name))
        if spec["stage"] == "PhaseII_exploratory":
            for fold in [1, 2, 3]:
                rec = folds[f"{name}/fold{fold}"]
                train = fit[fit.id.isin(rec["train_ids"])].sort_values("id")
                test = fit[fit.id.isin(rec["test_ids"])].sort_values("id")
                check(f"38/19 spatial isolation/{name}/{fold}", len(train) == 38 and len(test) == 19 and not set(train.id) & set(test.id) and set(test.id) == set(fit[fit.fold == fold].id))
                if rec["spec"]["kind"] == "weighted_L1":
                    diagnostic = rec["diagnostic"]
                    q25 = protocol["weighted_L1"]["q25_km2"]
                    denominator = float((train.y+q25).mean())
                    weights = pd.DataFrame(diagnostic["weights"]).sort_values("id")
                    check(f"training-only weight normalization/{name}/{fold}", set(diagnostic["normalization_ids"]) == set(train.id) and abs(diagnostic["normalization_mean_km2"]-denominator) < 1e-12 and np.max(abs(weights.weight.to_numpy()-(train.y.to_numpy()+q25)/denominator)) < 1e-12)
                if rec["spec"]["kind"] == "half_oldL1_map":
                    reference = old_folds[f"original_regional_L1/fold{fold}"]["parameters"]
                    check(f"halfOldCal uses38-refit coefficients/{fold}", max(abs(rec["spec"]["parameters"][r][j]-reference[r][j]) for r in ["east", "west"] for j in range(2)) < 1e-12)
                prediction = study.predict(test, rec["spec"])
                saved_prediction = z[z.fold == fold].sort_values("id").A_est_km2.to_numpy()
                check(f"OOF saved coefficients reproduce predictions/{name}/{fold}", np.max(abs(prediction-saved_prediction)) < 1e-10)
    check("13candidate OOF selects frozen winner", sorted(scores)[0][3] == frozen["selected"], frozen["selected"])
    final = pd.read_csv(ROOT / "all13_final_per_tile.csv")
    metrics = pd.read_csv(ROOT / "all13_final_metrics.csv")
    for key, z in final.groupby(["phase", "candidate"]):
        expected_count = {"development":110, "historical":157}[key[0]]
        check("complete finaltile IDs/"+str(key), len(z) == z.id.nunique() == expected_count)
        table = z.rename(columns=dict(A_map_km2="x", A_RF_km2="RF", A_ref_km2="y", S_km2="S"))
        prediction = study.predict(table, frozen["candidates"][key[1]])
        check("frozen spec reproduces final predictions/"+str(key), np.max(abs(prediction-z.A_est_km2.to_numpy())) < 1e-10)
        for region in ["all", "east", "west"]:
            u = z if region == "all" else z[z.region == region]
            error = u.A_est_km2-u.A_ref_km2
            row = metrics[(metrics.phase == key[0]) & (metrics.estimator == key[1]) & (metrics.region == region)].iloc[0]
            check("MAE/RAE/Bias arithmetic/"+str(key)+"/"+region, max(abs(abs(error).mean()-row.mae_km2), abs(error.mean()-row.signedBias_km2), abs(error.sum()-row.totalBias_km2), abs(abs(error).sum()/u.A_ref_km2.sum()-row.RAE)) < 1e-10)
    u = pd.read_csv(ROOT / "selected_uncertainty_per_tile.csv")
    s = pd.read_csv(ROOT / "selected_uncertainty_summary.csv")
    source = Path(protocol["source_root"])
    at_rt = json.loads((source / "data/EXPERIMENT_PROTOCOL.json").read_text())
    with np.load(ROOT / "selected_joint_area_draws.npz") as arrays:
        for phase in ["development", "historical"]:
            z = u[u.phase == phase].sort_values("id")
            draw = arrays[phase+"_selected"]
            check("2000selected draws and IDs/"+phase, draw.shape == (2000, len(z)) and np.array_equal(arrays[phase+"_ids"], z.id.to_numpy()))
            lower, upper = np.quantile(draw, [.05, .95], axis=0)
            check("saved envelope equals quantiles/"+phase, max(np.max(abs(lower-z.interval_lower_km2)), np.max(abs(upper-z.interval_upper_km2))) < 1e-10)
            grade = np.maximum(1+np.searchsorted(at_rt["area_thresholds_km2"], draw, side="right"), 1+np.searchsorted(at_rt["fraction_thresholds"], draw/z.S.to_numpy()[None], side="right"))
            for level in [1, 2, 3, 4]:
                check(f"grade frequencies/{phase}/{level}", np.max(abs((grade == level).mean(0)-z[f"p_level{level}"].to_numpy())) < 1e-12)
            coverage = np.mean((lower <= z.y.to_numpy()) & (z.y.to_numpy() <= upper))
            row = s[(s.phase == phase) & (s.region == "all")].iloc[0]
            check("selected coverage from endpoints/"+phase, abs(coverage-row.area_interval_coverage) < 1e-12, float(coverage))
            with np.load(source / "cache" / f"{phase}_joint_area_draws.npz") as published:
                delta = float(np.max(abs(published["draws"]-arrays[phase+"_paired_original"])))
                check("published baseline draw parity/"+phase, delta < 1e-10, delta)
    # Descriptive shift accounting, with no new candidate or fitting.
    shift = []
    selected_spec = frozen["selected_spec"]
    tables = [("fit57", fit), ("residual57", res)]
    for phase in ["development", "historical"]:
        z = final[(final.phase == phase) & (final.candidate == frozen["selected"])].copy()
        tables.append((phase, z.rename(columns=dict(A_ref_km2="y", S_km2="S", A_map_km2="x", A_RF_km2="RF"))))
    for role, table in tables:
        predicted = study.predict(table, selected_spec)
        for region in ["all", "east", "west"]:
            mask = np.ones(len(table), bool) if region == "all" else (table.region == region).to_numpy()
            shift.append(dict(role=role, region=region, tiles=int(mask.sum()),
                              mean_map_km2=float(table.x.to_numpy()[mask].mean()),
                              mean_reference_km2=float(table.y.to_numpy()[mask].mean()),
                              mean_support_km2=float(table.S.to_numpy()[mask].mean()),
                              selected_mean_prediction_km2=float(predicted[mask].mean()),
                              selected_mean_Bias_km2=float((predicted-table.y.to_numpy())[mask].mean())))
    pd.DataFrame(shift).to_csv(ROOT / "distribution_shift.csv", index=False)
    result = dict(passed=all(c["passed"] for c in checks), checks=checks,
                  selected=frozen["selected"], no_more_recipes=True,
                  paired_seed=protocol["uncertainty"]["seed"],
                  all13_scores_sorted=[dict(score=a, mae=b, parameters=c, candidate=d) for a,b,c,d in sorted(scores)])
    (ROOT / "INDEPENDENT_VERIFICATION.json").write_text(json.dumps(result, indent=2), encoding="utf-8")
    print(json.dumps(dict(passed=result["passed"], checks=len(checks), selected=frozen["selected"])))


if __name__ == "__main__":
    main()

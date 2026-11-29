"""Evaluate five pre-existing scalar policies, without refitting/reselection."""
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.io import savemat

import run_phase2 as phase2

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "policy_evaluation"


def main():
    assert not (OUT / "COMPLETE.json").exists(), "Completed policy evidence protected"
    OUT.mkdir(exist_ok=True)
    policy_path = ROOT / "REPORTING_POLICY.json"
    policy = json.loads(policy_path.read_text())
    frozen_path = ROOT / "FROZEN_SELECTION.json"
    freeze_hash = phase2.sha(frozen_path)
    assert freeze_hash == policy["phase2_frozen_selection_sha256"]
    frozen = json.loads(frozen_path.read_text())
    p = phase2.protocol(); source = Path(p["source_root"])
    p["uncertainty"]["seed"] = policy["uncertainty"]["seed"]
    p["uncertainty"]["draws"] = policy["uncertainty"]["draws"]
    boundaries = json.loads((source / "data/EXPERIMENT_PROTOCOL.json").read_text())
    names = policy["comparators"]
    assert all(name in frozen["candidates"] for name in names)
    residual = pd.read_csv(ROOT / "residual_only_scalar_inputs.csv").sort_values("id").reset_index(drop=True)
    assert len(residual) == 57
    scalar_records, units, intervals, summaries, choices, draws, parity = [], [], [], [], [], {}, []
    bundle = dict(estimator_ids=np.array(names, dtype=object),
                  area_thresholds_km2=np.asarray(boundaries["area_thresholds_km2"]),
                  fraction_thresholds=np.asarray(boundaries["fraction_thresholds"]),
                  uncertainty_seed=20261128, uncertainty_draws=2000,
                  policy_formula="A_fixedhalf=0.5*A_RFhard+0.5*A_Gridhard; scalar only",
                  policy_status="Post-audit descriptive development-focused alternative, not OOF winner",
                  pixel_map="Original frozen Grid_area; unchanged")
    source_hashes = {str(path.resolve()):phase2.sha(path) for path in [policy_path, frozen_path, Path(__file__),
                     ROOT / "run_phase2.py", phase2.PHASE1 / "run_scalar_study.py", ROOT / "residual_only_scalar_inputs.csv",
                     source / "data/EXPERIMENT_PROTOCOL.json"]}
    for stage in ["development", "historical"]:
        path = source / "data" / f"{stage}_area_units.csv"
        source_hashes[str(path.resolve())] = phase2.sha(path)
        original = pd.read_csv(path).sort_values("id").reset_index(drop=True)
        table = original.rename(columns=dict(A_ref_km2="y", S_km2="S", A_map_hard_km2="x", A_RF22_hard_km2="RF"))
        predictions, lower, upper, point, modal, prob, flags, draw_matrices = [], [], [], [], [], [], [], []
        for name in names:
            spec = frozen["candidates"][name]
            prediction = phase2.predict(table, spec)
            scalar_records += phase2.v1.metrics(table, prediction, name, stage)
            result, summary, draw, block = phase2.v1.uncertainty(
                table, prediction, residual, phase2.predict(residual, spec), name, stage, p, boundaries)
            intervals.append(result); summaries += summary; choices += block
            predictions.append(prediction); lower.append(result.interval_lower_km2.to_numpy())
            upper.append(result.interval_upper_km2.to_numpy()); point.append(result.point_grade.to_numpy())
            modal.append(result.modal_grade.to_numpy()); prob.append(result[[f"p_level{k}" for k in [1,2,3,4]]].to_numpy())
            flags.append(result.boundary_unstable.to_numpy()); draw_matrices.append(draw)
            for row, estimate in zip(table.itertuples(), prediction):
                units.append(dict(phase=stage, estimator=name, id=row.id, region=row.region, A_ref_km2=row.y,
                                  S_km2=row.S, A_map_km2=row.x, A_RF_km2=row.RF, A_est_km2=float(estimate),
                                  signed_error_km2=float(estimate-row.y), absolute_error_km2=float(abs(estimate-row.y))))
            if name == "original_regional_L1":
                published_path = source / "cache" / f"{stage}_joint_area_draws.npz"
                source_hashes[str(published_path.resolve())] = phase2.sha(published_path)
                with np.load(published_path, allow_pickle=False) as z:
                    delta = float(np.max(abs(z["draws"]-draw)))
                record = dict(phase=stage, maximum_draw_difference_km2=delta,
                              modal_exact=bool(np.array_equal(result.modal_grade, original.modal_grade)),
                              coverage_flags_exact=bool(np.array_equal(result.area_interval_covered, original.area_interval_covered)))
                assert delta < 1e-10 and record["modal_exact"] and record["coverage_flags_exact"]
                parity.append(record)
        bundle[stage+"_ids"] = table.id.to_numpy()
        bundle[stage+"_region"] = table.region.to_numpy(dtype=object)
        bundle[stage+"_reference_km2"] = table.y.to_numpy()
        bundle[stage+"_support_km2"] = table.S.to_numpy()
        bundle[stage+"_estimates_km2"] = np.stack(predictions, axis=1)
        bundle[stage+"_interval_lower_km2"] = np.stack(lower, axis=1)
        bundle[stage+"_interval_upper_km2"] = np.stack(upper, axis=1)
        bundle[stage+"_point_grade"] = np.stack(point, axis=1)
        bundle[stage+"_modal_grade"] = np.stack(modal, axis=1)
        bundle[stage+"_grade_probabilities"] = np.stack(prob, axis=1)
        bundle[stage+"_review_flag"] = np.stack(flags, axis=1)
        draws[stage] = np.stack(draw_matrices, axis=2)
        draws[stage+"_ids"] = table.id.to_numpy()
    metric_frame = pd.DataFrame(scalar_records)
    metric_frame.to_csv(OUT / "scalar_metrics.csv", index=False)
    pd.DataFrame(units).to_csv(OUT / "scalar_per_tile.csv", index=False)
    pd.concat(intervals, ignore_index=True).to_csv(OUT / "uncertainty_per_tile.csv", index=False)
    pd.DataFrame(summaries).to_csv(OUT / "uncertainty_summary.csv", index=False)
    pd.DataFrame(choices).to_csv(OUT / "residual_block_choices.csv", index=False)
    np.savez_compressed(OUT / "joint_area_draws.npz", estimator_ids=np.asarray(names, dtype="U"), **draws)
    savemat(OUT / "policy_plot_bundle.mat", bundle, do_compression=True)
    comparisons = []
    for stage in ["development", "historical"]:
        group = metric_frame[(metric_frame.phase == stage) & (metric_frame.region == "all")].set_index("estimator")
        policy_row = group.loc[policy["candidate_id"]]
        for reference in ["anchor_RF", "anchor_raw_map", "original_regional_L1", "regional_zero_sum_bounded"]:
            base = group.loc[reference]
            comparisons.append(dict(phase=stage, policy=policy["candidate_id"], reference=reference,
                                    MAE_reduction_fraction=float(1-policy_row.mae_km2/base.mae_km2),
                                    absolute_Bias_reduction_fraction=float(1-abs(policy_row.signedBias_km2)/abs(base.signedBias_km2)),
                                    MAE_change_km2=float(policy_row.mae_km2-base.mae_km2),
                                    signed_Bias_change_km2=float(policy_row.signedBias_km2-base.signedBias_km2),
                                    total_Bias_change_km2=float(policy_row.totalBias_km2-base.totalBias_km2)))
    comp = pd.DataFrame(comparisons); comp.to_csv(OUT / "policy_relative_comparisons.csv", index=False)
    phase2.save(OUT / "PUBLISHED_SAMPLER_PARITY.json", parity)
    assert phase2.sha(frozen_path) == freeze_hash
    assert all(phase2.sha(path) == value for path, value in source_hashes.items())
    phase2.save(OUT / "SOURCE_HASHES.json", source_hashes)
    notes(metric_frame, pd.DataFrame(summaries), comp, names, policy)
    phase2.save(OUT / "COMPLETE.json", dict(complete=True, reporting_only=True, selected_OOF_winner_unchanged=frozen["selected"],
                                            frozen_selection_sha256=freeze_hash, comparators=names, seed=20261128,
                                            draws_per_estimator_per_set=2000, no_fitting=True))
    print(comp.to_string(index=False))


def notes(metrics, uncertainty, comparisons, names, policy):
    lines = ["# Fixed half RF/map total: reporting-policy evaluation", "", policy["status"],
             policy["authorization"], "", "No candidate, coefficient, OOF winner or pixel map changed. All five area estimators use the same original data/support and the same seed20261128 block/bank sampling indices.", "",
             "|Set|Estimator|MAE km²|RAE %|Mean Bias km²|Total Bias km²|Coverage %|Width km²|Point grade %|Modal grade %|Review %|",
             "|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|"]
    for phase in ["development", "historical"]:
        for name in names:
            r = metrics[(metrics.phase == phase) & (metrics.region == "all") & (metrics.estimator == name)].iloc[0]
            u = uncertainty[(uncertainty.phase == phase) & (uncertainty.region == "all") & (uncertainty.estimator == name)].iloc[0]
            lines.append(f"|{phase}|{name}|{r.mae_km2:.8f}|{100*r.RAE:.4f}|{r.signedBias_km2:+.8f}|{r.totalBias_km2:+.8f}|{100*u.area_interval_coverage:.2f}|{u.area_interval_mean_width_km2:.6f}|{100*u.point_grade_accuracy:.2f}|{100*u.modal_grade_accuracy:.2f}|{100*u.boundary_unstable_fraction:.2f}|")
    lines += ["", "## Exact policy comparisons", ""]
    for row in comparisons.itertuples():
        lines.append(f"- {row.phase} vs {row.reference}: MAE reduction {100*row.MAE_reduction_fraction:+.8f}%; absolute-Bias reduction {100*row.absolute_Bias_reduction_fraction:+.8f}%; mean signed-Bias change {row.signed_Bias_change_km2:+.10f} km²; total-Bias change {row.total_Bias_change_km2:+.10f} km².")
    lines += ["", "Percent changes in historical absolute Bias relative to originalcal are numerically large because its baseline Bias is near zero; use the signed and absolute km² differences for interpretation. Any emphasis on the half policy is a transparent development-focused design preference after audit, not an OOF-selected result or fresh blind evidence. Its historical MAE/Bias cost remains in the table.",
              "", "Nominal90% residual envelopes have no coverage guarantee. Four-grade outputs are relative tile-extent categories from unchanged551training thresholds, not depth/severity observations. The original Grid-area map IoU remains unchanged; averaging two area totals does not create a new segmentation mask.",
              "", "## MATLAB/CSV interface", "", "`policy_plot_bundle.mat`: `estimator_ids` gives the five column names. For each development/historical prefix, arrays are IDs, region, reference/support (N), estimates/lower/upper/point/modal/review (N×5), and grade_probabilities (N×5×4). `joint_area_draws.npz` stores each phase as2000×N×5 with matching IDs and estimator order. The long CSVs provide identical inspectable data without NumPy.",
              "", "Reproduce in a fresh policy output location: `python evaluate_reporting_policy.py`; completed evidence is protected. Original PhaseI/PhaseII grades, uncertainty outputs, manuscripts and source data remain untouched."]
    (OUT / "README.md").write_text("\n".join(lines)+"\n", encoding="utf-8")


if __name__ == "__main__":
    main()

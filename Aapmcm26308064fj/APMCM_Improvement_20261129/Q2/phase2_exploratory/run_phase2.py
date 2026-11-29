"""Post-audit exploratory scalar extension; protocol fixed before new fits.

python run_phase2.py select
python run_phase2.py evaluate
Depends on the unchanged Phase I runner for LP anchors/area summaries/sampler.
"""
import argparse
import hashlib
import json
import sys
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import linprog

ROOT = Path(__file__).resolve().parent
PHASE1 = ROOT.parent
sys.path.insert(0, str(PHASE1))
import run_scalar_study as v1


def sha(path):
    return v1.sha(path)


def save(path, value):
    v1.js(path, value)


def log(*parts):
    text = " ".join(str(p) for p in parts)
    print(text, flush=True)
    with (ROOT / "run_log.txt").open("a", encoding="utf-8") as f:
        f.write(datetime.now().astimezone().isoformat() + " " + text + "\n")


def protocol():
    path = ROOT / "PROTOCOL.json"
    assert sha(path) == (ROOT / "PROTOCOL.sha256").read_text().split()[0]
    p = json.loads(path.read_text())
    amendment_path = ROOT / "UNCERTAINTY_AMENDMENT.json"
    amendment = json.loads(amendment_path.read_text())
    assert sha(amendment_path) == (ROOT / "UNCERTAINTY_AMENDMENT.sha256").read_text().split()[0]
    assert amendment["base_protocol_sha256"] == sha(path)
    p["uncertainty"]["seed"] = amendment["uncertainty_seed"]
    return p


def add_rf(table, source):
    table = table.copy().sort_values("id").reset_index(drop=True)
    with np.load(source / "cache/calibration.npz", allow_pickle=False) as z:
        lookup = {int(x): i for i, x in enumerate(z["ids"])}
        ix = np.array([lookup[int(x)] for x in table.id])
        assert np.array_equal(z["region"][ix], table.region.to_numpy())
        table["RF"] = (z["w"][ix, :, None]*((z["rf"][ix] > .5) & z["v"][ix])).sum((1, 2))
    return table


def weighted_fit(table, regional, q25):
    weight_denominator = float(np.mean(table.y.to_numpy()+q25))
    weights = (table.y.to_numpy()+q25)/weight_denominator
    parameters, diagnostics = {}, []
    for region in ["east", "west"] if regional else ["all"]:
        mask = np.ones(len(table), bool) if region == "all" else (table.region == region).to_numpy()
        z = table.loc[mask]
        x, y, support = z.x.to_numpy(), z.y.to_numpy(), z.S.to_numpy()
        D = np.column_stack([x, support]); n = len(z)
        cost = np.r_[0., 0., weights[mask]]
        A = np.r_[np.c_[D, -np.eye(n)], np.c_[-D, -np.eye(n)]]
        b = np.r_[y, -y]
        solution = linprog(cost, A_ub=A, b_ub=b,
                           bounds=[(0., 3.), (-.2, .2)]+[(0., None)]*n, method="highs")
        if not solution.success:
            raise RuntimeError(region+": "+solution.message)
        parameters[region] = solution.x[:2].tolist()
        diagnostics.append(dict(region=region, rows=n, objective=float(solution.fun), status=int(solution.status)))
    return parameters, dict(normalization_mean_km2=weight_denominator,
                            normalization_ids=table.id.tolist(), weight_mean=float(weights.mean()),
                            weights=[dict(id=int(i), weight=float(w)) for i, w in zip(table.id, weights)],
                            groups=diagnostics)


def predict(table, spec):
    kind = spec["kind"]
    if kind in ["carried_affine", "weighted_L1"]:
        return v1.apply(table, spec["parameters"])
    if kind == "raw_map":
        return table.x.to_numpy()
    if kind == "RF":
        return table.RF.to_numpy()
    if kind == "half_RF_map":
        return .5*table.RF.to_numpy()+.5*table.x.to_numpy()
    if kind == "half_oldL1_map":
        return .5*v1.apply(table, spec["parameters"])+.5*table.x.to_numpy()
    raise ValueError(kind)


def score(table, prediction, name):
    records = v1.metrics(table, prediction, name, "fit_spatial_OOF")
    value = records[0]["mae_km2"]+.5*abs(records[0]["signedBias_km2"])+.5*np.mean([abs(r["signedBias_km2"]) for r in records[1:]])
    records[0]["selection_score"] = float(value)
    return records


def select(source):
    assert not (ROOT / "FROZEN_SELECTION.json").exists(), "Completed selection protected"
    p = protocol()
    log("PhaseII SELECT; audit-follow-up exploratory; no new external-candidate results parsed")
    original = v1.config(source)
    old = json.loads((PHASE1 / "FROZEN_SELECTION.json").read_text())
    old_protocol = json.loads((PHASE1 / "PROTOCOL.json").read_text())
    assert sha(PHASE1 / "FROZEN_SELECTION.json") == (PHASE1 / "FROZEN_SELECTION.sha256").read_text().split()[0]
    original_protocol = json.loads((source / "data/EXPERIMENT_PROTOCOL.json").read_text())
    q25 = p["weighted_L1"]["q25_km2"]
    assert abs(q25-original_protocol["area_thresholds_km2"][0]) < 1e-10
    table = add_rf(pd.read_csv(PHASE1 / "fusion_fit_scalar_inputs.csv"), source)
    table.to_csv(ROOT / "fusion_fit_scalar_inputs.csv", index=False)
    old_oof = pd.read_csv(PHASE1 / "oof_per_tile.csv")
    old_summary = pd.read_csv(PHASE1 / "oof_candidate_summary.csv")
    specs = {name:dict(kind="carried_affine", parameters=pars,
                       stage="PhaseI_carried", parameter_count=next(c["parameters"] for c in old_protocol["candidates"] if c["id"] == name))
             for name, pars in old["candidates"].items()}
    oof_records, summary_records, new_records, weight_records, failures, fold_parameters = [], [], [], [], [], {}
    eligible = set(specs)
    for name, spec in specs.items():
        z = old_oof[old_oof.candidate == name].sort_values("id")
        assert z.id.tolist() == table.id.tolist()
        summary = score(table, z.A_est_km2.to_numpy(), name)
        reference = old_summary[(old_summary.estimator == name) & (old_summary.region == "all")].iloc[0]
        assert abs(summary[0]["selection_score"]-reference.selection_score) < 1e-12
        summary[0]["parameters"] = spec["parameter_count"]
        summary_records += summary
        oof_records += z.assign(stage="PhaseI_carried").to_dict("records")
    old_candidate = next(c for c in old_protocol["candidates"] if c["id"] == "original_regional_L1")
    for candidate in p["new_candidates"]:
        name = candidate["id"]
        try:
            predictions = np.full(57, np.nan)
            for fold in [1, 2, 3]:
                stage = f"fold{fold}"
                train = table[table.fold != fold]; test = table[table.fold == fold]
                assert (len(train), len(test)) == (38, 19)
                spec = dict(kind=candidate["kind"], parameter_count=candidate["parameters"], stage="PhaseII_exploratory")
                diagnostic = None
                if spec["kind"] == "weighted_L1":
                    spec["parameters"], diagnostic = weighted_fit(train, candidate["regional"], q25)
                    for row in diagnostic["weights"]:
                        weight_records.append(dict(candidate=name, fold=fold, stage="OOF_training", **row,
                                                   normalization_mean_km2=diagnostic["normalization_mean_km2"]))
                elif spec["kind"] == "half_oldL1_map":
                    spec["parameters"], diagnostic = v1.fit(train, old_candidate)
                pred = predict(test, spec); predictions[table.fold == fold] = pred
                fold_parameters[name+"/"+stage] = dict(spec=spec, diagnostic=diagnostic,
                                                       train_ids=train.id.tolist(), test_ids=test.id.tolist())
                for row, value in zip(test.itertuples(), pred):
                    new_records.append(dict(candidate=name, id=row.id, region=row.region, block=row.spatial_block,
                                            fold=fold, A_map_km2=row.x, A_ref_km2=row.y, S_km2=row.S,
                                            A_est_km2=float(value), signed_error_km2=float(value-row.y), stage="PhaseII_exploratory"))
            assert np.isfinite(predictions).all()
            records = score(table, predictions, name); records[0]["parameters"] = candidate["parameters"]
            summary_records += records
            stage = "full_fit57"
            full_spec = dict(kind=candidate["kind"], parameter_count=candidate["parameters"], stage="PhaseII_exploratory")
            if candidate["kind"] == "weighted_L1":
                full_spec["parameters"], diagnostic = weighted_fit(table, candidate["regional"], q25)
                full_spec["fit_diagnostic"] = diagnostic
                for row in diagnostic["weights"]:
                    weight_records.append(dict(candidate=name, fold=0, stage="full_fit57", **row,
                                               normalization_mean_km2=diagnostic["normalization_mean_km2"]))
            elif candidate["kind"] == "half_oldL1_map":
                # External anchor uses exact pre-existing57-fit coefficients.
                full_spec["parameters"] = original["area_estimator"]["params"]
            specs[name] = full_spec; eligible.add(name)
            log("new OOF", name, "score", records[0]["selection_score"], "MAE", records[0]["mae_km2"], "Bias", records[0]["signedBias_km2"])
        except Exception as exc:
            failures.append(dict(candidate=name, stage=stage, error=str(exc)))
            log("FAILED", name, stage, str(exc))
    oof_records += new_records
    pd.DataFrame(new_records).to_csv(ROOT / "new_oof_per_tile.csv", index=False)
    pd.DataFrame(oof_records).to_csv(ROOT / "all13_oof_per_tile.csv", index=False)
    pd.DataFrame(weight_records).to_csv(ROOT / "fit_inputs_and_weights.csv", index=False)
    summary = pd.DataFrame(summary_records); summary["eligible"] = summary.estimator.isin(eligible)
    summary.to_csv(ROOT / "all13_oof_candidate_summary.csv", index=False)
    pooled = summary[(summary.region == "all") & summary.eligible].copy()
    pooled["score_rounded"] = pooled.selection_score.round(12)
    winner = pooled.sort_values(["score_rounded", "mae_km2", "parameters", "estimator"]).iloc[0].estimator
    save(ROOT / "candidate_specs.json", specs); save(ROOT / "new_fold_parameters.json", fold_parameters)
    save(ROOT / "candidate_failures.json", failures)
    paths = [ROOT / "PROTOCOL.json", ROOT / "UNCERTAINTY_AMENDMENT.json", Path(__file__), PHASE1 / "run_scalar_study.py", PHASE1 / "FROZEN_SELECTION.json",
             PHASE1 / "oof_per_tile.csv", PHASE1 / "fusion_fit_scalar_inputs.csv", PHASE1 / "PROTOCOL.json",
             source / "data/EXPERIMENT_PROTOCOL.json", source / "results/FROZEN_SELECTION.json", source / "cache/calibration.npz"]
    frozen = dict(selected=winner, selected_spec=specs[winner], candidates=specs,
                  protocol_sha256=sha(ROOT / "PROTOCOL.json"), source_hashes={str(p.resolve()):sha(p) for p in paths},
                  selection_records=pooled.fillna(0).to_dict("records"),
                  disclosure=p["disclosure"], uncertainty_seed=p["uncertainty"]["seed"],
                  created_at=datetime.now().astimezone().isoformat(),
                  new_external_comparison_performed=False, no_further_recipes=True)
    save(ROOT / "FROZEN_SELECTION.json", frozen)
    (ROOT / "FROZEN_SELECTION.sha256").write_text(sha(ROOT / "FROZEN_SELECTION.json")+"  FROZEN_SELECTION.json\n")
    log("FROZEN", winner, "sha256", sha(ROOT / "FROZEN_SELECTION.json"), "before new dev/historical candidate evaluation")


def evaluate(source):
    p = protocol(); frozen_path = ROOT / "FROZEN_SELECTION.json"
    assert frozen_path.exists() and not (ROOT / "COMPLETE.json").exists()
    frozen_hash = sha(frozen_path); assert frozen_hash == (ROOT / "FROZEN_SELECTION.sha256").read_text().split()[0]
    frozen = json.loads(frozen_path.read_text())
    assert all(sha(path) == value for path, value in frozen["source_hashes"].items())
    log("Evaluate13 fixed candidates after freeze", frozen_hash, "selected", frozen["selected"])
    residual = add_rf(pd.read_csv(PHASE1 / "residual_only_scalar_inputs.csv"), source)
    residual.to_csv(ROOT / "residual_only_scalar_inputs.csv", index=False)
    boundaries = json.loads((source / "data/EXPERIMENT_PROTOCOL.json").read_text())
    all_metrics, all_units, u_records, u_summaries, draws_out, block_choices = [], [], [], [], {}, []
    baseline_records, baseline_summaries, parity_records = [], [], []
    hashes = dict(frozen["source_hashes"])
    for phase in ["development", "historical"]:
        path = source / "data" / f"{phase}_area_units.csv"; hashes[str(path.resolve())] = sha(path)
        table = pd.read_csv(path).sort_values("id").reset_index(drop=True).rename(columns=dict(A_ref_km2="y", S_km2="S", A_map_hard_km2="x", A_RF22_hard_km2="RF"))
        assert len(table) == {"development":110, "historical":157}[phase] and table.id.is_unique
        for name, spec in frozen["candidates"].items():
            pred = predict(table, spec)
            all_metrics += v1.metrics(table, pred, name, phase,
                                      dict(stage=spec["stage"], selected_by_fit_OOF=name == frozen["selected"], exploratory=True))
            for row, value in zip(table.itertuples(), pred):
                all_units.append(dict(phase=phase, candidate=name, stage=spec["stage"], id=row.id, region=row.region,
                                      A_ref_km2=row.y, S_km2=row.S, A_map_km2=row.x, A_RF_km2=row.RF,
                                      A_est_km2=float(value), signed_error_km2=float(value-row.y), absolute_error_km2=float(abs(value-row.y))))
            if name == frozen["selected"]:
                result, summary, draws, choices = v1.uncertainty(table, pred, residual, predict(residual, spec), name, phase, p, boundaries)
                u_records.append(result); u_summaries += summary; block_choices += choices
                draws_out[phase+"_selected"] = draws; draws_out[phase+"_ids"] = table.id.to_numpy()
        original_spec = frozen["candidates"]["original_regional_L1"]
        base_result, base_summary, base_draws, base_choices = v1.uncertainty(
            table, predict(table, original_spec), residual, predict(residual, original_spec),
            "original_regional_L1", phase, p, boundaries)
        baseline_records.append(base_result); baseline_summaries += base_summary
        published_draw_path = source / "cache" / f"{phase}_joint_area_draws.npz"
        hashes[str(published_draw_path.resolve())] = sha(published_draw_path)
        with np.load(published_draw_path, allow_pickle=False) as published:
            assert np.array_equal(published["ids"], table.id.to_numpy())
            max_draw_diff = float(np.max(abs(published["draws"]-base_draws)))
        old_units = pd.read_csv(path).sort_values("id").reset_index(drop=True)
        parity = dict(phase=phase, seed=p["uncertainty"]["seed"], maximum_draw_abs_difference_km2=max_draw_diff,
                      modal_grade_exact=bool(np.array_equal(base_result.modal_grade, old_units.modal_grade)),
                      coverage_flags_exact=bool(np.array_equal(base_result.area_interval_covered, old_units.area_interval_covered)))
        assert max_draw_diff < 1e-10 and parity["modal_grade_exact"] and parity["coverage_flags_exact"], "Published uncertainty sampler parity failed"
        parity_records.append(parity); draws_out[phase+"_paired_original"] = base_draws
    metrics = pd.DataFrame(all_metrics); metrics.to_csv(ROOT / "all13_final_metrics.csv", index=False)
    pd.DataFrame(all_units).to_csv(ROOT / "all13_final_per_tile.csv", index=False)
    plot = metrics.copy()
    for phase in ["development", "historical"]:
        for region in ["all", "east", "west"]:
            mask = (plot.phase == phase) & (plot.region == region)
            old = plot[mask & (plot.estimator == "original_regional_L1")].iloc[0]
            plot.loc[mask, "MAE_change_vs_original_km2"] = plot.loc[mask, "mae_km2"]-old.mae_km2
            plot.loc[mask, "absBias_change_vs_original_km2"] = plot.loc[mask, "signedBias_km2"].abs()-abs(old.signedBias_km2)
    plot.to_csv(ROOT / "plot_comparison.csv", index=False)
    pd.concat(u_records, ignore_index=True).to_csv(ROOT / "selected_uncertainty_per_tile.csv", index=False)
    pd.DataFrame(u_summaries).to_csv(ROOT / "selected_uncertainty_summary.csv", index=False)
    pd.DataFrame(block_choices).to_csv(ROOT / "selected_residual_block_choices.csv", index=False)
    pd.concat(baseline_records, ignore_index=True).to_csv(ROOT / "paired_baseline_uncertainty_per_tile.csv", index=False)
    pd.DataFrame(baseline_summaries).to_csv(ROOT / "paired_baseline_uncertainty_summary.csv", index=False)
    save(ROOT / "PUBLISHED_SAMPLER_PARITY.json", parity_records)
    np.savez_compressed(ROOT / "selected_joint_area_draws.npz", **draws_out)
    previous = pd.read_csv(PHASE1 / "uncertainty_summary.csv")
    previous.to_csv(ROOT / "published_and_phase1_uncertainty_reference.csv", index=False)
    assert sha(frozen_path) == frozen_hash
    assert all(sha(path) == value for path, value in hashes.items())
    save(ROOT / "SOURCE_HASHES.json", hashes)
    report(metrics, pd.DataFrame(u_summaries), frozen)
    save(ROOT / "COMPLETE.json", dict(complete=True, selected=frozen["selected"], freeze_sha256=frozen_hash,
                                       original_sources_unchanged=True, exploratory=True, no_more_recipes=True,
                                       created_at=datetime.now().astimezone().isoformat()))
    log("COMPLETE, no further recipe expansion", frozen["selected"])


def report(metrics, uncertainty, frozen):
    selected = frozen["selected"]
    lines = ["# Phase II: audit-follow-up exploratory scalar study", "", frozen["disclosure"], "",
             f"Joint13-candidate fitting-only spatial OOF winner: **{selected}**.",
             "The same57 fitting tiles and three38/19 column folds determine selection. Previous pixel-fusion selection already used development data; this study does not erase that dependence.", "",
             "|Set|Estimator|MAE km²|RAE %|Bias km²/tile|TotalBias km²|", "|---|---|---:|---:|---:|---:|"]
    verdicts = []
    for phase in ["development", "historical"]:
        for name in dict.fromkeys(["anchor_RF", "anchor_raw_map", "original_regional_L1", "regional_zero_sum_bounded", "anchor_half_RF_map", "anchor_half_oldL1_map", selected]):
            r = metrics[(metrics.phase == phase) & (metrics.region == "all") & (metrics.estimator == name)].iloc[0]
            lines.append(f"|{phase}|{name}|{r.mae_km2:.8f}|{r.RAE*100:.4f}|{r.signedBias_km2:+.8f}|{r.totalBias_km2:+.8f}|")
        base = metrics[(metrics.phase == phase) & (metrics.region == "all") & (metrics.estimator == "original_regional_L1")].iloc[0]
        chosen = metrics[(metrics.phase == phase) & (metrics.region == "all") & (metrics.estimator == selected)].iloc[0]
        verdict = "both MAE and absolute Bias improve" if chosen.mae_km2 < base.mae_km2 and abs(chosen.signedBias_km2) < abs(base.signedBias_km2) else "no simultaneous MAE/absolute-Bias improvement"
        verdicts.append(f"{phase}: {verdict}; selected MAE change {chosen.mae_km2-base.mae_km2:+.8f}, absolute-Bias change {abs(chosen.signedBias_km2)-abs(base.signedBias_km2):+.8f} km²/tile.")
        log("frozen result", phase, selected, "MAE", chosen.mae_km2, "Bias", chosen.signedBias_km2, verdict)
    lines += ["", *verdicts, "", "## Selected residual envelopes", "", "|Set|Coverage %|Width km²|Point grade %|Modal grade %|Review %|", "|---|---:|---:|---:|---:|---:|"]
    for row in uncertainty[uncertainty.region == "all"].itertuples():
        lines.append(f"|{row.phase}|{100*row.area_interval_coverage:.2f}|{row.area_interval_mean_width_km2:.6f}|{100*row.point_grade_accuracy:.2f}|{100*row.modal_grade_accuracy:.2f}|{100*row.boundary_unstable_fraction:.2f}|")
    lines += ["", "Nominal central90% residual envelopes have no coverage guarantee. The selected estimator's residual bank uses only57 residual-only rows after freeze; its2000 draws and original551-based grade boundaries are saved. PhaseII uses published seed20261128 under the pre-run UNCERTAINTY_AMENDMENT. Original regionalL1 draws, modal grades and coverage flags are recomputed and checked against published outputs in PUBLISHED_SAMPLER_PARITY.json; PhaseI seed20261129 remains separately archived.",
              "", "## Reproduction", "", "```powershell", "python run_phase2.py select", "python run_phase2.py evaluate", "```",
              "The commands refuse to overwrite a completed decision/evaluation. For a fresh replay copy code and frozen protocol/sidecar into a fresh output location and use `--source-root`; retain the unchanged PhaseI dependency directory.",
              "", "`all13_oof_candidate_summary.csv` and `all13_oof_per_tile.csv` retain every fitting-only score/prediction. Fold parameter files and `fit_inputs_and_weights.csv` expose training-only normalization and oldcal refits. `all13_final_metrics.csv` and `all13_final_per_tile.csv` retain all frozen external results. `plot_comparison.csv` includes region scores and changes vs originalcal for MATLAB plotting. No development/historical result changes the winner.",
              "", "Raw-map/half-shrinkage policies may be discussed as explicit MAE/Bias design preferences if they do not win OOF; they must not be relabelled a successful OOF selection or a new segmentation improvement. Original model weights, fusion threshold/maps, published experiments and both original manuscripts remain unchanged. This phase is complete and no third recipe expansion follows."]
    (ROOT / "README.md").write_text("\n".join(lines)+"\n", encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=["select", "evaluate"])
    parser.add_argument("--source-root", type=Path, default=ROOT.parents[2] / "APMCM_Q2_Official")
    args = parser.parse_args()
    {"select":select, "evaluate":evaluate}[args.mode](args.source_root.resolve())

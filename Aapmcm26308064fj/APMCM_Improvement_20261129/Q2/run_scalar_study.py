"""Frozen-protocol scalar-only Q2 study, using existing map/label summaries.

python run_scalar_study.py select
python run_scalar_study.py evaluate
Selection reads only 57 fusion-fit rows. Evaluation requires the signed freeze.
No original output, model, image, interface or calibrator is modified.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import platform
import sys
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd
import scipy
from scipy.optimize import linprog

ROOT = Path(__file__).resolve().parent
REGIONS = ["east", "west"]


def sha(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def js(path, value):
    Path(path).write_text(json.dumps(value, indent=2, ensure_ascii=False,
                                     allow_nan=False), encoding="utf-8")


def log(*parts):
    text = " ".join(str(x) for x in parts)
    print(text, flush=True)
    with (ROOT / "run_log.txt").open("a", encoding="utf-8") as stream:
        stream.write(datetime.now().astimezone().isoformat() + " " + text + "\n")


def protocol():
    path = ROOT / "PROTOCOL.json"
    expected = (ROOT / "PROTOCOL.sha256").read_text().split()[0]
    assert sha(path) == expected, "Protocol bytes changed after freeze"
    return json.loads(path.read_text(encoding="utf-8"))


def config(source):
    return json.loads((source / "results/FROZEN_SELECTION.json").read_text(),
                      parse_constant=lambda _: None)


def apply(table, parameters):
    result = np.zeros(len(table), dtype=float)
    for region, (a, b) in parameters.items():
        mask = (table.region == region).to_numpy() if region != "all" else np.ones(len(table), bool)
        x = table.x.to_numpy()[mask]
        support = table.S.to_numpy()[mask]
        result[mask] = np.clip(a*x + b*support, 0, support)
    return result


def fit(table, candidate):
    parameters, diagnostics = {}, []
    groups = REGIONS if candidate["regional"] else ["all"]
    for group in groups:
        z = table[table.region == group] if group != "all" else table
        x, y, support = z.x.to_numpy(), z.y.to_numpy(), z.S.to_numpy()
        design = np.column_stack([x, support])
        n = len(z)
        use_penalty = candidate["penalty"] > 0
        variables = 2 + n + int(use_penalty)
        objective = np.r_[0., 0., np.ones(n), [candidate["penalty"]] if use_penalty else []]
        first = np.zeros((n, variables)); first[:, :2] = design; first[:, 2:2+n] = -np.eye(n)
        second = np.zeros((n, variables)); second[:, :2] = -design; second[:, 2:2+n] = -np.eye(n)
        A, b = [first, second], [y, -y]
        if candidate["bounded_fit"]:
            bounds_hi = np.zeros((n, variables)); bounds_hi[:, :2] = design
            A += [bounds_hi, -bounds_hi]; b += [support, np.zeros(n)]
        if use_penalty:
            agg = np.zeros((2, variables)); agg[0, :2] = design.sum(0); agg[1, :2] = -design.sum(0)
            agg[:, -1] = -1
            A.append(agg); b.append(np.array([y.sum(), -y.sum()]))
        equality = None
        equality_rhs = None
        if candidate["zero_sum"]:
            equality = np.zeros((1, variables)); equality[0, :2] = design.sum(0)
            equality_rhs = np.array([y.sum()])
        solution = linprog(objective, A_ub=np.vstack(A), b_ub=np.concatenate(b),
                           A_eq=equality, b_eq=equality_rhs,
                           bounds=[(0., 3.), (-.2, .2)] + [(0., None)]*(variables-2),
                           method="highs")
        if not solution.success:
            raise RuntimeError(f"{candidate['id']}/{group}: {solution.message}")
        parameters[group] = solution.x[:2].tolist()
        diagnostics.append(dict(region=group, rows=n, objective=float(solution.fun),
                                status=int(solution.status), message=solution.message,
                                max_fitting_bound_violation=float(max(0., np.max(-design@solution.x[:2]),
                                                                       np.max(design@solution.x[:2]-support)))))
    return parameters, diagnostics


def metrics(table, prediction, estimator, phase, extra=None):
    records = []
    for region in ["all"] + REGIONS:
        mask = np.ones(len(table), bool) if region == "all" else (table.region == region).to_numpy()
        y, pred = table.y.to_numpy()[mask], np.asarray(prediction)[mask]
        e = pred-y
        records.append(dict(phase=phase, estimator=estimator, region=region, tiles=len(y),
                            reference_sum_km2=float(y.sum()), prediction_sum_km2=float(pred.sum()),
                            mae_km2=float(np.mean(abs(e))), RAE=float(abs(e).sum()/y.sum()) if y.sum() else None,
                            signedBias_km2=float(e.mean()), totalBias_km2=float(e.sum()),
                            positive_tile_error_sum_km2=float(np.maximum(e, 0).sum()),
                            negative_tile_error_magnitude_km2=float(np.maximum(-e, 0).sum()),
                            overestimated_tiles=int((e > 0).sum()), underestimated_tiles=int((e < 0).sum()),
                            zero_reference_tiles=int((y == 0).sum()), **(extra or {})))
    return records


def selected_calibration(source, role, frozen, p):
    roles = pd.read_csv(source / "data/calibration_roles.csv")
    wanted = roles[roles.role == role].copy().sort_values("id")
    with np.load(source / "cache/calibration.npz", allow_pickle=False) as z:
        ids = z["ids"]
        lookup = {int(value): i for i, value in enumerate(ids)}
        ix = np.array([lookup[int(value)] for value in wanted.id])
        assert np.array_equal(z["region"][ix], wanted.region.to_numpy())
        # Only selected-role rows enter the area arithmetic. Compressed arrays
        # share a file; storage-level decompression is not statistical fitting.
        rf = z["rf"][ix]; area = z["area"][ix]
        q = rf + frozen["map"]["alpha"]*(area-rf)
        valid = z["v"][ix]; y = z["y"][ix]; w = z["w"][ix, :, None]
        wanted["x"] = (w*((q > frozen["map"]["threshold"]) & valid)).sum((1, 2))
        wanted["y"] = (w*(y & valid)).sum((1, 2))
        wanted["S"] = (w*valid).sum((1, 2))
    wanted["column"] = wanted.spatial_block.str.extract(r"column(\d+)")[0].astype(int)
    assert len(wanted) == 57 and wanted.id.is_unique
    if role == "fusion_fit":
        for region in REGIONS:
            columns = sorted(wanted.loc[wanted.region == region, "column"].unique())
            assert columns == p["spatial_cv"][region + "_columns"]
            for fold, column in enumerate(columns, start=1):
                wanted.loc[(wanted.region == region) & (wanted.column == column), "fold"] = fold
        wanted["fold"] = wanted.fold.astype(int)
    return wanted.reset_index(drop=True)


def source_hashes(source):
    paths = [source / "results/FROZEN_SELECTION.json", source / "data/EXPERIMENT_PROTOCOL.json",
             source / "data/calibration_roles.csv", source / "cache/calibration.npz",
             source / "python/run_q2.py", ROOT / "PROTOCOL.json", Path(__file__)]
    return {str(path.resolve()): sha(path) for path in paths}


def select(source):
    assert not (ROOT / "FROZEN_SELECTION.json").exists(), "Completed selection protected"
    p = protocol(); original = config(source)
    log("SELECT begin; development/historical tables not parsed", platform.python_version(),
        "numpy", np.__version__, "scipy", scipy.__version__)
    assert original["map"]["model"] == p["source_map"]["model"]
    table = selected_calibration(source, "fusion_fit", original, p)
    table.to_csv(ROOT / "fusion_fit_scalar_inputs.csv", index=False)
    membership = table[["id", "region", "spatial_block", "column", "role", "fold"]].copy()
    membership.to_csv(ROOT / "fit_and_fold_membership.csv", index=False)
    oof_rows, fold_rows, summaries, failure, coefficients = [], [], [], [], {}
    eligible = []
    for candidate in p["candidates"]:
        name = candidate["id"]
        try:
            oof = np.full(len(table), np.nan)
            for fold in range(1, 4):
                stage = f"OOF_fold{fold}"
                train = table[table.fold != fold]; test = table[table.fold == fold]
                assert (len(train), len(test)) == (38, 19)
                parameters, diagnostic = fit(train, candidate)
                pred = apply(test, parameters); oof[table.fold == fold] = pred
                fold_rows += metrics(test, pred, name, "fit_spatial_OOF", dict(fold=fold))
                for row, prediction in zip(test.itertuples(), pred):
                    oof_rows.append(dict(candidate=name, id=row.id, region=row.region, block=row.spatial_block,
                                         fold=fold, A_map_km2=row.x, A_ref_km2=row.y, S_km2=row.S,
                                         A_est_km2=float(prediction), signed_error_km2=float(prediction-row.y)))
                coefficients[f"{name}/fold{fold}"] = dict(parameters=parameters, diagnostic=diagnostic,
                                                          train_ids=train.id.tolist(), test_ids=test.id.tolist())
            assert np.isfinite(oof).all()
            summary = metrics(table, oof, name, "fit_spatial_OOF")
            score = summary[0]["mae_km2"] + .5*abs(summary[0]["signedBias_km2"]) + .5*np.mean([abs(x["signedBias_km2"]) for x in summary[1:]])
            summary[0].update(selection_score=float(score), parameters=candidate["parameters"])
            summaries += summary
            stage = "full_fit57"
            full_parameters, diagnostic = fit(table, candidate)
            if name == "original_regional_L1":
                parity = max(abs(full_parameters[r][j]-original["area_estimator"]["params"][r][j]) for r in REGIONS for j in range(2))
                log(name, "original solver coefficient delta", parity)
                # Existing anchor remains its original frozen implementation.
                full_parameters = original["area_estimator"]["params"]
            coefficients[name] = dict(parameters=full_parameters, diagnostic=diagnostic,
                                      full_fit_metrics=metrics(table, apply(table, full_parameters), name, "full_fit"))
            eligible.append(name)
            log("OOF", name, "score", score, "MAE", summary[0]["mae_km2"], "Bias", summary[0]["signedBias_km2"])
        except Exception as exc:
            failure.append(dict(candidate=name, stage=stage, error=str(exc)))
            log("FAILED candidate", name, str(exc))
    summary = pd.DataFrame(summaries)
    summary["eligible"] = summary.estimator.isin(eligible)
    pooled = summary[(summary.region == "all") & summary.eligible].copy()
    pooled["score_rounded"] = pooled.selection_score.round(12)
    winner = pooled.sort_values(["score_rounded", "mae_km2", "parameters", "estimator"]).iloc[0].estimator
    assert winner in coefficients
    pd.DataFrame(oof_rows).to_csv(ROOT / "oof_per_tile.csv", index=False)
    pd.DataFrame(fold_rows).to_csv(ROOT / "oof_per_fold.csv", index=False)
    summary.to_csv(ROOT / "oof_candidate_summary.csv", index=False)
    js(ROOT / "candidate_coefficients.json", coefficients)
    js(ROOT / "candidate_failures.json", failure)
    freeze = dict(protocol_sha256=sha(ROOT / "PROTOCOL.json"), source_hashes=source_hashes(source),
                  selected=winner, selected_parameters=coefficients[winner]["parameters"],
                  candidates={c["id"]: coefficients[c["id"]]["parameters"] for c in p["candidates"] if c["id"] in coefficients},
                  candidate_failures=failure, selection_data="57 fusion_fit only; spatial OOF",
                  selection_record=pooled.fillna(0).to_dict("records"),
                  created_at=datetime.now().astimezone().isoformat(),
                  original_map_unchanged=original["map"], original_coefficients=original["area_estimator"]["params"],
                  post_freeze_only=["development110", "historical157", "residual_only57"],
                  selection_can_change_after_evaluation=False)
    js(ROOT / "FROZEN_SELECTION.json", freeze)
    (ROOT / "FROZEN_SELECTION.sha256").write_text(sha(ROOT / "FROZEN_SELECTION.json") + "  FROZEN_SELECTION.json\n")
    log("FROZEN", winner, "sha256", sha(ROOT / "FROZEN_SELECTION.json"), "No development/historical candidate evaluation performed")


def grade(area, support, boundaries):
    at = np.asarray(boundaries["area_thresholds_km2"])
    rt = np.asarray(boundaries["fraction_thresholds"])
    return np.maximum(1+np.searchsorted(at, area, side="right"),
                      1+np.searchsorted(rt, area/support, side="right"))


def uncertainty(table, prediction, residuals, residual_predictions, name, phase, p, boundaries):
    rng = np.random.default_rng(p["uncertainty"]["seed"])
    B = p["uncertainty"]["draws"]
    draw = np.zeros((B, len(table)))
    eps = (residuals.y.to_numpy()-residual_predictions)/residuals.S.to_numpy()
    choices = []
    for region in REGIONS:
        ids = np.flatnonzero(table.region == region)
        blocks = sorted(set(residuals.loc[residuals.region == region, "spatial_block"]))
        for b in range(B):
            block = blocks[int(rng.integers(len(blocks)))]; bank = eps[(residuals.region == region) & (residuals.spatial_block == block)]
            chosen = rng.choice(bank, len(ids), replace=True)
            draw[b, ids] = np.clip(prediction[ids]+table.S.to_numpy()[ids]*chosen, 0, table.S.to_numpy()[ids])
            choices.append(dict(phase=phase, estimator=name, region=region, draw=b+1, block=block))
    low, high = np.quantile(draw, [.05, .95], axis=0)
    grades = grade(draw, table.S.to_numpy()[None], boundaries)
    truth = grade(table.y.to_numpy(), table.S.to_numpy(), boundaries)
    point = grade(prediction, table.S.to_numpy(), boundaries)
    prob = np.stack([(grades == k).mean(0) for k in range(1, 5)], axis=1)
    low_g = grade(low, table.S.to_numpy(), boundaries); high_g = grade(high, table.S.to_numpy(), boundaries)
    covered = (low <= table.y) & (table.y <= high)
    result = table[["id", "region", "y", "S"]].copy()
    result["phase"] = phase; result["estimator"] = name; result["A_est_km2"] = prediction
    result["interval_lower_km2"] = low; result["interval_upper_km2"] = high
    result["reference_grade"] = truth; result["point_grade"] = point
    result["modal_grade"] = prob.argmax(1)+1; result["maximum_grade_probability"] = prob.max(1)
    result["boundary_unstable"] = (prob.max(1) < .8) | (low_g != high_g)
    result["area_interval_covered"] = covered
    result["grade_set_covered"] = (low_g <= truth) & (truth <= high_g)
    for k in range(4):
        result[f"p_level{k+1}"] = prob[:, k]
    summaries = []
    for region in ["all"] + REGIONS:
        z = result if region == "all" else result[result.region == region]
        summaries.append(dict(phase=phase, estimator=name, region=region, tiles=len(z),
                              area_interval_coverage=float(z.area_interval_covered.mean()),
                              area_interval_mean_width_km2=float((z.interval_upper_km2-z.interval_lower_km2).mean()),
                              point_grade_accuracy=float((z.point_grade == z.reference_grade).mean()),
                              modal_grade_accuracy=float((z.modal_grade == z.reference_grade).mean()),
                              grade_set_coverage=float(z.grade_set_covered.mean()),
                              boundary_unstable_fraction=float(z.boundary_unstable.mean()),
                              nominal_coverage=.90, coverage_guarantee=False, random_seed=p["uncertainty"]["seed"]))
    return result, summaries, draw, choices


def evaluate(source):
    p = protocol(); path = ROOT / "FROZEN_SELECTION.json"
    assert path.exists(), "Select and freeze before evaluating observed holdouts"
    assert not (ROOT / "COMPLETE.json").exists(), "Completed final evaluation protected"
    freeze_hash = sha(path); assert freeze_hash == (ROOT / "FROZEN_SELECTION.sha256").read_text().split()[0]
    frozen = json.loads(path.read_text())
    for name, value in frozen["source_hashes"].items():
        assert sha(name) == value, "A frozen source changed: " + name
    log("EVALUATE begins after freeze", freeze_hash, "winner", frozen["selected"])
    original = config(source)
    residual = selected_calibration(source, "residual_only", original, p)
    residual.to_csv(ROOT / "residual_only_scalar_inputs.csv", index=False)
    all_cal = pd.concat([pd.read_csv(ROOT / "fusion_fit_scalar_inputs.csv"), residual], ignore_index=True)
    old_cal = pd.read_csv(source / "data/calibration_residuals.csv").set_index("id")
    parity = np.max(abs(apply(all_cal, original["area_estimator"]["params"])-old_cal.loc[all_cal.id, "A_est_km2"].to_numpy()))
    assert parity < 1e-9, "Original map/calibrator parity failed"
    boundaries = json.loads((source / "data/EXPERIMENT_PROTOCOL.json").read_text())
    metrics_rows, unit_rows, uncertainty_rows, uncertainty_summaries, sampling_rows = [], [], [], [], []
    draws_out = {}; source_records = dict(frozen["source_hashes"])
    for phase in ["development", "historical"]:
        unit_path = source / "data" / f"{phase}_area_units.csv"
        source_records[str(unit_path.resolve())] = sha(unit_path)
        old = pd.read_csv(unit_path).sort_values("id").reset_index(drop=True)
        table = old.rename(columns=dict(A_ref_km2="y", S_km2="S", A_map_hard_km2="x"))
        assert len(table) == {"development":110, "historical":157}[phase] and table.id.is_unique
        estimates = dict(RF22=old.A_RF22_hard_km2.to_numpy(), Grid_area_map=table.x.to_numpy())
        estimates.update({name: apply(table, pars) for name, pars in frozen["candidates"].items()})
        assert np.max(abs(estimates["original_regional_L1"]-old.A_est_km2)) < 1e-9
        for name, prediction in estimates.items():
            metrics_rows += metrics(table, prediction, name, phase,
                                    dict(selected_by_fit_OOF=name == frozen["selected"], diagnostic_post_freeze=True))
            for row, pred in zip(table.itertuples(), prediction):
                unit_rows.append(dict(phase=phase, estimator=name, id=row.id, region=row.region,
                                      A_ref_km2=row.y, S_km2=row.S, A_map_km2=row.x, A_est_km2=float(pred),
                                      signed_error_km2=float(pred-row.y), absolute_error_km2=float(abs(pred-row.y))))
        for name in dict.fromkeys(["original_regional_L1", frozen["selected"]]):
            parameters = frozen["candidates"][name]
            result, summary, draws, choices = uncertainty(table, estimates[name], residual, apply(residual, parameters), name, phase, p, boundaries)
            uncertainty_rows.append(result); uncertainty_summaries += summary; sampling_rows += choices
            draws_out[f"{phase}_{name}"] = draws
            draws_out[f"{phase}_ids"] = table.id.to_numpy()
        # Original published uncertainty is preserved as a separate reference.
        published_path = source / "data" / f"{phase}_uncertainty_summary.csv"
        source_records[str(published_path.resolve())] = sha(published_path)
        published = pd.read_csv(published_path)
        for row in published.itertuples():
            uncertainty_summaries.append(dict(phase=phase, estimator="original_published_seed20261128", region=row.region,
                                             tiles=row.tiles, area_interval_coverage=row.area_interval_coverage,
                                             area_interval_mean_width_km2=row.mean_interval_width_km2,
                                             point_grade_accuracy=row.point_grade_accuracy, modal_grade_accuracy=row.modal_grade_accuracy,
                                             grade_set_coverage=row.grade_set_coverage, boundary_unstable_fraction=row.unstable_fraction,
                                             nominal_coverage=.90, coverage_guarantee=False, random_seed=20261128))
    pd.DataFrame(metrics_rows).to_csv(ROOT / "all_candidate_final_metrics.csv", index=False)
    pd.DataFrame(unit_rows).to_csv(ROOT / "final_per_tile.csv", index=False)
    pd.concat(uncertainty_rows, ignore_index=True).to_csv(ROOT / "uncertainty_per_tile.csv", index=False)
    pd.DataFrame(uncertainty_summaries).to_csv(ROOT / "uncertainty_summary.csv", index=False)
    pd.DataFrame(sampling_rows).to_csv(ROOT / "residual_block_choices.csv", index=False)
    np.savez_compressed(ROOT / "selected_joint_area_draws.npz", **draws_out)
    assert sha(path) == freeze_hash
    assert all(sha(name) == value for name, value in source_records.items())
    js(ROOT / "SOURCE_HASHES.json", source_records)
    report(metrics_rows, uncertainty_summaries, frozen)
    js(ROOT / "COMPLETE.json", dict(complete=True, selected=frozen["selected"],
                                     selection_sha256=freeze_hash, original_calibration_parity_max_km2=float(parity),
                                     original_sources_unchanged=True, timestamp=datetime.now().astimezone().isoformat()))
    log("COMPLETE", frozen["selected"], "original parity", parity,
        "frozen selection unchanged", sha(path) == freeze_hash)


def report(records, uncertainty_records, frozen):
    t = pd.DataFrame(records); u = pd.DataFrame(uncertainty_records)
    selected = frozen["selected"]
    lines = ["# Frozen-map scalar calibration study", "", f"OOF-selected estimator: **{selected}**.",
             "Selection used only 57 fitting tiles in three spatial folds. All development/historical values below were evaluated after candidate coefficients and winner were signed and frozen; none selects a new winner.", "",
             "|Set|Estimator|MAE km²|RAE %|Mean signed Bias km²/tile|Total Bias km²|",
             "|---|---|---:|---:|---:|---:|"]
    verdicts = []
    for phase in ["development", "historical"]:
        for name in dict.fromkeys(["RF22", "Grid_area_map", "original_regional_L1", selected]):
            r = t[(t.phase == phase) & (t.region == "all") & (t.estimator == name)].iloc[0]
            lines.append(f"|{phase}|{name}|{r.mae_km2:.8f}|{r.RAE*100:.4f}|{r.signedBias_km2:+.8f}|{r.totalBias_km2:+.8f}|")
        a = t[(t.phase == phase) & (t.region == "all") & (t.estimator == "original_regional_L1")].iloc[0]
        b = t[(t.phase == phase) & (t.region == "all") & (t.estimator == selected)].iloc[0]
        log("POST-FREEZE result", phase, "old/new MAE", a.mae_km2, b.mae_km2,
            "old/new mean signed Bias", a.signedBias_km2, b.signedBias_km2)
        verdict = "both MAE and absolute Bias improve" if b.mae_km2 < a.mae_km2 and abs(b.signedBias_km2) < abs(a.signedBias_km2) else "a Pareto tradeoff or no joint improvement remains"
        verdicts.append(f"{phase}: {verdict}. MAE change {b.mae_km2-a.mae_km2:+.8f} km²/tile; absolute-Bias change {abs(b.signedBias_km2)-abs(a.signedBias_km2):+.8f} km²/tile.")
    lines += ["", *verdicts, "", "## Matched residual uncertainty", "", "|Set|Estimator|Area coverage %|Mean interval width km²|Point grade %|Modal grade %|Review %|",
              "|---|---|---:|---:|---:|---:|---:|"]
    for row in u[u.region == "all"].itertuples():
        lines.append(f"|{row.phase}|{row.estimator}|{100*row.area_interval_coverage:.2f}|{row.area_interval_mean_width_km2:.6f}|{100*row.point_grade_accuracy:.2f}|{100*row.modal_grade_accuracy:.2f}|{100*row.boundary_unstable_fraction:.2f}|")
    lines += ["", "These central residual envelopes have no guaranteed 90% coverage. Original and selected estimators use matched sampler seed 20261129; the original published seed20261128 values are separately retained.",
              "", "## Reproduction and evidence", "", "```powershell", "python run_scalar_study.py select", "python run_scalar_study.py evaluate", "```",
              "Completed selection and evaluation are protected against overwrite. Replaying requires copying this code/protocol to a fresh empty output directory while retaining the protocol SHA and passing `--source-root` if needed.",
              "", "Seven recipes were fixed before new results. `oof_per_tile.csv`, `oof_per_fold.csv`, `oof_candidate_summary.csv` retain all candidate evidence. `candidate_coefficients.json` includes exact fold memberships, fitting diagnostics and all coefficients. `FROZEN_SELECTION.json` is the decision boundary; `all_candidate_final_metrics.csv` preserves all post-freeze candidate results, including adverse outcomes and regional scores. All coefficient, data and code hashes are recorded.",
              "", "The original Grid-area segmentation, network/RF weights, thresholds, Q3 inference interface and datasets are unchanged. Improvements concern only attachment tile totals; no new unseen-event validation or improved segmentation is claimed. The 110 development and 157 historical tiles were already seen before this research, so post-freeze comparisons are descriptive, not fresh blind evidence. No further candidate/weight tuning follows the final comparison."]
    (ROOT / "README.md").write_text("\n".join(lines)+"\n", encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=["select", "evaluate"])
    parser.add_argument("--source-root", type=Path, default=ROOT.parents[1] / "APMCM_Q2_Official")
    args = parser.parse_args()
    {"select": select, "evaluate": evaluate}[args.mode](args.source_root.resolve())

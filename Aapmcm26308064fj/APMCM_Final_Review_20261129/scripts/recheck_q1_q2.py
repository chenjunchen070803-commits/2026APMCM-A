"""Read-only recheck of frozen Q1/Q2 tables; writes only this review's docs.

Usage: python scripts/recheck_q1_q2.py [--q2-root PATH] [--q1-root PATH]
Requires Python 3.10+ standard library; does not import training/inference code.
"""
from __future__ import annotations

import argparse
import ast
import csv
import hashlib
import json
import math
import platform
from pathlib import Path
from statistics import median

HERE = Path(__file__).resolve().parents[1]
SOURCES: dict[str, dict] = {}
CHECKS: list[dict] = []


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def record(path):
    path = Path(path).resolve()
    SOURCES[str(path)] = {"sha256": sha(path), "bytes": path.stat().st_size}
    return path


def rows(path):
    with record(path).open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def check(name, condition, **details):
    CHECKS.append(dict(name=name, passed=bool(condition), **details))
    if not condition:
        raise AssertionError(name)


def close(name, actual, expected, tolerance=1e-10):
    check(name, abs(actual - expected) <= tolerance,
          actual=actual, expected=expected, tolerance=tolerance)


def measures(reference, prediction):
    errors = [p - y for p, y in zip(prediction, reference)]
    positive = math.fsum(max(e, 0.0) for e in errors)
    negative = math.fsum(max(-e, 0.0) for e in errors)
    n = len(errors)
    return dict(
        tiles=n, reference_sum_km2=math.fsum(reference),
        prediction_sum_km2=math.fsum(prediction),
        mae_km2=math.fsum(abs(e) for e in errors) / n,
        rae=math.fsum(abs(e) for e in errors) / math.fsum(reference),
        bias_mean_km2=math.fsum(errors) / n,
        bias_total_km2=math.fsum(errors),
        positive_tile_error_sum_km2=positive,
        negative_tile_error_magnitude_km2=negative,
        positive_error_tiles=sum(e > 0 for e in errors),
        negative_error_tiles=sum(e < 0 for e in errors),
    )


def functions(path, names):
    text = record(path).read_text(encoding="utf-8")
    lines = text.splitlines()
    tree = ast.parse(text)
    return {node.name: dict(first_line=node.lineno, last_line=node.end_lineno,
                           source="\n".join(lines[node.lineno - 1:node.end_lineno]))
            for node in tree.body if isinstance(node, ast.FunctionDef)
            and node.name in names}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--q2-root", type=Path,
                        default=HERE.parent / "APMCM_Q2_Official")
    parser.add_argument("--q1-root", type=Path,
                        default=HERE.parent / "APMCM_Q1_Overall_Official")
    args = parser.parse_args()
    data = args.q2_root / "data"
    frozen_path = record(args.q2_root / "results/FROZEN_SELECTION.json")
    # The archived JSON uses NaN for undefined zero-reference means.
    frozen = json.loads(frozen_path.read_text(encoding="utf-8"),
                        parse_constant=lambda _value: None)
    protocol_path = record(data / "EXPERIMENT_PROTOCOL.json")
    protocol = json.loads(protocol_path.read_text(encoding="utf-8"))
    fit_ids = set(protocol["calibration_fit_ids"])
    residual_ids = set(protocol["residual_only_ids"])
    check("57/57 fitting/residual roles disjoint",
          len(fit_ids) == len(residual_ids) == 57 and not fit_ids & residual_ids)
    check("frozen winner remains Grid_area", frozen["map"]["model"] == "Grid_area")
    history = rows(data / "search_history.csv")
    budgets = {}
    for row in history:
        key = row["branch"] + "/" + row["algorithm"]
        budgets[key] = budgets.get(key, 0) + 1
    check("six optimizer/branch budgets of 128",
          len(budgets) == 6 and all(n == 128 for n in budgets.values()))
    threshold = float(protocol["area_thresholds_km2"][1])
    fitting = [r for r in rows(data / "calibration_residuals.csv")
               if r["role"] == "fusion_fit"]
    check("fitting IDs match protocol", {int(r["id"]) for r in fitting} == fit_ids)
    distribution = dict(
        training_median_area_boundary_km2=threshold,
        fit_tiles=57,
        fit_zero_reference_tiles=sum(float(r["A_ref_km2"]) == 0 for r in fitting),
        fit_at_or_below_training_median=sum(float(r["A_ref_km2"]) <= threshold
                                          for r in fitting),
    )
    phase_results = {}
    columns = dict(RF22="A_RF22_hard_km2", Grid_area_map="A_map_hard_km2",
                   Corrected_total="A_est_km2")
    for phase, n in [("development", 110), ("historical", 157)]:
        units = sorted(rows(data / f"{phase}_area_units.csv"), key=lambda r: int(r["id"]))
        check(phase + " unique IDs", len(units) == len({r["id"] for r in units}) == n)
        tiled = rows(data / f"{phase}_per_tile.csv")
        summary = rows(data / f"{phase}_summary.csv")
        y = [float(r["A_ref_km2"]) for r in units]
        estimates = {name: [float(r[col]) for r in units]
                     for name, col in columns.items()}
        summaries = {name: measures(y, p) for name, p in estimates.items()}
        for name, model in [("RF22", "RF22"), ("Grid_area_map", "Grid_area")]:
            lookup = {int(r["id"]): r for r in tiled if r["model"] == model}
            check(phase + "/" + name + " same IDs", set(lookup) == {int(r["id"]) for r in units})
            max_match = max(abs(float(lookup[int(r["id"])]["A_hard_km2"]) - p)
                            for r, p in zip(units, estimates[name]))
            close(phase + "/" + name + " map table match", max_match, 0.0)
            identity = max(abs(float(r["A_hard_km2"]) - float(r["A_ref_km2"])
                               - float(r["fp_km2"]) + float(r["fn_km2"]))
                           for r in lookup.values())
            close(phase + "/" + name + " FP-FN identity", identity, 0.0)
            old = next(r for r in summary if r["model"] == model and r["region"] == "all")
            for key, oldkey in [("mae_km2", "mae_km2"), ("rae", "RAE")]:
                close(phase + "/" + name + "/" + key,
                      summaries[name][key], float(old[oldkey]))
            tp = sum(int(r["tp"]) for r in lookup.values())
            fp = sum(int(r["fp"]) for r in lookup.values())
            fn = sum(int(r["fn"]) for r in lookup.values())
            summaries[name]["iou"] = tp / (tp + fp + fn)
            close(phase + "/" + name + "/IoU", summaries[name]["iou"], float(old["iou"]))
        raw = []
        for row in units:
            a, b = frozen["area_estimator"]["params"][row["region"]]
            raw.append(a * float(row["A_map_hard_km2"]) + b * float(row["S_km2"]))
        reconstructed = [min(max(p, 0.0), float(r["S_km2"])) for p, r in zip(raw, units)]
        close(phase + " fixed affine coefficients reproduce totals",
              max(abs(p-q) for p, q in zip(reconstructed, estimates["Corrected_total"])), 0.0)
        for name, stats in summaries.items():
            close(phase + "/" + name + " MAE from P+N", stats["mae_km2"],
                  (stats["positive_tile_error_sum_km2"] + stats["negative_tile_error_magnitude_km2"]) / n)
            close(phase + "/" + name + " Bias from P-N", stats["bias_mean_km2"],
                  (stats["positive_tile_error_sum_km2"] - stats["negative_tile_error_magnitude_km2"]) / n)
        coverage = sum(float(r["interval_lower_km2"]) <= yy <= float(r["interval_upper_km2"])
                       for r, yy in zip(units, y)) / n
        old_coverage = next(r for r in rows(data / f"{phase}_uncertainty_summary.csv") if r["region"] == "all")
        close(phase + " empirical coverage", coverage, float(old_coverage["area_interval_coverage"]))
        errors_rf = [abs(p-yy) for p, yy in zip(estimates["RF22"], y)]
        errors_cal = [abs(p-yy) for p, yy in zip(estimates["Corrected_total"], y)]
        phase_results[phase] = dict(
            estimators=summaries, ids=[int(r["id"]) for r in units],
            distribution=dict(zero_reference_tiles=sum(yy == 0 for yy in y),
                              at_or_below_training_median=sum(yy <= threshold for yy in y),
                              median_reference_area_km2=median(y)),
            corrected_vs_RF=dict(improved_tiles=sum(a-b > 1e-12 for a, b in zip(errors_rf, errors_cal)),
                                 worsened_tiles=sum(b-a > 1e-12 for a, b in zip(errors_rf, errors_cal)),
                                 mae_reduction_fraction=1-summaries["Corrected_total"]["mae_km2"] / summaries["RF22"]["mae_km2"]),
            area_envelope=dict(nominal_coverage=0.90, covered_tiles=round(coverage*n), empirical_coverage=coverage),
            per_tile=[dict(id=int(r["id"]), region=r["region"], reference_km2=yy,
                           RF22_km2=rr, map_km2=mm, corrected_km2=cc,
                           RF22_error_km2=rr-yy, map_error_km2=mm-yy, corrected_error_km2=cc-yy)
                      for r, yy, rr, mm, cc in zip(units, y, estimates["RF22"], estimates["Grid_area_map"], estimates["Corrected_total"])])
    q1_tiles = rows(args.q1_root / "data/development_tile_metrics.csv")
    q1_summary = rows(args.q1_root / "data/development_summary.csv")
    q1_ablation = {}
    for model in ["base", "multi", "opt", "cooc", "lee"]:
        chosen = [r for r in q1_tiles if r["model"] == model]
        check("Q1 development unique IDs/" + model,
              len(chosen) == len({r["id"] for r in chosen}) == 110)
        tp, fp, fn = (sum(int(r[k]) for r in chosen) for k in ["TP", "FP", "FN"])
        stats = measures([float(r["ref_km2"]) for r in chosen],
                         [float(r["pred_km2"]) for r in chosen])
        stats.update(iou=tp/(tp+fp+fn), f1=2*tp/(2*tp+fp+fn))
        expected = next(r for r in q1_summary if r["model"] == model and r["region"] == "overall")
        close("Q1 development IoU/" + model, stats["iou"]*100, float(expected["iou"]))
        close("Q1 development MAE/" + model, stats["mae_km2"], float(expected["area_mae_km2"]))
        q1_ablation[model] = stats
    cross = [r for r in rows(args.q1_root / "data/cross_region_summary.csv")
             if r["model"] == "cooc" and r["transfer"] == "out_of_region"]
    check("Q1 two archived directional transfer records", len(cross) == 2)
    cv = rows(args.q1_root / "supplement/replayed_cv_20261128/results/per_tile.csv")
    cv_check = {}
    for model in ["RF7", "RF22"]:
        chosen = [r for r in cv if r["model"] == model]
        check("Q1 new CV unique held-out IDs/" + model, len(chosen) == len({r["id"] for r in chosen}) == 551)
        tp, fp, fn = (sum(int(r[k]) for r in chosen) for k in ["tp", "fp", "fn"])
        stats = measures([float(r["A_ref_km2"]) for r in chosen], [float(r["A_pred_km2"]) for r in chosen])
        stats.update(iou=tp/(tp+fp+fn), f1=2*tp/(2*tp+fp+fn), recall=tp/(tp+fn))
        cv_check[model] = stats
    lc = rows(args.q1_root / "supplement/reference_landcover_20261128/results/reference_class_summary.csv")
    landcover = [r for r in lc if r["region"] == "all" and r["scope"] == "all_valid"]
    close("Q1 reference strata reproduce development RF FP",
          sum(float(r["fp_km2"]) for r in landcover),
          sum(float(r["fp_km2"]) for r in rows(data / "development_per_tile.csv") if r["model"] == "RF22"))
    close("Q1 reference strata reproduce development RF FN",
          sum(float(r["fn_km2"]) for r in landcover),
          sum(float(r["fn_km2"]) for r in rows(data / "development_per_tile.csv") if r["model"] == "RF22"))
    code = functions(args.q2_root / "python/run_q2.py",
                     {"fit_affine", "apply_affine", "experiment", "propagate"})
    revised_tex = {}
    for name in ["q1", "q2"]:
        path = record(HERE / f"concise_content/{name}.tex")
        revised_tex[name] = path.read_text(encoding="utf-8")
        check(name + " balanced TeX braces",
              revised_tex[name].count("{") == revised_tex[name].count("}"))
    for phase, result in phase_results.items():
        for name, stats in result["estimators"].items():
            displayed = f"{stats['bias_mean_km2']:+.5f}"
            check("Q2 displayed signed Bias/" + phase + "/" + name,
                  displayed in revised_tex["q2"])
    check("Q2 empirical coverage warning retained",
          "125/157 (79.62" in revised_tex["q2"]
          and "no 90\\% coverage guarantee" in revised_tex["q2"])
    check("Q1 old historical CV moved out of concise text", "69.4045" not in revised_tex["q1"])
    check("all input bytes unchanged", all(sha(path) == info["sha256"] for path, info in SOURCES.items()))
    output = dict(passed=all(c["passed"] for c in CHECKS), python=platform.python_version(),
                  script_sha256=sha(__file__), formulas=dict(
                      error="e_i=Ahat_i-Aref_i", MAE="sum(abs(e_i))/K",
                      RAE="sum(abs(e_i))/sum(Aref_i)", Bias="sum(e_i)/K",
                      positive_error_sum="P=sum(max(e_i,0))", negative_error_magnitude="N=sum(max(-e_i,0))",
                      decomposition="MAE=(P+N)/K; Bias=(P-N)/K"),
                  inputs=SOURCES, frozen_selection=frozen, calibration_distribution=distribution,
                  optimizer_budgets=budgets, results=phase_results,
                  q1_development_ablation=q1_ablation, q1_directional_transfer=cross,
                  q1_replayed_cv=cv_check,
                  q1_reference_landcover=landcover, original_code_evidence=code, checks=CHECKS,
                  scope="CSV/implementation audit only; no model fit, inference, calibration refit or parameter selection.")
    docs = HERE / "docs"
    docs.mkdir(exist_ok=True)
    (docs / "Q1_Q2_CHECK.json").write_text(json.dumps(output, indent=2, ensure_ascii=False, allow_nan=False), encoding="utf-8")
    table = ["|Set|Estimator|MAE km²|RAE %|Bias km²/tile|Total bias km²|P km²|N km²|",
             "|---|---|---:|---:|---:|---:|---:|---:|"]
    for phase, result in phase_results.items():
        for name, s in result["estimators"].items():
            table.append(f"|{phase}|{name}|{s['mae_km2']:.12f}|{100*s['rae']:.10f}|{s['bias_mean_km2']:+.12f}|{s['bias_total_km2']:+.12f}|{s['positive_tile_error_sum_km2']:.12f}|{s['negative_tile_error_magnitude_km2']:.12f}|")
    note = "\n".join([
        "# Frozen Q1/Q2 independent numerical check", "", "All checks passed. Run from this isolated review directory:",
        "```powershell", "python scripts/recheck_q1_q2.py", "```", "", *table, "",
        "The unit is a tile, not an independent event. Bias is the mean signed predicted-minus-reference area; total bias is K times Bias. RAE uses aggregate reference area, not the average of per-tile relative errors. P and N above are positive/negative **tile-total** errors, distinct from pixel FP/FN areas.", "",
        "## Mathematical interpretation", "",
        "Original `run_q2.py::fit_affine` assigns one unit cost to each absolute area residual (LP cost vector `[0,0,ones(n)]`), with bounded slope/intercept; `apply_affine` clips the fitted total to [0,S]. This minimizes typical tile absolute deviations subject to the affine constraints. It does not impose a zero sum of signed errors. MAE=(P+N)/K and Bias=(P-N)/K therefore target different properties.", "",
        "Development calibration lowers P from 3.671681695417 to 0.978335988233 km² while N rises from 4.073147648470 to 5.830440343669 km². Their sum decreases, improving MAE, but their difference becomes more negative. Historical P falls from 8.071101378577 to 5.700542916850 and N rises from 5.175905571249 to 5.631184045520; here signed Bias moves nearer zero. The adverse aggregate-bias claim is specific to development.", "",
        "Calibration-fit reference areas are at/below the training median-area boundary in 53/57 tiles; development 102/110 and historical 146/157. This is descriptive support for frequent relatively small-area tiles in an equal-tile loss, not proof of a unique causal mechanism. Zero-reference counts are 1/57 fit, 0/110 development, 4/157 historical: a majority-zero explanation is contradicted by the data.", "",
        "## Other checks and boundaries", "",
        "All three estimators use exactly the same IDs/reference/support within each set. Map FP−FN identities hold; unchanged frozen coefficients reconstruct every corrected total within 1e−10 km². Six branch/optimizer searches have 128 evaluations each; Grid_area remains the recorded winner. No new candidate is evaluated or selected.", "",
        "Area-envelope coverage recomputed from per-tile endpoints is 95/110=86.363636% and 125/157=79.617834%. These are empirical residual envelopes with nominal 90% central quantiles, without a 90% coverage guarantee. New Q1 CV is recomputed from 551 held-out tile records per forest, separately from supplied historical CV. WorldCover FP/FN totals reconcile to frozen RF22 development totals.", "",
        "Exact source paths, SHA256, unchanged-byte checks, original function line ranges/text, full per-tile predictions/errors and all numerical assertions are in Q1_Q2_CHECK.json. The command writes only its docs outputs. This script and the revised Q1/Q2 content are isolated review files; the original master, datasets, models and result CSVs remain read-only.",
    ])
    (docs / "Q1_Q2_CHECK.md").write_text(note + "\n", encoding="utf-8")
    print(json.dumps(dict(passed=output["passed"], checks=len(CHECKS), docs=str(docs),
                          summary={p: x["estimators"] for p, x in phase_results.items()}), indent=2))


if __name__ == "__main__":
    main()

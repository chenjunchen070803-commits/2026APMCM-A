"""Independent arithmetic/fold/constraint checks; never refits a candidate."""
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
checks = []


def sha(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for block in iter(lambda: f.read(1048576), b""):
            h.update(block)
    return h.hexdigest()


def check(name, condition, value=None):
    checks.append(dict(name=name, passed=bool(condition), value=value))
    assert condition, name


def predict(table, parameters):
    p = np.zeros(len(table))
    for r, (a, b) in parameters.items():
        take = np.ones(len(table), bool) if r == "all" else (table.region == r).to_numpy()
        p[take] = np.clip(a*table.x.to_numpy()[take]+b*table.S.to_numpy()[take], 0, table.S.to_numpy()[take])
    return p


def main():
    frozen = json.loads((ROOT / "FROZEN_SELECTION.json").read_text())
    protocol = json.loads((ROOT / "PROTOCOL.json").read_text())
    check("protocol matches pre-run freeze", sha(ROOT / "PROTOCOL.json") == (ROOT / "PROTOCOL.sha256").read_text().split()[0])
    check("selection signature unchanged", sha(ROOT / "FROZEN_SELECTION.json") == (ROOT / "FROZEN_SELECTION.sha256").read_text().split()[0])
    hashes = json.loads((ROOT / "SOURCE_HASHES.json").read_text())
    check("all original sources and frozen runner unchanged", all(sha(p) == h for p, h in hashes.items()))
    fit = pd.read_csv(ROOT / "fusion_fit_scalar_inputs.csv")
    res = pd.read_csv(ROOT / "residual_only_scalar_inputs.csv")
    check("57/57 disjoint IDs", len(fit) == len(res) == 57 and not set(fit.id) & set(res.id))
    oof = pd.read_csv(ROOT / "oof_per_tile.csv")
    old_summary = pd.read_csv(ROOT / "oof_candidate_summary.csv")
    coefficients = json.loads((ROOT / "candidate_coefficients.json").read_text())
    scores = []
    zero_constraint_records = []
    for candidate in protocol["candidates"]:
        name = candidate["id"]
        z = oof[oof.candidate == name].sort_values("id")
        check("one OOF prediction per fitting tile/"+name, len(z) == z.id.nunique() == 57 and set(z.id) == set(fit.id))
        e = z.A_est_km2-z.A_ref_km2
        mae = abs(e).mean(); bias = e.mean()
        regional = z.assign(e=e).groupby("region").e.mean().abs().mean()
        score = mae+.5*abs(bias)+.5*regional
        row = old_summary[(old_summary.estimator == name) & (old_summary.region == "all")].iloc[0]
        check("OOF score independently reconstructed/"+name, abs(score-row.selection_score) < 1e-12, float(score))
        scores.append(dict(estimator=name, score=round(score, 12), mae=float(mae), parameters=candidate["parameters"]))
        for fold in range(1, 4):
            record = coefficients[f"{name}/fold{fold}"]
            train_ids, test_ids = set(record["train_ids"]), set(record["test_ids"])
            check(f"38/19 train/OOF disjoint/{name}/{fold}", len(train_ids) == 38 and len(test_ids) == 19 and not train_ids & test_ids)
            check(f"whole column holdout/{name}/{fold}", test_ids == set(fit.loc[fit.fold == fold, "id"]))
            test = fit[fit.id.isin(test_ids)].sort_values("id")
            actual = z[z.fold == fold].sort_values("id")
            check(f"OOF saved coefficient prediction/{name}/{fold}", np.max(abs(predict(test, record["parameters"])-actual.A_est_km2.to_numpy())) < 1e-10)
        if candidate["zero_sum"]:
            for key in [name]+[f"{name}/fold{k}" for k in range(1, 4)]:
                rec = coefficients[key]
                train = fit if "/fold" not in key else fit[fit.id.isin(rec["train_ids"])]
                pred = predict(train, rec["parameters"])
                for region in ["east", "west"] if candidate["regional"] else ["all"]:
                    take = np.ones(len(train), bool) if region == "all" else (train.region == region).to_numpy()
                    residual_sum = float((pred[ take]-train.y.to_numpy()[take]).sum())
                    check("zero sum on fitting support/"+key+"/"+region, abs(residual_sum) < 1e-8, residual_sum)
                    zero_constraint_records.append(dict(candidate_fit=key, region=region, signed_residual_sum_km2=residual_sum))
    scores.sort(key=lambda r: (r["score"], r["mae"], r["parameters"], r["estimator"]))
    check("winner follows predeclared OOF tie-break", scores[0]["estimator"] == frozen["selected"], scores[0]["estimator"])
    final = pd.read_csv(ROOT / "final_per_tile.csv")
    summaries = pd.read_csv(ROOT / "all_candidate_final_metrics.csv")
    for key, z in final.groupby(["phase", "estimator", "region"]):
        e = z.A_est_km2-z.A_ref_km2
        old = summaries[(summaries.phase == key[0]) & (summaries.estimator == key[1]) & (summaries.region == key[2])].iloc[0]
        check("final MAE/Bias/RAE/"+"/".join(key), max(abs(abs(e).mean()-old.mae_km2), abs(e.mean()-old.signedBias_km2), abs(e.sum()-old.totalBias_km2), abs(abs(e).sum()/z.A_ref_km2.sum()-old.RAE)) < 1e-10)
    u = pd.read_csv(ROOT / "uncertainty_per_tile.csv")
    s = pd.read_csv(ROOT / "uncertainty_summary.csv")
    source_root = Path(protocol["source_root"])
    boundaries = json.loads((source_root / "data/EXPERIMENT_PROTOCOL.json").read_text())
    at = np.array(boundaries["area_thresholds_km2"]); rt = np.array(boundaries["fraction_thresholds"])
    with np.load(ROOT / "selected_joint_area_draws.npz") as draws:
        for key, z in u.groupby(["phase", "estimator"]):
            z = z.sort_values("id")
            array = draws[f"{key[0]}_{key[1]}"]
            check("draw IDs/"+"/".join(key), np.array_equal(draws[f"{key[0]}_ids"], z.id.to_numpy()))
            low, high = np.quantile(array, [.05, .95], axis=0)
            check("intervals are saved draw quantiles/"+"/".join(key), max(np.max(abs(low-z.interval_lower_km2)), np.max(abs(high-z.interval_upper_km2))) < 1e-10)
            g = np.maximum(1+np.searchsorted(at, array, side="right"), 1+np.searchsorted(rt, array/z.S.to_numpy()[None], side="right"))
            for level in range(1, 5):
                check(f"grade frequencies/{key}/{level}", np.max(abs((g == level).mean(0)-z[f"p_level{level}"].to_numpy())) < 1e-12)
            coverage = np.mean((low <= z.y.to_numpy()) & (z.y.to_numpy() <= high))
            old = s[(s.phase == key[0]) & (s.estimator == key[1]) & (s.region == "all")].iloc[0]
            check("coverage from raw endpoints/"+"/".join(key), abs(coverage-old.area_interval_coverage) < 1e-12, float(coverage))
    choices = pd.read_csv(ROOT / "residual_block_choices.csv")
    for phase in ["development", "historical"]:
        a = choices[(choices.phase == phase) & (choices.estimator == "original_regional_L1")].sort_values(["region", "draw"])
        b = choices[(choices.phase == phase) & (choices.estimator == frozen["selected"])].sort_values(["region", "draw"])
        check("matched original/selected residual block choices/"+phase, a.block.tolist() == b.block.tolist())
    output = dict(passed=all(r["passed"] for r in checks), checks=checks,
                  selected=frozen["selected"], independently_recomputed_OOF_scores=scores,
                  zero_sum_fitting_constraints=zero_constraint_records,
                  interpretation="OOF success does not guarantee unchanged bias under spatial distribution shift. No holdout-driven reselection.")
    (ROOT / "INDEPENDENT_VERIFICATION.json").write_text(json.dumps(output, indent=2), encoding="utf-8")
    print(json.dumps(dict(passed=output["passed"], checks=len(checks), selected=frozen["selected"])))


if __name__ == "__main__":
    main()

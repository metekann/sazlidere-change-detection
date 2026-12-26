"""Accuracy of the change maps against the hand labels (EHB 466E, Sazlidere).

Usage
  python validate.py DATA_DIR OUT_DIR

DATA_DIR holds
  reference_points_v6.csv   250 points with the prediction of every method (Earth Engine export)
  labels_first_round.csv    first-round labels (point_id, label), predictions were visible
  blind_key.csv             code -> point_id for the blind round
  stratum_areas.json        area (km2) of each sampling stratum, from stratum_areas.js
  labels_NAME.csv           blind labels, one file per annotator (tools/labelling_page.html)
  adjudicated.csv           code,label decided together where all annotators differ (optional)

Labels: 1 = vegetation to built-up, 0 = no such change, 2 = unsure (left out).
The final label of a point is the majority of the annotators. If all differ, it is 2.

OUT_DIR gets metrics.csv, v6_differences.csv, v6_errors.csv, f1_by_annotator.csv,
labels_final.csv and summary.json.

Test set: the V6 thresholds were chosen on the even point_ids of the first
round, so those points are never used for testing. Every other labelled point is.

V6.3 (pred_v6w) is the V6 rule with open water removed: MNDWI of summer 2025 > 0
is not a change. V6.2 (pred_v6) is the same rule without that mask. The mask was
added after the errors of V6.2 had been seen, so V6.2 is kept for comparison.
"""
import json
import sys
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import binomtest

MAIN = "pred_v6w"
METHODS = {
    "pred_v6w": "V6.3 (with water mask)",
    "pred_v6": "V6.2 (no water mask)",
    "pred_dw_2025": "Dynamic World",
    "pred_ablation_2025": "NDVI only (ablation)",
    "pred_proposed_2025": "NDVI + NDBI, 2025",
    "pred_proposed_persistent": "v5 persistent rule",
    "pred_zha_2025": "Zha et al. (2003)",
}
COUNT_METRICS = ["precision", "recall", "F1", "IoU", "specificity",
                 "balanced_accuracy", "MCC", "kappa", "overall_accuracy"]
B = 10000
SEED = 466


def metrics(tp, fp, fn, tn):
    """All metrics from the four cells. Works on numbers or arrays, also on areas."""
    tp, fp, fn, tn = (np.asarray(v, float) for v in (tp, fp, fn, tn))
    n = tp + fp + fn + tn
    with np.errstate(divide="ignore", invalid="ignore"):
        recall, spec = tp / (tp + fn), tn / (tn + fp)
        po = (tp + tn) / n
        pe = ((tp + fp) * (tp + fn) + (fn + tn) * (fp + tn)) / n**2
        den = np.sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
        return {
            "precision": tp / (tp + fp),
            "recall": recall,
            "F1": 2 * tp / (2 * tp + fp + fn),
            "IoU": tp / (tp + fp + fn),
            "specificity": spec,
            "balanced_accuracy": (recall + spec) / 2,
            "MCC": np.where(den > 0, (tp * tn - fp * fn) / np.where(den > 0, den, 1), 0.0),
            "kappa": (po - pe) / (1 - pe),
            "overall_accuracy": po,
        }


def cells(y, p, w):
    """tp, fp, fn, tn for weights w (one row per bootstrap sample, or 1-D)."""
    return [w @ (a * b).astype(float) for a, b in ((y, p), (1 - y, p), (y, 1 - p), (1 - y, 1 - p))]


def load_labels(data):
    first = pd.read_csv(data / "labels_first_round.csv", encoding="utf-8-sig")
    first = first[["point_id", "label"]].dropna().astype(int)
    label = dict(zip(first.point_id, first.label))
    source = {i: "first round" for i in label}
    tuned = {i for i in label if i % 2 == 0}

    agreement = None
    files = sorted(data.glob("labels_*.csv"))
    files = [f for f in files if f.name != "labels_first_round.csv"]
    if files:
        key = pd.read_csv(data / "blind_key.csv").set_index("code").point_id
        blind = pd.concat([pd.read_csv(f, encoding="utf-8-sig") for f in files])
        blind = blind.dropna(subset=["label"])
        blind["label"] = blind.label.astype(int)
        blind = blind.drop_duplicates(["code", "annotator"], keep="last")
        extra = data / "adjudicated.csv"
        fixed = dict(pd.read_csv(extra)[["code", "label"]].values) if extra.exists() else {}
        open_cases = []
        for code, g in blind.groupby("code"):
            votes = g.label.value_counts()
            if (votes == votes.iloc[0]).sum() == 1:      # one label, or a majority
                final = int(votes.index[0])
            else:                                        # tie: needs a joint decision
                final = int(fixed.get(code, 2))
                if code not in fixed:
                    open_cases.append(code)
            label[int(key[code])] = final
            source[int(key[code])] = "blind"
        wide = blind.pivot(index="code", columns="annotator", values="label")
        agreement = {"ties_without_decision": open_cases}
        for a, b in combinations(wide.columns, 2):
            both = wide[[a, b]].dropna()
            if len(both):
                x, z = both[a], both[b]
                po = float((x == z).mean())
                pe = float(sum((x == k).mean() * (z == k).mean() for k in (0, 1, 2)))
                agreement[f"{a} - {b}"] = {"points": len(both), "agreement": round(po, 3),
                                           "kappa": round((po - pe) / (1 - pe), 3) if pe < 1 else None}
        votes = np.stack([(wide == k).sum(axis=1) for k in (0, 1, 2)], axis=1)
        m = wide.shape[1]
        if m > 1 and (votes.sum(axis=1) == m).all():          # Fleiss' kappa, all annotators
            share = votes.sum(axis=0) / votes.sum()
            seen = float((votes * (votes - 1)).sum(axis=1).mean() / (m * (m - 1)))
            chance = float((share**2).sum())
            agreement["all"] = {"points": len(wide), "same_label": int((votes.max(axis=1) == m).sum()),
                                "fleiss_kappa": round((seen - chance) / (1 - chance), 3)}
        wide.index = wide.index.map(key)
    else:
        wide = pd.DataFrame()
    return label, source, tuned, agreement, wide


def main(data, out):
    out.mkdir(parents=True, exist_ok=True)
    pts = pd.read_csv(data / "reference_points_v6.csv", encoding="utf-8-sig")
    pts = pts.rename(columns={"system:index": "point_id"}).drop(columns=["label", "notes", "half"])
    label, source, tuned, agreement, wide = load_labels(data)
    pts["label"], pts["source"] = pts.point_id.map(label), pts.point_id.map(source)
    areas = {int(k): v for k, v in json.loads((data / "stratum_areas.json").read_text())["area_km2"].items()}

    labelled = pts[pts.label.isin([0, 1])]
    test = labelled[~labelled.point_id.isin(tuned)].reset_index(drop=True)
    y, strata = test.label.to_numpy(int), test.stratum.to_numpy(int)
    n_h = pd.Series(strata).value_counts().reindex(sorted(areas), fill_value=0)

    rng = np.random.default_rng(SEED)
    boot = np.zeros((B, len(test)))
    for h in np.unique(strata):
        idx = np.flatnonzero(strata == h)
        boot[:, idx] = rng.multinomial(len(idx), np.full(len(idx), 1 / len(idx)), size=B)
    # each point stands for (stratum area) / (labelled points in that stratum)
    area_w = np.array([areas[h] / n_h[h] for h in strata])

    rows, store = [], {}
    for col, name in METHODS.items():
        p = test[col].to_numpy(int)
        for kind, w1, wb in (("points", np.ones(len(test)), boot),
                             ("area-weighted", area_w, boot * area_w)):
            est, sim = metrics(*cells(y, p, w1)), metrics(*cells(y, p, wb))
            store[col, kind] = (est, sim)
            row = {"method": name, "kind": kind, "n": len(test)}
            row.update(zip(("TP", "FP", "FN", "TN"), np.round(cells(y, p, w1), 3)))
            for m in COUNT_METRICS:
                ok = sim[m][np.isfinite(sim[m])]
                row[m] = float(est[m])
                enough = np.isfinite(est[m]) and len(ok) > 0.9 * B
                row[m + "_lo"], row[m + "_hi"] = np.percentile(ok, [2.5, 97.5]) if enough else (np.nan, np.nan)
            rows.append(row)
    table = pd.DataFrame(rows)
    table.round(4).to_csv(out / "metrics.csv", index=False)

    diffs = []
    good_v6 = test[MAIN].to_numpy(int) == y
    for col, name in METHODS.items():
        if col == MAIN:
            continue
        other = test[col].to_numpy(int) == y
        only_v6, only_other = int((good_v6 & ~other).sum()), int((~good_v6 & other).sum())
        row = {"V6.3 minus": name, "only_V6.3_right": only_v6, "only_other_right": only_other,
               "McNemar_p": binomtest(only_v6, only_v6 + only_other).pvalue if only_v6 + only_other else 1.0}
        for m in ("F1", "MCC"):
            d = store[MAIN, "points"][1][m] - store[col, "points"][1][m]
            row[m + "_diff"] = float(store[MAIN, "points"][0][m] - store[col, "points"][0][m])
            row[m + "_lo"], row[m + "_hi"] = np.nanpercentile(d, [2.5, 97.5])
        d = store[MAIN, "area-weighted"][1]["F1"] - store[col, "area-weighted"][1]["F1"]
        row["F1_area_diff"] = float(store[MAIN, "area-weighted"][0]["F1"] - store[col, "area-weighted"][0]["F1"])
        row["F1_area_lo"], row["F1_area_hi"] = np.nanpercentile(d, [2.5, 97.5])
        diffs.append(row)
    diffs = pd.DataFrame(diffs)
    diffs.round(4).to_csv(out / "v6_differences.csv", index=False)

    by_person = []
    for who in wide.columns:                                  # F1 if only this person had labelled
        one = pts[["point_id", *METHODS]].assign(y=pts.point_id.map(wide[who]))
        one = one[one.y.isin([0, 1]) & ~one.point_id.isin(tuned)]
        row = {"labels_from": who, "n": len(one), "changes": int(one.y.sum())}
        for col, name in METHODS.items():
            row[name] = float(metrics(*cells(one.y.to_numpy(int), one[col].to_numpy(int), np.ones(len(one))))["F1"])
        by_person.append(row)
    pd.DataFrame(by_person).round(3).to_csv(out / "f1_by_annotator.csv", index=False)
    final = pts[["point_id", "longitude", "latitude", "stratum"]].copy()
    for who in wide.columns:
        final[who] = final.point_id.map(wide[who])
    final["final_label"] = pts.label
    final["in_test_set"] = pts.label.isin([0, 1]) & ~pts.point_id.isin(tuned)
    final.to_csv(out / "labels_final.csv", index=False)

    change = area_w @ y
    lo, hi = np.percentile((boot * area_w) @ y, [2.5, 97.5])
    errors = labelled[labelled[MAIN] != labelled.label].copy()
    errors["error"] = np.where(errors[MAIN] == 1, "false alarm", "missed change")
    errors["in_test_set"] = ~errors.point_id.isin(tuned)
    errors["map"] = [f"https://www.google.com/maps/@{a:.6f},{o:.6f},300m/data=!3m1!1e3"
                     for a, o in zip(errors.latitude, errors.longitude)]
    errors[["point_id", "stratum", "error", "in_test_set", "source", "latitude", "longitude",
            "ndvi_2018", "ndvi_2025", "spring_ndvi_2018", "spring_ndvi_2025", "map"]].to_csv(
        out / "v6_errors.csv", index=False)

    summary = {
        "labelled_0_or_1": len(labelled), "unsure": int((pts.label == 2).sum()),
        "unlabelled": int(pts.label.isna().sum()),
        "test_points": len(test), "test_changes": int(y.sum()),
        "test_points_blind": int((test.source == "blind").sum()),
        "test_points_per_stratum": {int(k): int(v) for k, v in n_h.items()},
        "true_change_area_km2": [round(float(v), 2) for v in (change, lo, hi)],
        "annotator_agreement": agreement,
        "warnings": [f"stratum {h}: only {n} test points, {areas[h]:.1f} km2 rests on them"
                     for h, n in n_h.items() if n < 20],
    }
    (out / "summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False))
    return table, diffs, summary, errors


if __name__ == "__main__":
    pd.set_option("display.width", 220, "display.max_columns", 40)
    t, d, s, e = main(Path(sys.argv[1]), Path(sys.argv[2]))
    print(t[["method", "kind", "TP", "FP", "FN", "TN"] + COUNT_METRICS].round(2).to_string(index=False))
    print(d.round(3).to_string(index=False))
    print(json.dumps(s, indent=2, ensure_ascii=False))

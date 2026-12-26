"""Build the blind labelling set (EHB 466E, Sazlidere project).

Takes the points that have no label yet, gives each a random code, and splits
them between three annotators. 20 points (4 per stratum) go to two annotators.
Point ids run in stratum order (0-49 = stratum 1, ...), so the annotators only
see the random code. blind_key.csv links code and point_id: do not open it
while labelling.

Usage: python make_blind_split.py labels_first_round.csv reference_points_v6.csv out_dir
"""
import csv, json, random, sys
from collections import defaultdict
from pathlib import Path

labels_csv, points_csv, out = sys.argv[1], sys.argv[2], Path(sys.argv[3])
NAMES = ["Umut", "Metehan", "Egehan"]
PAIRS = [(0, 1), (0, 2), (1, 2)]
rng = random.Random(466)

done = {int(r["point_id"]) for r in csv.DictReader(open(labels_csv, encoding="utf-8-sig"))
        if r["label"].strip()}
everything = list(csv.DictReader(open(points_csv, encoding="utf-8-sig")))
pts = [r for r in everything if int(r["system:index"]) not in done]
strata = defaultdict(list)
for r in pts:
    strata[int(r["stratum"])].append(r)

rows, k_pair, k_one = [], 0, 0
for s in sorted(strata):
    rng.shuffle(strata[s])
    for i, r in enumerate(strata[s]):
        if i < 4:
            who = PAIRS[k_pair % 3]; k_pair += 1
        else:
            who = (k_one % 3,); k_one += 1
        rows.append((r, who))
rng.shuffle(rows)

key, public = [], []
for n, (r, who) in enumerate(rows, 1):
    code = f"N{n:03d}"
    names = [NAMES[i] for i in who]
    key.append([code, r["system:index"], "+".join(names)])
    public.append({"c": code, "lat": round(float(r["latitude"]), 6),
                   "lon": round(float(r["longitude"]), 6), "w": names})
# The first-round points were labelled with the predictions visible. They get
# codes too (R001...), so they can be labelled again blind with the same rule.
old = [r for r in everything if int(r["system:index"]) in done]
rng.shuffle(old)
for n, r in enumerate(old, 1):
    key.append([f"R{n:03d}", r["system:index"], "round1"])
    public.append({"c": f"R{n:03d}", "lat": round(float(r["latitude"]), 6),
                   "lon": round(float(r["longitude"]), 6), "w": ["R"]})
out.mkdir(parents=True, exist_ok=True)
with open(out / "blind_key.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(["code", "point_id", "annotators"]); w.writerows(key)
json.dump(public, open(out / "blind_points.json", "w"), separators=(",", ":"))
for n in NAMES:
    print(n, sum(n in p["w"] for p in public))
print("new points", len(rows), "round-1 points", len(old), "double", sum(len(p["w"]) == 2 for p in public))

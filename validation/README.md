# Validation

How good is the V6.3 change map? Three people labelled the same 250 points by hand. This folder has their labels, the code that scores every method, and the results.

## Results

204 test points, 32 of them real changes. Brackets: 95% bootstrap interval.

| Method | Precision | Recall | F1 | IoU | MCC | F1, weighted by area |
|---|---|---|---|---|---|---|
| **V6.3 (ours)** | 0.77 | 0.75 | **0.76** [0.63-0.87] | 0.62 | 0.72 | 0.67 [0.41-0.89] |
| V6.2 (same rule, no water mask) | 0.76 | 0.78 | 0.77 [0.64-0.87] | 0.62 | 0.73 | 0.61 [0.37-0.86] |
| Dynamic World | 0.45 | 0.66 | 0.53 [0.39-0.66] | 0.36 | 0.44 | 0.44 [0.30-0.62] |
| v5 persistent rule | 0.34 | 0.41 | 0.37 [0.23-0.51] | 0.23 | 0.24 | 0.23 [0.12-0.38] |
| NDVI only (ablation) | 0.25 | 0.62 | 0.35 [0.24-0.45] | 0.22 | 0.20 | 0.32 [0.15-0.53] |
| NDVI + NDBI, 2025 | 0.16 | 0.31 | 0.22 [0.11-0.32] | 0.12 | 0.01 | 0.14 [0.07-0.24] |
| Zha et al. (2003) | 0.33 | 0.06 | 0.11 [0.00-0.25] | 0.06 | 0.08 | 0.03 [0.00-0.09] |

- V6.3 has a higher F1 than Dynamic World by 0.23 [0.06-0.39] (McNemar p = 0.001).
- Weighted by area, the difference is 0.22 [-0.05-0.49]. This one is not certain.
- Estimated area that changed from vegetation to built-up: 8.7 km2 [4.5-14.3].

### What the water mask changes

V6.3 is V6.2 with open water removed (MNDWI of summer 2025 above 0). At the test points it corrects one false alarm (point 215) and loses one real change (point 15). The F1 difference is -0.01 [-0.06-0.03], so the points do not show that the mask helps or harms.

The mask was added after the errors of V6.2 had been seen on these same points. Its effect is therefore exploratory, and V6.2 stays in the tables for comparison.

![Scores with 95% intervals](results/scores_with_ci.png)

## How much the three people agree

All three gave the same label at 219 of 250 points (88%). Fleiss' kappa is 0.70. In pairs, agreement is 90-92%.

The score depends on whose labels are used: F1 of V6.3 is 0.82 with Umut's labels, 0.70 with Metehan's and 0.64 with Egehan's. In all three cases V6.3 is above Dynamic World and the other methods, and 0.01 or less below V6.2 (`results/f1_by_annotator.csv`).

## Method

1. 250 points, 50 from each of five map groups (strata), random seed 466.
2. Each person labelled all points alone, without seeing any prediction. See [LABEL_RULES.md](LABEL_RULES.md).
3. The final label is the majority. At 3 points all three differed, so these are left out.
4. The V6 thresholds, which V6.2 and V6.3 share, were chosen on the even-numbered points of an earlier labelling round. These 44 points are not used for testing.
5. Intervals come from 10,000 bootstrap samples drawn within each group.
6. For the area-weighted score, each point counts for the area of its group divided by the number of test points in it.

## Limits

- Only 32 test points are real changes, so the intervals are wide.
- The images are from about 2017, 2020 and 2025. The labels for 2018 rest on the 2017 image and on Google Earth.
- V6.3 gives false alarms on bare fields and at the reservoir shore, where the summer water mask misses ground that is under water only part of the year. It misses narrow paths and the edges of built areas.

![Error examples](results/error_examples.png)

## Files

| File | Content |
|---|---|
| `validate.py` | Computes all scores |
| `make_figures.py` | Draws the two figures |
| `validation_v6.js` | Earth Engine script: V6.3 map, labelled points and scores |
| `data/labels_*.csv` | Labels of each person, and the labels of the first round |
| `data/reference_points_v6.csv` | The 250 points with the prediction of every method. `pred_v6w` is V6.3, `pred_v6` is V6.2 |
| `results/labels_final.csv` | The three labels and the final label of each point |
| `tools/labelling_page.html` | Page used for labelling. Open it in Chrome |

## Run it again

```
pip install -r requirements.txt
python validate.py data results
python make_figures.py results/metrics.csv results/crops results
```

## Use of AI

The scripts, the labelling page and this text were written with the help of Claude (Anthropic). All labels were made by hand by the three team members.

Images: Esri World Imagery Wayback.

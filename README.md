# Vegetation-to-Built-Up Land Conversion in Sazlidere, Istanbul (2018–2025)

### A Training-Free Multi-Season Spectral Change Detection Method

**Istanbul Technical University — EHB466E Remote Sensing Term Project**

**Final algorithm: V6.3**

## 1. Project Overview

This project develops and evaluates a rule-based remote sensing algorithm for detecting vegetation-to-built-up land conversion in the Sazlidere area of Istanbul between 2018 and 2025.

The proposed method uses Sentinel-2 multispectral imagery and Google Earth Engine (GEE) to identify potential land conversion, analyze annual vegetation dynamics, and generate spatial change maps.

Rather than simply applying existing land-cover classification products, this study develops a task-specific spectral decision mechanism and evaluates its performance against conventional spectral approaches and established land-cover products.

## 2. Problem and Motivation

Detecting vegetation-to-built-up conversion is challenging because vegetation loss does not necessarily indicate urban development.

Several factors can produce misleading spectral changes:

- Seasonal agricultural activities and harvesting.
- Temporary vegetation loss.
- Bare soil and exposed surfaces.
- Spectral similarities between built-up areas and agricultural land.
- Water surfaces and reservoir shoreline changes.

Conventional single-season spectral approaches may struggle to distinguish these conditions from actual land conversion.

The objective of this project is to develop an interpretable, computationally lightweight, and training-free method that addresses these limitations.

## 3. Original Contribution

The main contribution of this project is a multi-season spectral decision algorithm specifically designed for vegetation-to-built-up change detection.

The proposed method differs from the evaluated alternatives through:

- Joint use of spring and summer vegetation observations.
- Season-dependent NDVI decision thresholds.
- MNDWI-based water exclusion.
- Direct processing of Sentinel-2 reflectance data.
- No requirement for machine learning model training.
- Transparent and reproducible decision rules.

Dynamic World and ESA WorldCover are used as external comparison products rather than as inputs to the proposed classification algorithm.

The contribution is not a newly invented spectral index, but a task-specific integration of existing spectral information into a dedicated change detection framework.

## 4. Study Area and Datasets

| Parameter | Description |
|---|---|
| Study area | Sazlidere and surrounding areas, Istanbul, Türkiye |
| Area | Approximately 149.16 km² |
| Study period | 2018–2025 |
| Primary imagery | Sentinel-2 Level-2A Surface Reflectance |
| Spatial resolution | 20 m analysis grid |
| Coordinate system | WGS 84 / UTM Zone 35N |
| Summer observation period | June–September |
| Spring observation period | April–May |
| Processing platform | Google Earth Engine |

### Data Sources

- Sentinel-2 Harmonized Surface Reflectance — `COPERNICUS/S2_SR_HARMONIZED`
- Google Dynamic World — `GOOGLE/DYNAMICWORLD/V1`
- ESA WorldCover 2020 — `ESA/WorldCover/v100`
- ESA WorldCover 2021 — `ESA/WorldCover/v200`
- Historical high-resolution imagery for manual reference annotation.

## 5. Proposed Method — V6.3

V6.3 is the final proposed algorithm.

The method consists of the following processing stages:

1. Sentinel-2 image collection and cloud masking.
2. Seasonal median composite generation.
3. Spatial harmonization and common valid-pixel masking.
4. Spectral index calculation.
5. Initial vegetation identification.
6. Multi-season vegetation-loss detection.
7. MNDWI-based water exclusion.
8. Change map generation and area calculation.

### Spectral Indices

The project evaluates three established spectral indices:

```text
NDVI  = (NIR - Red) / (NIR + Red)
NDBI  = (SWIR - NIR) / (SWIR + NIR)
MNDWI = (Green - SWIR) / (Green + SWIR)
```

NDVI and MNDWI are used in the final V6.3 decision mechanism. NDBI is retained in benchmark and ablation experiments.

### Final Decision Rule

A pixel is identified as a potential vegetation-to-built-up conversion when all three conditions are satisfied:

**Initial vegetation:**

```text
NDVI_summer_2018 > 0.35
OR
NDVI_spring_2018 > 0.60
```

**Vegetation loss in both target seasons:**

```text
NDVI_summer_2025 < 0.25
AND
NDVI_spring_2025 < 0.30
```

**Water exclusion:**

```text
MNDWI_summer_2025 <= 0
```

The multi-season decision mechanism is intended to reduce confusion between permanent land conversion and seasonal agricultural changes.

The water exclusion stage removes candidate pixels identified as potential water surfaces.

The resulting pixels represent potential conversions rather than independently confirmed built-up land.

## 6. Algorithm Development and Ablation

The project was developed through successive algorithm versions, with each stage investigating limitations of earlier approaches.

| Approach | Purpose |
|---|---|
| NDVI-only | Evaluate vegetation-loss detection without a built-up index. |
| NDVI + NDBI | Investigate the contribution of a conventional built-up indicator. |
| Temporal persistence | Reduce temporary detections using consecutive-year observations. |
| Multi-season NDVI | Address seasonal agricultural ambiguity. |
| V6.3 | Combine multi-season vegetation analysis with water exclusion. |

Earlier implementations are preserved in the `src/` directory for reproducibility and comparison.

Temporal persistence is also retained as a separate annual change analysis. It is not a mandatory condition of the final V6.3 endpoint classification rule.

## 7. Benchmark and External Comparison Methods

The proposed method is evaluated against:

- A Sentinel-2 adaptation inspired by Zha et al. (2003).
- NDVI-only change detection.
- NDVI + NDBI change detection.
- Temporal persistence-based change detection.
- Dynamic World-derived land-cover transitions.

ESA WorldCover 2020 and 2021 are additionally used for a separate spatial agreement experiment.

### How the Proposed Method Differs

| Feature | Dynamic World | ESA WorldCover | V6.3 |
|---|---|---|---|
| Approach | ML-based land-cover product | Global land-cover product | Spectral decision algorithm |
| Task-specific conversion rules | No | No | Yes |
| Explicit spring–summer NDVI rule | No | No | Yes |
| Explicit MNDWI exclusion rule | No | No | Yes |
| Model training required by underlying method | Yes | Yes | No |
| Direct spectral decision rules | No | No | Yes |

Dynamic World and WorldCover provide general-purpose land-cover classifications. V6.3 instead targets a specific land conversion process using explicitly defined spectral conditions.

These products are not treated as ground truth.

## 8. Reference Dataset and Validation

A stratified reference dataset was constructed to evaluate the detection methods using human-interpreted historical imagery.

| Parameter | Value |
|---|---:|
| Reference locations | 250 |
| Independent annotators | 3 |
| Individual annotations | 750 |
| Unanimous agreement | 87.6% |
| Fleiss' kappa | 0.696 |
| Held-out evaluation locations | 204 |

Reference locations were distributed across five sampling strata.

Each location was independently annotated according to a shared interpretation protocol. Majority voting was used to obtain reference labels, while unresolved cases and previously used development samples were excluded from the held-out evaluation.

The validation framework includes:

- Precision and recall.
- F1-score and Intersection over Union.
- Overall and balanced accuracy.
- Cohen's kappa and Matthews correlation coefficient.
- Stratified bootstrap confidence intervals.
- Area-weighted performance estimates.
- Inter-annotator agreement.
- False-positive and false-negative analysis.

## 9. Quantitative Results

### Detection Performance

The following results summarize the available held-out evaluation. V6.3 point estimates were recalculated using the updated predictions at the same reference locations.

| Method | F1-score |
|---|---:|
| **Proposed V6.3** | **0.762** |
| Dynamic World | 0.532 |
| Temporal persistence | 0.370 |
| NDVI-only | 0.354 |
| NDVI + NDBI | 0.215 |
| Zha-inspired benchmark | 0.110 |

### Proposed V6.3 Performance

| Metric | Result |
|---|---:|
| Precision | 77.42% |
| Recall | 75.00% |
| F1-score | 76.19% |
| Intersection over Union | 61.54% |
| Overall accuracy | 92.65% |
| True positives | 24 |
| False positives | 7 |
| False negatives | 8 |
| True negatives | 165 |

Compared with Dynamic World-derived transitions, the proposed method achieves approximately:

- 23 percentage points higher F1-score.
- 43% relative F1-score improvement.

These results indicate that a task-specific, training-free spectral approach can outperform the evaluated general-purpose land-cover product within the selected study area and reference dataset.

The integrated V6.3 validation report, updated confidence intervals, and area-weighted performance estimates are pending.

### Water Exclusion Analysis

| Measurement | Area |
|---|---:|
| Multi-season candidates before water exclusion | 8.908 km² |
| Candidates removed by water exclusion | 0.475 km² |
| Final V6.3 candidate area | 8.434 km² |

Water exclusion removes approximately 5.33% of the initial candidate area.

On the held-out reference locations, the water mask removes one false positive and one true positive. It improves precision but slightly reduces recall and F1-score compared with the unmasked multi-season variant.

The water mask was introduced following error analysis; its effect should therefore be interpreted as an exploratory ablation rather than independently confirmed improvement.

## 10. Annual Land-Cover Dynamics

The project also investigates annual vegetation and built-up area changes between 2018 and 2025.

| Measurement | 2018 | 2025 | Change |
|---|---:|---:|---:|
| NDVI-derived vegetation area | 79.14 km² | 59.33 km² | -25.0% |
| Dynamic World built-up area | 43.03 km² | 54.15 km² | +25.9% |

Additional outputs include annual candidate maps, consecutive-year persistence maps, cumulative conversion maps, and time-series statistics.

Vegetation loss and built-up area growth are separate measurements and should not be interpreted as equivalent to direct vegetation-to-built-up conversion.

## 11. Repository Structure

```text
sazlidere-change-detection/
|
|-- README.md
|
|-- src/
|   |-- v01code.js
|   |-- v1code.js
|   |-- v2code.js
|   |-- v3code.js
|   |-- v4code.js
|   |-- v5code.js
|   |-- v5.1code.js
|   |-- v6code.js
|   |-- v6.1code.js
|   |-- v6.2code.js
|   `-- v6.3code.js
|
`-- validation/
    |-- README.md
    |-- LABEL_RULES.md
    |-- requirements.txt
    |-- validate.py
    |-- make_figures.py
    |-- validation_v6.js
    |-- data/
    |-- results/
    `-- tools/
```

### Main Files

| File | Description |
|---|---|
| `src/v6.3code.js` | Final proposed change detection algorithm. |
| `src/` | Historical algorithm implementations and development stages. |
| `validation/validate.py` | Statistical evaluation and performance metrics. |
| `validation/make_figures.py` | Validation figure generation. |
| `validation/LABEL_RULES.md` | Reference annotation protocol. |
| `validation/data/` | Reference labels, sampling information, and predictions. |
| `validation/results/` | Evaluation outputs and figures. |
| `validation/tools/` | Reference annotation and sampling utilities. |

## 12. Reproducing the Project

### Google Earth Engine

1. Open the Google Earth Engine Code Editor: https://code.earthengine.google.com/
2. Open `src/v6.3code.js` from this repository.
3. Copy the complete script into the Code Editor.
4. Run the script.
5. Inspect the generated map layers, charts, and console outputs.
6. Execute the relevant export tasks to obtain CSV results.

An authorized Google Earth Engine account and configured cloud project are required.

### Python Validation

Navigate to the validation directory:

```bash
cd validation
python -m pip install -r requirements.txt
python validate.py
python make_figures.py
```

See [validation/README.md](validation/README.md) for the detailed evaluation protocol.

The existing Python validation pipeline currently contains the earlier multi-season evaluation. Integration of the final V6.3 prediction column is pending.

## 13. Limitations

- Spectral vegetation loss does not uniquely identify built-up land.
- Bare soil and construction activity may produce ambiguous spectral responses.
- Narrow roads and small structures may be missed at 20 m resolution.
- Historical reference imagery may not perfectly match Sentinel-2 acquisition dates.
- Performance estimates depend on the reference interpretation and sampling design.
- The proposed thresholds have not been validated across independent geographical regions.
- WorldCover 2020 and 2021 use different product versions, limiting direct temporal interpretation.
- Higher unweighted F1-score does not necessarily establish statistically significant area-weighted superiority.

## 14. Conclusion

This project demonstrates a task-specific approach to vegetation-to-built-up change detection using multi-season Sentinel-2 observations.

The final V6.3 algorithm provides an interpretable and training-free alternative to change detection based on general-purpose land-cover products.

The measured results suggest that incorporating seasonal vegetation behavior into spectral decision rules can improve detection performance in the selected study area.

The project combines algorithm development, benchmark comparison, independent human annotation, statistical evaluation, and reproducible geospatial processing.

## 15. Authors

Istanbul Technical University  
Electronics and Communication Engineering  
EHB466E — Remote Sensing

- Metehan Eken
- Egehan İmamoğlu
- Umut Can Aydoğdu

## 16. References

1. Zha, Y., Gao, J., and Ni, S. (2003). Use of normalized difference built-up index in automatically mapping urban areas from TM imagery. International Journal of Remote Sensing.
2. Xu, H. (2006). Modification of normalised difference water index (NDWI) to enhance open water features in remotely sensed imagery. International Journal of Remote Sensing.
3. Drusch, M., et al. (2012). Sentinel-2: ESA's Optical High-Resolution Mission for GMES Operational Services. Remote Sensing of Environment.
4. Brown, C. F., et al. (2022). Dynamic World, Near real-time global 10 m land use land cover mapping. Scientific Data.
5. Gorelick, N., et al. (2017). Google Earth Engine: Planetary-scale geospatial analysis for everyone. Remote Sensing of Environment.
6. Olofsson, P., et al. (2014). Good practices for estimating area and assessing accuracy of land change. Remote Sensing of Environment.
7. European Space Agency. ESA WorldCover 2020 and 2021.
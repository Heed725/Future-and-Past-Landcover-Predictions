# Future and Past Land-cover Predictions

[![QGIS Processing](https://img.shields.io/badge/QGIS-Processing-589632?style=for-the-badge&logo=qgis&logoColor=white)](https://qgis.org/)
[![QGIS Documentation](https://img.shields.io/badge/QGIS-Toolbox%20Guide-3D8C40?style=for-the-badge&logo=qgis&logoColor=white)](https://docs.qgis.org/3.44/en/docs/user_manual/processing/scripts.html)
[![Python](https://img.shields.io/badge/Python-3-3776AB?style=for-the-badge&logo=python&logoColor=white)](https://www.python.org/)
[![GDAL](https://img.shields.io/badge/GDAL-GeoTIFF-5CAE58?style=for-the-badge&logo=gdal&logoColor=white)](https://gdal.org/)

Enter the years of two observed land-cover GeoTIFFs and the year you want to estimate. **2000 and 2023** are the default input years. **1990 and 2027** are the default targets of the two command-line scripts.

| QGIS mode | Target relative to the input years | Tool behavior | Example with 2000 and 2023 inputs |
| --- | --- | --- | ---: |
| Past Prediction | Before the earlier year | Reconstructs a smaller built-up footprint from the earlier map | 1985 |
| Past Prediction | Between the two years | Interpolates the built-up pixel count and reconstructs the footprint | 2010 |
| Past Prediction | Exactly matches an input year | Returns the observed classes within the common valid footprint | 2023 |
| Future Prediction | After the later year | Simulates forward from the later map, one iteration per year | 2050 |

## Run in QGIS

1. Download or clone this repository. Keep [QGIS_Landcover_Predictions.py](QGIS_Landcover_Predictions.py), [Past_Prediction_1990.py](Past_Prediction_1990.py), and [Future_Prediction_2027.py](Future_Prediction_2027.py) together.
2. Under **Settings → Options → Processing → Scripts → Scripts folder(s)**, add their folder, or copy all three files into your existing scripts folder. Reopen QGIS to refresh the Toolbox.
3. Open **Processing → Toolbox** and search for **Land-cover prediction (any year)**.
4. Choose **Past Prediction** or **Future Prediction** from the **Prediction mode** dropdown. Select the earlier and later rasters, enter the year for each raster, and set the **Target year**. Past Prediction accepts a target on or before the later raster year. Future Prediction requires a target after it.
5. Choose a GeoTIFF output, such as `Predicted_Landcover_2050.tif`, and click **Run**. The Processing log reports the built-up pixel count for both inputs and the target year.

The QGIS and standalone tools use GDAL, NumPy, and SciPy. On Windows, the QGIS/OSGeo4W Shell is one way to access the QGIS Python environment.

## Prepare the inputs

Use two single-band classified GeoTIFFs with the same CRS, extent, pixel size, and grid alignment. If the grids differ, align them in QGIS with **nearest-neighbor** resampling to preserve class codes.

| Pixel value | Class |
| ---: | --- |
| 0 | NoData |
| 1 | Water |
| 2 | Vegetation |
| 3 | Bare land |
| 4 | Built-up |

The tools respect the declared NoData masks, use pixels valid in both inputs, and export a georeferenced GeoTIFF with NoData set to 0. Each output records the target year in its metadata.

## Assess prediction accuracy in QGIS

1. Select an **Independent reference land-cover raster for the target year**. Use an observed classification that was held out of model fitting, with the same four class codes, CRS, extent, and pixel grid as the model inputs.
2. Optionally choose an **Accuracy assessment CSV** destination. Run the prediction. The Processing log shows the same metrics and confusion matrix as the CSV.
3. Read the matrix with **reference classes in rows** and **predicted classes in columns**. Diagonal cells count agreements. The tool evaluates the pixels where both maps have a valid class.

| Metric | Interpretation |
| --- | --- |
| Overall accuracy | Correct pixel pairs divided by all valid pixel pairs. |
| Cohen’s kappa | Agreement adjusted for the agreement expected from the two maps’ class proportions. The report shows N/A if the coefficient is undefined. |
| Producer’s accuracy | For each reference class, the share correctly captured by the prediction. |
| User’s accuracy | For each predicted class, the share confirmed by the reference. |

**Acceptance criterion for this project** is overall accuracy **above 80%**. Exactly 80% is at the threshold and does not pass. Check both class-specific accuracies for **Built-up**, since abundant classes can dominate the overall score. The reported results describe pixel agreement over the valid overlap. Probability-based validation with independent reference samples and confidence intervals is appropriate when estimating map accuracy for an entire study area. See [Olofsson et al. (2014)](https://doi.org/10.1016/j.rse.2014.02.015).

For a past estimate, use historical reference data from the target year. For a future projection, test the method by forecasting an already observed year held out from fitting. For example, fit on 2017 and 2020 and predict 2023, then compare against the independent 2023 raster. Report the agreement for that test year.

## Run from the command line

The filenames retain their original example years. Use `--earlier-year`, `--later-year`, and `--target-year` to choose other years. The default output name includes the target year.

**Historical reconstruction to 1985**

```powershell
python Past_Prediction_1990.py "C:/Landcover_2000.tif" "C:/Landcover_2023.tif" --earlier-year 2000 --later-year 2023 --target-year 1985
```

**Projection to 2050 with different input years**

```powershell
python Future_Prediction_2027.py "C:/Landcover_2010.tif" "C:/Landcover_2025.tif" --earlier-year 2010 --later-year 2025 --target-year 2050
```

Use the historical script for input years and years between them. Use the future script for targets after the later input year.

## How the models work

- **Before the earlier map.** The historical model extrapolates the observed compound built-up growth rate backward. It keeps denser built-up pixels first and reassigns removed pixels to the nearest vegetation or bare-land class on the earlier map. If the earlier map contains built-up pixels but the observed total stayed the same or decreased, enter a retention percentage in QGIS or use `--retain-percent 70` to retain about 70% of the earlier footprint. An earlier map with zero built-up pixels produces a zero-built-up historical estimate.
- **Between the input maps.** The model interpolates the built-up count linearly, uses the map with the larger built-up footprint as the spatial template, and prioritizes built-up pixels present in both maps.
- **After the later map.** The future model converts the observed probability of leaving each class to an approximate annual rate over the selected observation interval. It uses the observed destination shares and nearby built-up pixels to guide expansion. It preserves water and NoData and allows modeled loss of built-up pixels.

The outputs are modeled land-cover estimates. Longer extrapolations rely more heavily on the growth and spatial assumptions. Compare estimates with independent historical or later land-cover maps where available.

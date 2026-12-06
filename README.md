# Future and Past Land-cover Predictions

Both models use observed land-cover GeoTIFFs from **2000** and **2023**.

| Model | Predicted year | Starting map | What it estimates |
| --- | ---: | ---: | --- |
| [Past Prediction](Past_Prediction_1990.py) | **1990** | 2000 | Reconstructs an earlier footprint with fewer built-up pixels than the 2000 map. |
| [Future Prediction](Future_Prediction_2027.py) | **2027** | 2023 | Simulates four years of land-cover change using a cellular automaton. |

## Prepare the inputs

Use two single-band classified GeoTIFFs with the same CRS, extent, pixel size, and grid alignment. If necessary, align the rasters in QGIS using **nearest-neighbor** resampling to preserve the class codes.

| Pixel value | Class |
| ---: | --- |
| 0 | NoData |
| 1 | Water |
| 2 | Vegetation |
| 3 | Bare land |
| 4 | Built-up |

The QGIS tool uses only pixels valid in both inputs. It also respects the input rasters' declared NoData masks and writes a georeferenced GeoTIFF with NoData set to 0.

## Run in QGIS

1. Download or clone this repository. Keep these three Python files together in one folder:
   - `QGIS_Landcover_Predictions.py`
   - `Past_Prediction_1990.py`
   - `Future_Prediction_2027.py`
2. In QGIS, open **Settings → Options → Processing → Scripts → Scripts folder(s)**. Add the folder containing the three files, or copy all three files to the existing scripts folder. Reopen QGIS to refresh the Toolbox.
3. Open **Processing → Toolbox** and search for **Land-cover prediction (1990 or 2027)**.
4. Select the 2000 and 2023 rasters, choose **Past Prediction (1990)** or **Future Prediction (2027)**, and select a GeoTIFF output. Use `Predicted_Landcover_1990.tif` or `Predicted_Landcover_2027.tif` to make the year clear.
5. Click **Run**. The Processing log shows the 2000, 2023, and predicted built-up pixel counts.

The QGIS tool uses the GDAL bindings, NumPy, and SciPy in QGIS's Python environment. The standalone future script also uses Rasterio.

[QGIS Processing script documentation](https://docs.qgis.org/3.44/en/docs/user_manual/processing/scripts.html)

## How the estimates work

### Past Prediction — 1990

The model projects the 2000–2023 compound built-up growth rate backward ten years. It retains denser parts of the 2000 built-up footprint first, and fills removed pixels with the nearest vegetation or bare-land class from the 2000 raster. If the two supplied maps show zero or negative net growth, enter **1990 only: percentage of 2000 built-up to retain** to run an explicit scenario. For example, **70** targets approximately 70% of the 2000 built-up pixel count in 1990.

### Future Prediction — 2027

The model starts from the observed 2023 map and uses the 2000–2023 class transitions and nearby built-up pixels to guide changes over four iterations. The QGIS tool estimates the transition matrix and projects directly. The standalone script also runs a historical replay before the forecast, which uses a different part of the seeded random sequence.

The current future model applies probabilities measured over the full 2000–2023 interval at every step. Treat the 2027 result as a scenario because those probabilities have yet to be calibrated to an annual time scale. The 1990 result is also a modeled reconstruction. Use independently mapped land cover to assess either estimate.

## Run the standalone scripts

**Past Prediction (1990).** Run from the QGIS/OSGeo4W Shell or a Python environment with GDAL, NumPy, and SciPy.

```powershell
python Past_Prediction_1990.py "C:/Landcover_2000.tif" "C:/Landcover_2023.tif" --output "Predicted_Landcover_1990.tif"
```

**Future Prediction (2027).** Install NumPy, SciPy, and Rasterio in your Python environment. Set `input_2000_path`, `input_2023_path`, and `output_2027_path` at the bottom of the script, then run:

```powershell
python Future_Prediction_2027.py
```

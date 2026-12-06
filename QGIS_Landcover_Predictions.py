"""QGIS Processing tool. Keep this file beside both model scripts."""

from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path

from qgis.core import (
    QgsProcessingAlgorithm,
    QgsProcessingException,
    QgsProcessingParameterEnum,
    QgsProcessingParameterNumber,
    QgsProcessingParameterRasterDestination,
    QgsProcessingParameterRasterLayer,
)


def load_model(filename):
    path = Path(__file__).with_name(filename)
    if not path.is_file():
        raise QgsProcessingException(f"Keep {filename} in the same folder as this Processing script.")
    spec = spec_from_file_location(path.stem, path)
    module = module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


class LandcoverPredictions(QgsProcessingAlgorithm):
    def name(self):
        return "landcoverpredictions"

    def displayName(self):
        return "Land-cover prediction (1990 or 2027)"

    def group(self):
        return "Land-cover modelling"

    def groupId(self):
        return "landcovermodelling"

    def shortHelpString(self):
        return (
            "Choose Past Prediction to estimate 1990 from the 2000 map with less built-up area, "
            "or Future Prediction to simulate a 2027 scenario from the 2023 map. Both use "
            "the aligned 2000 and 2023 land-cover GeoTIFFs. Use class codes 1 (water), "
            "2 (vegetation), 3 (bare land), 4 (built-up) and 0 or the raster mask for NoData. "
            "The output covers pixels valid in both inputs. Save it as a GeoTIFF (.tif)."
        )

    def createInstance(self):
        return LandcoverPredictions()

    def initAlgorithm(self, config=None):
        self.addParameter(QgsProcessingParameterRasterLayer("LC2000", "Land cover (2000)"))
        self.addParameter(QgsProcessingParameterRasterLayer("LC2023", "Land cover (2023)"))
        self.addParameter(QgsProcessingParameterEnum(
            "MODE", "Prediction",
            options=["Past Prediction (1990)", "Future Prediction (2027)"], defaultValue=0,
        ))
        self.addParameter(QgsProcessingParameterNumber(
            "RETENTION", "1990 only: percentage of 2000 built-up to retain (blank uses observed trend)",
            type=QgsProcessingParameterNumber.Double, optional=True, minValue=0, maxValue=100,
        ))
        output = QgsProcessingParameterRasterDestination("OUTPUT", "Predicted land-cover GeoTIFF")
        output.setSupportsNonFileBasedOutput(False)
        self.addParameter(output)

    def processAlgorithm(self, parameters, context, feedback):
        try:
            import numpy as np
            from osgeo import gdal

            past = load_model("Past_Prediction_1990.py")
            layer_2000 = self.parameterAsRasterLayer(parameters, "LC2000", context)
            layer_2023 = self.parameterAsRasterLayer(parameters, "LC2023", context)
            output = self.parameterAsOutputLayer(parameters, "OUTPUT", context)
            if not output or Path(output).suffix.lower() not in {".tif", ".tiff"}:
                raise QgsProcessingException("Choose a GeoTIFF output ending in .tif or .tiff.")
            if not layer_2000 or not layer_2023:
                raise QgsProcessingException("Select the 2000 and 2023 land-cover rasters.")
            paths = [layer.source() for layer in (layer_2000, layer_2023)]
            if Path(output).resolve() in (Path(path).resolve() for path in paths):
                raise QgsProcessingException("Choose an output path different from both inputs.")
            base = gdal.Open(paths[0])
            later = gdal.Open(paths[1])
            if base is None or later is None:
                raise QgsProcessingException("GDAL could not open both inputs. Select local GeoTIFF files.")
            past.check_grid(base, later)
            base_classes, valid_base = past.read_classes(base)
            later_classes, valid_later = past.read_classes(later)
            valid = valid_base & valid_later
            if not valid.any():
                raise QgsProcessingException("The rasters have no valid pixels in common.")

            count_2000 = np.count_nonzero(valid & (base_classes == past.BUILT_UP))
            count_2023 = np.count_nonzero(valid & (later_classes == past.BUILT_UP))
            feedback.setProgress(20)
            if feedback.isCanceled():
                return {}

            mode = self.parameterAsEnum(parameters, "MODE", context)
            if mode == 0:
                year = past.YEAR_TARGET
                retention = None
                if self.parameterAsString(parameters, "RETENTION", context).strip():
                    retention = self.parameterAsDouble(parameters, "RETENTION", context)
                    if not 0 <= retention < 100:
                        raise QgsProcessingException("Retention must be at least 0% and less than 100%.")
                target = past.target_pixel_count(count_2000, count_2023, retention)
                prediction = past.reconstruct(base_classes, valid, target)
                method = "Compact built-up footprint reconstruction"
                template = base
            else:
                year = 2027
                future = load_model("Future_Prediction_2027.py")
                land_cover = future.LandCover.from_arrays(
                    np.where(valid, base_classes, 0), np.where(valid, later_classes, 0),
                )
                model = future.CellularAutomata(land_cover, rng=np.random.RandomState(42))

                def report_step(step, total):
                    if feedback.isCanceled():
                        raise QgsProcessingException("Prediction canceled.")
                    feedback.setProgress(20 + 70 * step / total)

                prediction = model.forecast(year - past.YEAR_LATER, on_step=report_step)
                method = "Cellular automaton built-up scenario"
                template = later

            if feedback.isCanceled():
                return {}
            past.write_geotiff(output, template, prediction, year, method)
            feedback.pushInfo(f"2000 observed built-up pixels: {count_2000:,}")
            feedback.pushInfo(f"2023 observed built-up pixels: {count_2023:,}")
            feedback.pushInfo(f"{year} estimated built-up pixels: "
                              f"{np.count_nonzero(prediction == past.BUILT_UP):,}")
            feedback.setProgress(100)
            return {"OUTPUT": output}
        except (ImportError, OSError, RuntimeError, ValueError) as error:
            raise QgsProcessingException(str(error)) from error

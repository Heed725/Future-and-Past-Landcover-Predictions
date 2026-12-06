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
        return "Land-cover prediction (any year)"

    def group(self):
        return "Land-cover modelling"

    def groupId(self):
        return "landcovermodelling"

    def shortHelpString(self):
        return (
            "Select Past Prediction for a target on or before the later input year. This mode "
            "reconstructs years before the first map and interpolates between the two maps. Select "
            "Future Prediction for a target after the later input year. Selecting an input year returns its observed "
            "classes on the common valid footprint. Use class codes 1 (water), 2 (vegetation), "
            "3 (bare land), 4 (built-up) and 0 or the raster mask for NoData. Save as a GeoTIFF."
        )

    def createInstance(self):
        return LandcoverPredictions()

    def initAlgorithm(self, config=None):
        self.addParameter(QgsProcessingParameterEnum(
            "MODE", "Prediction mode",
            options=["Past Prediction", "Future Prediction"], defaultValue=0,
        ))
        self.addParameter(QgsProcessingParameterRasterLayer("LC2000", "Earlier land-cover raster"))
        self.addParameter(QgsProcessingParameterRasterLayer("LC2023", "Later land-cover raster"))
        for key, label, default in (
            ("EARLIER_YEAR", "Earlier raster year", 2000),
            ("LATER_YEAR", "Later raster year", 2023),
            ("TARGET_YEAR", "Target year", 1990),
        ):
            self.addParameter(QgsProcessingParameterNumber(
                key, label, type=QgsProcessingParameterNumber.Integer,
                defaultValue=default, minValue=1, maxValue=9999,
            ))
        self.addParameter(QgsProcessingParameterNumber(
            "RETENTION", "Before the earlier year only: built-up percentage to retain",
            type=QgsProcessingParameterNumber.Double, optional=True, minValue=0, maxValue=100,
        ))
        output = QgsProcessingParameterRasterDestination("OUTPUT", "Predicted land-cover GeoTIFF")
        output.setSupportsNonFileBasedOutput(False)
        self.addParameter(output)

    def processAlgorithm(self, parameters, context, feedback):
        try:
            past = load_model("Past_Prediction_1990.py")
            earlier_year = self.parameterAsInt(parameters, "EARLIER_YEAR", context)
            later_year = self.parameterAsInt(parameters, "LATER_YEAR", context)
            target_year = self.parameterAsInt(parameters, "TARGET_YEAR", context)
            if "MODE" in parameters:
                is_future = self.parameterAsEnum(parameters, "MODE", context) == 1
            else:
                # Preserve scripted calls that choose a direction through the target year.
                is_future = target_year > later_year
            if "TARGET_YEAR" not in parameters and is_future:
                target_year = 2027  # Preserve the original future-mode default for scripted calls.
            past.validate_years(earlier_year, later_year, target_year)
            if is_future and target_year <= later_year:
                raise QgsProcessingException(
                    f"Future Prediction requires a target year after {later_year}."
                )
            if not is_future and target_year > later_year:
                raise QgsProcessingException(
                    f"Past Prediction requires a target year of {later_year} or earlier."
                )

            earlier_layer = self.parameterAsRasterLayer(parameters, "LC2000", context)
            later_layer = self.parameterAsRasterLayer(parameters, "LC2023", context)
            output = self.parameterAsOutputLayer(parameters, "OUTPUT", context)
            if not output or Path(output).suffix.lower() not in {".tif", ".tiff"}:
                raise QgsProcessingException("Choose a GeoTIFF output ending in .tif or .tiff.")
            if not earlier_layer or not later_layer:
                raise QgsProcessingException("Select the earlier and later land-cover rasters.")
            paths = [layer.source() for layer in (earlier_layer, later_layer)]
            if Path(output).resolve() in (Path(path).resolve() for path in paths):
                raise QgsProcessingException("Choose an output path different from both inputs.")

            retention = None
            if self.parameterAsString(parameters, "RETENTION", context).strip():
                retention = self.parameterAsDouble(parameters, "RETENTION", context)
                if target_year >= earlier_year:
                    raise QgsProcessingException("Retention applies only before the earlier input year.")
            template, earlier, later = past.read_aligned_pair(*paths)
            feedback.setProgress(20)
            if feedback.isCanceled():
                return {}

            observed = target_year in (earlier_year, later_year)
            if not is_future:
                prediction = past.historical_prediction(
                    earlier, later, earlier_year, later_year, target_year, retention,
                )
                method = "Input observation on common raster footprint" if observed else past.PAST_METHOD
            else:
                future = load_model("Future_Prediction_2027.py")

                def report_step(step, total):
                    if feedback.isCanceled():
                        raise QgsProcessingException("Prediction canceled.")
                    feedback.setProgress(20 + 70 * step / total)

                prediction = future.future_prediction(
                    earlier, later, earlier_year, later_year, target_year, on_step=report_step,
                )
                method = future.FUTURE_METHOD

            if feedback.isCanceled():
                return {}
            past.write_geotiff(output, template, prediction, target_year, method)
            for label, values in (
                (f"{earlier_year} observed", earlier),
                (f"{later_year} observed", later),
                (f"{target_year} {'observed' if observed else 'estimated'}", prediction),
            ):
                feedback.pushInfo(f"{label} built-up pixels: {past.count_built_up(values):,}")
            feedback.setProgress(100)
            return {"OUTPUT": output}
        except (ImportError, OSError, RuntimeError, ValueError) as error:
            raise QgsProcessingException(str(error)) from error

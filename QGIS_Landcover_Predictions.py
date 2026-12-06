"""QGIS Processing tool. Keep this file beside both model scripts."""

import csv
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path

from qgis.core import (
    QgsProcessingAlgorithm,
    QgsProcessingException,
    QgsProcessingParameterEnum,
    QgsProcessingParameterFileDestination,
    QgsProcessingParameterNumber,
    QgsProcessingParameterRasterDestination,
    QgsProcessingParameterRasterLayer,
)

CLASS_LABELS = ("Water", "Vegetation", "Bare land", "Built-up")


def load_model(filename):
    path = Path(__file__).with_name(filename)
    if not path.is_file():
        raise QgsProcessingException(f"Keep {filename} in the same folder as this Processing script.")
    spec = spec_from_file_location(path.stem, path)
    module = module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def accuracy_report(past, template, prediction, reference_path, target_year):
    import numpy as np
    from osgeo import gdal

    reference = gdal.Open(reference_path)
    if reference is None or reference.RasterCount != 1:
        raise ValueError("Select a single-band reference GeoTIFF.")
    past.check_grid(template, reference)
    reference_year = reference.GetMetadataItem("MODEL_YEAR")
    if reference_year and reference_year != str(target_year):
        raise ValueError(f"The reference raster records year {reference_year}, but the target is {target_year}.")

    actual, reference_valid = past.read_classes(reference)
    valid = reference_valid & (prediction != 0)
    if not valid.any():
        raise ValueError("The prediction and reference have no valid pixels in common.")

    class_count = len(CLASS_LABELS)
    pairs = (actual[valid].astype(np.intp) - 1) * class_count + prediction[valid] - 1
    matrix = np.bincount(pairs, minlength=class_count ** 2).reshape(class_count, class_count)
    total = int(matrix.sum())
    correct = int(matrix.trace())
    reference_counts = matrix.sum(axis=1).tolist()
    predicted_counts = matrix.sum(axis=0).tolist()
    expected_product = sum(ref * pred for ref, pred in zip(reference_counts, predicted_counts))
    kappa_denominator = total ** 2 - expected_product
    kappa = ((correct * total - expected_product) / kappa_denominator
             if kappa_denominator else None)
    accepted = 5 * correct > 4 * total

    def percent(numerator, denominator):
        return f"{100 * numerator / denominator:.4f}%" if denominator else "N/A"

    rows = [
        ["Target year", target_year],
        ["Reference raster", reference_path],
        ["Valid pixel pairs", total],
        ["Correct pixel pairs", correct],
        ["Overall accuracy", percent(correct, total)],
        ["Cohen's kappa", f"{kappa:.4f}" if kappa is not None else "N/A"],
        ["Project criterion", "Overall accuracy strictly above 80%"],
        ["Assessment", "Meets criterion" if accepted else "Below or equal to threshold"],
        [],
        ["Reference class (rows) / Predicted class (columns)", *CLASS_LABELS,
         "Reference total", "Producer's accuracy"],
    ]
    for position, label in enumerate(CLASS_LABELS):
        count = reference_counts[position]
        rows.append([label, *matrix[position].tolist(), count, percent(matrix[position, position], count)])
    rows.append(["Predicted total", *predicted_counts, total])
    rows.append(["User's accuracy", *(
        percent(matrix[position, position], count) for position, count in enumerate(predicted_counts)
    )])
    return rows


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
            "3 (bare land), 4 (built-up) and 0 or the raster mask for NoData. Save as a GeoTIFF. "
            "Select an independent reference raster of the target year to assess accuracy. "
            "The log includes a confusion matrix, overall accuracy, and Cohen's kappa."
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
        self.addParameter(QgsProcessingParameterRasterLayer(
            "REFERENCE", "Independent reference land-cover raster for the target year", optional=True,
        ))
        self.addParameter(QgsProcessingParameterFileDestination(
            "ACCURACY_CSV", "Accuracy assessment CSV", fileFilter="CSV files (*.csv)",
            optional=True, createByDefault=False,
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

            reference_layer = self.parameterAsRasterLayer(parameters, "REFERENCE", context)
            report_path = self.parameterAsFileOutput(parameters, "ACCURACY_CSV", context)
            reference_path = reference_layer.source() if reference_layer else None
            if reference_path and Path(reference_path).resolve() in (
                Path(path).resolve() for path in (*paths, output)
            ):
                raise QgsProcessingException("Use a reference raster separate from the model inputs and output.")
            if report_path:
                if not reference_path:
                    raise QgsProcessingException("Select an independent reference raster to export an accuracy CSV.")
                if Path(report_path).suffix.lower() != ".csv" or Path(report_path).resolve() in (
                    Path(path).resolve() for path in (*paths, reference_path, output)
                ):
                    raise QgsProcessingException("Choose a separate accuracy report path ending in .csv.")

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
            rows = accuracy_report(past, template, prediction, reference_path, target_year) if reference_path else []
            if feedback.isCanceled():
                return {}
            past.write_geotiff(output, template, prediction, target_year, method)
            for label, values in (
                (f"{earlier_year} observed", earlier),
                (f"{later_year} observed", later),
                (f"{target_year} {'observed' if observed else 'estimated'}", prediction),
            ):
                feedback.pushInfo(f"{label} built-up pixels: {past.count_built_up(values):,}")
            results = {"OUTPUT": output}
            for row in rows:
                feedback.pushInfo(" | ".join(map(str, row)))
            if report_path:
                with open(report_path, "w", encoding="utf-8", newline="") as report_file:
                    csv.writer(report_file).writerows(rows)
                results["ACCURACY_CSV"] = report_path
            feedback.setProgress(100)
            return results
        except (ImportError, OSError, RuntimeError, ValueError) as error:
            raise QgsProcessingException(str(error)) from error

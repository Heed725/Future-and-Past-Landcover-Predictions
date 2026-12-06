"""Reconstruct land cover for a configurable historical year. Default: 1990."""

import argparse
from pathlib import Path

import numpy as np
from osgeo import gdal
from scipy.ndimage import convolve, distance_transform_edt


WATER, VEGETATION, BARE_LAND, BUILT_UP = 1, 2, 3, 4
DEFAULT_EARLIER_YEAR, DEFAULT_LATER_YEAR = 2000, 2023
DEFAULT_PAST_YEAR = 1990
PAST_METHOD = "Compact built-up footprint reconstruction"


def read_classes(dataset):
    band = dataset.GetRasterBand(1)
    values = band.ReadAsArray()
    valid = (band.GetMaskBand().ReadAsArray() != 0) & (values != 0)
    unknown = valid & ~np.isin(values, (WATER, VEGETATION, BARE_LAND, BUILT_UP))
    if unknown.any():
        raise ValueError(f"Unexpected class values in {dataset.GetDescription()}. "
                         "Use classes 1 to 4 and mark any other fill value as NoData.")
    return values, valid


def check_grid(earlier, later):
    def grid(dataset):
        return dataset.RasterXSize, dataset.RasterYSize, dataset.GetGeoTransform(can_return_null=True)

    earlier_grid, later_grid = grid(earlier), grid(later)
    earlier_crs, later_crs = earlier.GetSpatialRef(), later.GetSpatialRef()
    if (earlier_grid[2] is None or earlier_grid != later_grid or earlier_crs is None
            or later_crs is None or not earlier_crs.IsSame(later_crs)):
        raise ValueError("The rasters must share a CRS, extent, origin and pixel grid. "
                         "Align them using nearest-neighbor resampling.")


def read_aligned_pair(earlier_path, later_path):
    earlier = gdal.Open(str(earlier_path))
    later = gdal.Open(str(later_path))
    if earlier is None or later is None:
        raise ValueError("Could not open both input rasters. Select local GeoTIFFs.")
    check_grid(earlier, later)
    earlier_values, earlier_valid = read_classes(earlier)
    later_values, later_valid = read_classes(later)
    common = earlier_valid & later_valid
    if not common.any():
        raise ValueError("The input rasters have no valid pixels in common.")
    return (earlier, np.where(common, earlier_values, 0).astype(np.uint8),
            np.where(common, later_values, 0).astype(np.uint8))


def validate_years(earlier_year, later_year, target_year):
    if not all(1 <= year <= 9999 for year in (earlier_year, later_year, target_year)):
        raise ValueError("Enter years between 1 and 9999.")
    if earlier_year >= later_year:
        raise ValueError("The earlier input year must be before the later input year.")


def count_built_up(values):
    return np.count_nonzero(values == BUILT_UP)


def reconstruct(anchor, keep_count, other=None):
    result = anchor.copy()
    built_up = result == BUILT_UP
    built_indices = np.flatnonzero(built_up)
    if keep_count == built_indices.size:
        return result

    kernel = np.ones((3, 3), dtype=np.uint8)
    kernel[1, 1] = 0
    neighbors = convolve(built_up.astype(np.uint8), kernel, mode="constant", cval=0)
    density = neighbors.ravel()[built_indices].astype(np.int16)
    # During interpolation prefer pixels observed as built-up in both maps.
    priority = np.zeros(built_indices.size, dtype=np.int8)
    if other is not None:
        priority[other.ravel()[built_indices] == BUILT_UP] = 1
    rng = np.random.default_rng(42)
    order = np.lexsort((rng.random(built_indices.size), -density, -priority))
    remove = built_indices[order[keep_count:]]

    donors = (result == VEGETATION) | (result == BARE_LAND)
    if not donors.any():
        raise ValueError("The anchor raster has no valid vegetation or bare land "
                         "to use when replacing removed built-up pixels.")
    nearest = distance_transform_edt(~donors, return_distances=False, return_indices=True)
    rows, cols = np.unravel_index(remove, result.shape)
    result[rows, cols] = result[nearest[0, rows, cols], nearest[1, rows, cols]]
    return result


def historical_prediction(earlier, later, earlier_year, later_year, target_year, retain_percent=None):
    validate_years(earlier_year, later_year, target_year)
    if target_year > later_year:
        raise ValueError("Use Future Prediction for a target after the later input year.")
    if retain_percent is not None:
        if not 0 <= retain_percent < 100:
            raise ValueError("Retention must be at least 0% and less than 100%.")
        if target_year >= earlier_year:
            raise ValueError("Retention applies only to a target before the earlier input year.")
    if target_year == earlier_year:
        return earlier.copy()
    if target_year == later_year:
        return later.copy()

    earlier_count, later_count = count_built_up(earlier), count_built_up(later)
    if target_year < earlier_year:
        if earlier_count == 0:
            return earlier.copy()
        if retain_percent is not None:
            estimate = earlier_count * retain_percent / 100
        else:
            if later_count <= earlier_count:
                raise ValueError("The observed maps show no net built-up increase. "
                                 "Set a built-up retention percentage for the historical scenario.")
            relative_years = (earlier_year - target_year) / (later_year - earlier_year)
            estimate = earlier_count * (earlier_count / later_count) ** relative_years
        return reconstruct(earlier, min(earlier_count - 1, round(estimate)))

    fraction = (target_year - earlier_year) / (later_year - earlier_year)
    estimate = round(earlier_count + (later_count - earlier_count) * fraction)
    anchor, other = (earlier, later) if earlier_count > later_count else (later, earlier)
    return reconstruct(anchor, estimate, other)


def write_geotiff(path, template, values, year, method):
    output = gdal.GetDriverByName("GTiff").Create(
        str(path), template.RasterXSize, template.RasterYSize, 1, gdal.GDT_Byte,
        options=["COMPRESS=LZW", "TILED=YES"],
    )
    if output is None:
        raise RuntimeError(f"Could not create GeoTIFF: {path}")
    output.SetGeoTransform(template.GetGeoTransform())
    output.SetProjection(template.GetProjection())
    output.SetMetadataItem("MODEL_YEAR", str(year))
    output.SetMetadataItem("MODEL_METHOD", method)
    band = output.GetRasterBand(1)
    band.SetDescription(f"{year} land cover")
    band.SetNoDataValue(0)
    if band.WriteArray(values) != gdal.CE_None:
        raise RuntimeError(f"Could not write land-cover values to {path}")
    band = None
    output.FlushCache()


def prediction_parser(description, default_target):
    parser = argparse.ArgumentParser(description=description)
    parser.add_argument("earlier_raster", type=Path, help="Aligned earlier land-cover GeoTIFF.")
    parser.add_argument("later_raster", type=Path, help="Aligned later land-cover GeoTIFF.")
    parser.add_argument("--earlier-year", type=int, default=DEFAULT_EARLIER_YEAR)
    parser.add_argument("--later-year", type=int, default=DEFAULT_LATER_YEAR)
    parser.add_argument("--target-year", type=int, default=default_target)
    parser.add_argument("--output", type=Path, help="Default: Predicted_Landcover_<target-year>.tif.")
    return parser


def cli_output(parser, args):
    output = args.output or Path(f"Predicted_Landcover_{args.target_year}.tif")
    if output.suffix.lower() not in {".tif", ".tiff"}:
        parser.error("Choose a GeoTIFF output ending in .tif or .tiff.")
    if output.exists() or output.resolve() in (args.earlier_raster.resolve(), args.later_raster.resolve()):
        parser.error("The output must have a new path. Choose a different --output.")
    return output


def print_counts(template, maps):
    crs = template.GetSpatialRef()
    affine = template.GetGeoTransform()
    pixel_area = abs(affine[1] * affine[5] - affine[2] * affine[4])
    square_km = pixel_area * crs.GetLinearUnits() ** 2 / 1_000_000 if crs.IsProjected() else None
    for label, values in maps:
        count = count_built_up(values)
        area = f" ({count * square_km:,.4f} km² on the projected grid)" if square_km else ""
        print(f"{label}: {count:,} built-up pixels{area}")


def main():
    parser = prediction_parser(__doc__, DEFAULT_PAST_YEAR)
    parser.add_argument("--retain-percent", type=float,
                        help="Before the earlier input year only: percentage of its built-up pixels to retain.")
    args = parser.parse_args()
    output = cli_output(parser, args)
    gdal.UseExceptions()
    try:
        template, earlier, later = read_aligned_pair(args.earlier_raster, args.later_raster)
        prediction = historical_prediction(
            earlier, later, args.earlier_year, args.later_year, args.target_year, args.retain_percent,
        )
        observed = args.target_year in (args.earlier_year, args.later_year)
        write_geotiff(output, template, prediction, args.target_year,
                      "Input observation on common raster footprint" if observed else PAST_METHOD)
    except (RuntimeError, ValueError) as error:
        parser.exit(1, f"Error: {error}\n")
    print_counts(template, [(f"{args.earlier_year} observed", earlier),
                            (f"{args.later_year} observed", later),
                            (f"{args.target_year} {'observed' if observed else 'estimated'}", prediction)])
    print(f"Output: {output.resolve()}")


if __name__ == "__main__":
    main()

"""Estimate a 1990 land-cover raster from aligned 2000 and 2023 GeoTIFFs.

Run using Python with GDAL, NumPy and SciPy. On Windows with QGIS installed,
use the QGIS/OSGeo4W Shell and run:

    python Past_Prediction_1990.py "C:/Landcover_2000.tif" "C:/Landcover_2023.tif"

Classes: 1 Water, 2 Vegetation, 3 Bare land, 4 Built-up, 0 NoData.
The reconstruction assumes the 1990 built-up footprint is a subset of
the 2000 footprint. Its location and replacement classes are estimated.
"""

import argparse
from pathlib import Path

import numpy as np
from osgeo import gdal
from scipy.ndimage import convolve, distance_transform_edt


WATER, VEGETATION, BARE_LAND, BUILT_UP = 1, 2, 3, 4
YEAR_BASE, YEAR_LATER, YEAR_TARGET = 2000, 2023, 1990


def read_classes(dataset):
    band = dataset.GetRasterBand(1)
    values = band.ReadAsArray()
    valid = (band.GetMaskBand().ReadAsArray() != 0) & (values != 0)
    unknown = valid & ~np.isin(values, (WATER, VEGETATION, BARE_LAND, BUILT_UP))
    if unknown.any():
        raise ValueError(f"Unexpected class values in {dataset.GetDescription()}. "
                         "Use classes 1 to 4 and mark any other fill value as NoData.")
    return values, valid


def check_grid(base, later):
    base_grid = (base.RasterXSize, base.RasterYSize, base.GetGeoTransform(can_return_null=True))
    later_grid = (later.RasterXSize, later.RasterYSize, later.GetGeoTransform(can_return_null=True))
    base_crs, later_crs = base.GetSpatialRef(), later.GetSpatialRef()
    if (base_grid[2] is None or base_grid != later_grid or base_crs is None
            or later_crs is None or not base_crs.IsSame(later_crs)):
        raise ValueError("The rasters must share a CRS, extent, origin and pixel grid. "
                         "Align the 2023 raster to 2000 using nearest-neighbor resampling.")


def target_pixel_count(count_2000, count_2023, retention):
    if count_2000 == 0:
        raise ValueError("The common valid footprint contains no built-up pixels in 2000.")
    if retention is not None:
        estimate = count_2000 * retention / 100
    else:
        if count_2023 <= count_2000:
            raise ValueError("The 2000–2023 counts show no net increase. "
                             "Supply --retain-percent to test a 1990 scenario.")
        years_back = YEAR_BASE - YEAR_TARGET
        observed_years = YEAR_LATER - YEAR_BASE
        estimate = count_2000 * (count_2000 / count_2023) ** (years_back / observed_years)
    return min(count_2000 - 1, round(estimate))


def reconstruct(base, valid, keep_count):
    result = np.where(valid, base, 0).astype(np.uint8)
    built_up = result == BUILT_UP
    built_indices = np.flatnonzero(built_up)
    kernel = np.ones((3, 3), dtype=np.uint8)
    kernel[1, 1] = 0
    neighbor_counts = convolve(built_up.astype(np.uint8), kernel, mode="constant", cval=0)

    # Keep denser built-up pixels first. Seeded tie-breaking makes output reproducible.
    rng = np.random.default_rng(42)
    density = neighbor_counts.ravel()[built_indices].astype(np.int16)
    retain_order = np.lexsort((rng.random(built_indices.size), -density))
    remove = built_indices[retain_order[keep_count:]]

    # Copy the class of the nearest eligible 2000 pixel to each removed pixel.
    donors = (result == VEGETATION) | (result == BARE_LAND)
    if not donors.any():
        raise ValueError("The common valid footprint has no vegetation or bare-land "
                         "pixels to use when replacing removed built-up pixels.")
    nearest = distance_transform_edt(~donors, return_distances=False, return_indices=True)
    rows, cols = np.unravel_index(remove, result.shape)
    result[rows, cols] = result[nearest[0, rows, cols], nearest[1, rows, cols]]
    return result


def print_counts(base, counts):
    crs = base.GetSpatialRef()
    transform = base.GetGeoTransform()
    pixel_area = abs(transform[1] * transform[5] - transform[2] * transform[4])
    square_km = pixel_area * crs.GetLinearUnits() ** 2 / 1_000_000 if crs.IsProjected() else None
    for label, count in counts:
        area = f" ({count * square_km:,.4f} km² on the projected grid)" if square_km else ""
        print(f"{label}: {count:,} built-up pixels{area}")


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
    band.SetDescription(f"Estimated {year} land cover")
    band.SetNoDataValue(0)
    if band.WriteArray(values) != gdal.CE_None:
        raise RuntimeError(f"Could not write land-cover values to {path}")
    band.FlushCache()
    band = None
    output.FlushCache()
    output = None


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("landcover_2000", type=Path)
    parser.add_argument("landcover_2023", type=Path)
    parser.add_argument("--output", type=Path, default=Path("Predicted_Landcover_1990.tif"))
    parser.add_argument("--retain-percent", type=float, metavar="PERCENT",
                        help="Use a chosen percentage of 2000 built-up pixels instead of the fitted trend.")
    args = parser.parse_args()
    if args.retain_percent is not None and not 0 <= args.retain_percent < 100:
        parser.error("--retain-percent must be at least 0 and less than 100.")
    if args.output.exists() or args.output.resolve() in (
        args.landcover_2000.resolve(), args.landcover_2023.resolve()
    ):
        parser.error("The output path must be new. Choose a different --output path.")

    gdal.UseExceptions()
    try:
        base = gdal.Open(str(args.landcover_2000))
        later = gdal.Open(str(args.landcover_2023))
        check_grid(base, later)
        base_classes, valid_base = read_classes(base)
        later_classes, valid_later = read_classes(later)
        valid = valid_base & valid_later
        count_2000 = np.count_nonzero((base_classes == BUILT_UP) & valid)
        count_2023 = np.count_nonzero((later_classes == BUILT_UP) & valid)
        count_1990 = target_pixel_count(count_2000, count_2023, args.retain_percent)
        predicted = reconstruct(base_classes, valid, count_1990)

        write_geotiff(args.output, base, predicted, YEAR_TARGET,
                      "Compact built-up footprint reconstruction")
    except (RuntimeError, ValueError) as error:
        parser.exit(1, f"Error: {error}\n")

    print_counts(base, [
        ("1990 estimated", count_1990),
        ("2000 observed", count_2000),
        ("2023 observed", count_2023),
        ("2000 built-up removed for the 1990 estimate", count_2000 - count_1990),
    ])
    print(f"Output: {args.output.resolve()}")


if __name__ == "__main__":
    main()

"""Project land cover for a configurable future year. Default: 2027."""

import numpy as np
from scipy.ndimage import convolve


DEFAULT_FUTURE_YEAR = 2027
FUTURE_METHOD = "Cellular automaton with annualized transition rates"
WATER, BUILT_UP = 1, 4


def annual_transition_matrix(earlier, later, observed_years):
    """Scale each class's probability of change to an annual event rate."""
    counts = np.zeros((4, 4), dtype=np.int64)
    valid = (earlier != 0) & (later != 0)
    np.add.at(counts, (earlier[valid] - 1, later[valid] - 1), 1)
    annual = np.eye(4)
    for index, row in enumerate(counts):
        off_diagonal = row.copy()
        off_diagonal[index] = 0
        changed = off_diagonal.sum()
        if changed:
            interval_change = changed / row.sum()
            annual_change = 1 - (1 - interval_change) ** (1 / observed_years)
            annual[index] = annual_change * off_diagonal / changed
            annual[index, index] = 1 - annual_change
    return annual


def future_prediction(earlier, later, earlier_year, later_year, target_year, on_step=None):
    """Run one cellular-automaton iteration per year after the later map."""
    if not 1 <= earlier_year < later_year < target_year <= 9999:
        raise ValueError("Future Prediction requires earlier input year < later input year < target year.")
    matrix = annual_transition_matrix(earlier, later, later_year - earlier_year)
    current = later.copy()
    rng = np.random.RandomState(42)
    kernel = np.ones((3, 3), dtype=np.uint8)
    kernel[1, 1] = 0
    steps = target_year - later_year
    for year in range(1, steps + 1):
        built_up = current == BUILT_UP
        neighbors = convolve(built_up.astype(np.uint8), kernel, mode="constant", cval=0)
        neighbor_fraction = neighbors / 8
        next_map = current.copy()

        # Vegetation and bare land can urbanize. Water and NoData are protected.
        for land_class in (2, 3):
            probability = matrix[land_class - 1, BUILT_UP - 1] * neighbor_fraction
            gain = (current == land_class) & (rng.random(current.shape) < probability)
            next_map[gain] = BUILT_UP

        # Draw one outcome per built-up pixel so different reversion classes cannot overlap.
        revert_draw = rng.random(current.shape)
        lower = 0
        for land_class in (WATER, 2, 3):
            upper = lower + 0.1 * matrix[BUILT_UP - 1, land_class - 1]
            revert = built_up & (lower <= revert_draw) & (revert_draw < upper)
            next_map[revert] = land_class
            lower = upper

        current = next_map
        if on_step is not None:
            on_step(year, steps)
    return current


def main():
    from osgeo import gdal
    from Past_Prediction_1990 import (
        cli_output, prediction_parser, print_counts, read_aligned_pair, write_geotiff,
    )

    parser = prediction_parser(__doc__, DEFAULT_FUTURE_YEAR)
    args = parser.parse_args()
    output = cli_output(parser, args)
    gdal.UseExceptions()
    try:
        template, earlier, later = read_aligned_pair(args.earlier_raster, args.later_raster)
        prediction = future_prediction(
            earlier, later, args.earlier_year, args.later_year, args.target_year,
        )
        write_geotiff(output, template, prediction, args.target_year, FUTURE_METHOD)
    except (RuntimeError, ValueError) as error:
        parser.exit(1, f"Error: {error}\n")
    print_counts(template, [(f"{args.earlier_year} observed", earlier),
                            (f"{args.later_year} observed", later),
                            (f"{args.target_year} estimated", prediction)])
    print(f"Output: {output.resolve()}")


if __name__ == "__main__":
    main()

"""
Urban Growth Simulation for 2027 using Land Cover Data

Input Classes:
    1. Water
    2. Vegetation
    3. Bareland
    4. Built-up

Fixes applied:
    1. Transition matrix is now used to guide growth probability
    2. Water pixels are protected from becoming built-up
    3. Simulation starts from 2023 (arr_lc2) to predict 2027
    4. Validation is done by simulating 2000->2023 first, then projecting to 2027
    5. Performance improved using scipy convolution instead of nested loops
    6. Pixels can transition away from built-up (demolition/conversion)
    7. Threshold is now a probability-based approach using transition matrix

Author: Corrected Version
Date: 2026
"""

import numpy as np
from copy import deepcopy
from scipy.ndimage import convolve


# ---------------------------------------------
# Helper Functions
# ---------------------------------------------

def read_raster(file):
    """Read a raster file and return its array and metadata."""
    import rasterio

    with rasterio.open(file) as src:
        array = src.read(1).astype(np.int32)
        metadata = src.meta
    return array, metadata


def area_difference(lc1, lc2, builtup_class=4, cell_size=30):
    """Compute net built-up area change in sq.km between two land cover maps."""
    changed = ((lc2 == builtup_class).astype(int) - (lc1 == builtup_class).astype(int)) != 0
    return np.sum(changed) * (cell_size ** 2) / 1_000_000


def count_builtup_neighbors(array, kernel_size=3):
    """
    Use convolution to count built-up neighbors for every pixel efficiently.
    Much faster than nested for-loops.
    """
    builtup_mask = (array == 4).astype(np.float32)
    kernel = np.ones((kernel_size, kernel_size), dtype=np.float32)
    kernel[kernel_size // 2, kernel_size // 2] = 0  # Exclude the center pixel itself
    neighbor_counts = convolve(builtup_mask, kernel, mode='constant', cval=0)
    return neighbor_counts


# ---------------------------------------------
# LandCover Class
# ---------------------------------------------

class LandCover:
    def __init__(self, file1, file2):
        """Load two land cover rasters and validate them."""
        print("Loading rasters...")
        self.arr_lc1, self.meta_lc1 = read_raster(file1)  # e.g. year 2000
        self.arr_lc2, self.meta_lc2 = read_raster(file2)  # e.g. year 2023
        self.check_consistency()

    @classmethod
    def from_arrays(cls, initial, latest):
        """Use arrays already aligned and masked by the caller."""
        land_cover = cls.__new__(cls)
        land_cover.arr_lc1 = initial
        land_cover.arr_lc2 = latest
        land_cover.check_consistency()
        return land_cover

    def check_consistency(self):
        """Ensure both rasters are compatible."""
        print("Validating input rasters...")
        if self.arr_lc1.shape != self.arr_lc2.shape:
            raise ValueError("Input raster sizes do not match.")
        print("  ? Raster sizes match.")

        classes = set(np.unique(self.arr_lc1)) | set(np.unique(self.arr_lc2))
        if classes - {0, 1, 2, 3, 4}:
            raise ValueError("Expected classes 1 to 4 and 0 for NoData.")

        self.rows, self.cols = self.arr_lc1.shape
        self.num_classes = 4

    def compute_transition_matrix(self):
        """
        Compute and normalize the transition probability matrix.
        Returns:
            matrix: raw pixel counts
            norm_matrix: row-normalized probabilities (how likely each class
                         transitions to each class over the interval between the input maps)
        """
        print("Computing transition matrix...")
        classes = self.num_classes
        matrix = np.zeros((classes, classes), dtype=np.int64)

        # Vectorized approach � no nested loops
        c1_flat = self.arr_lc1.flatten() - 1  # 0-indexed
        c2_flat = self.arr_lc2.flatten() - 1
        valid = (c1_flat >= 0) & (c1_flat < classes) & (c2_flat >= 0) & (c2_flat < classes)
        np.add.at(matrix, (c1_flat[valid], c2_flat[valid]), 1)

        row_sums = matrix.sum(axis=1, keepdims=True)
        row_sums[row_sums == 0] = 1  # Avoid division by zero
        norm_matrix = matrix / row_sums

        print("Transition matrix (normalized):")
        class_names = ["Water", "Vegetation", "Bareland", "Built-up"]
        header = f"{'':12}" + "".join(f"{n:>12}" for n in class_names)
        print(header)
        for i, row in enumerate(norm_matrix):
            row_str = f"{class_names[i]:12}" + "".join(f"{v:>12.4f}" for v in row)
            print(row_str)

        return matrix, norm_matrix


# ---------------------------------------------
# Cellular Automata Class
# ---------------------------------------------

class CellularAutomata:
    def __init__(self, land_cover, rng=None):
        self.land_cover = land_cover
        self.rng = np.random if rng is None else rng
        self.kernel_size = 3
        self.transition_matrix = None
        self.norm_matrix = None
        self.predicted = None

    def calibrate(self):
        """
        Calibrate model by computing transition matrix.
        Also validates by simulating 2000->2023 and comparing to actual 2023.
        """
        print("\n--- Calibration Phase ---")
        _, self.norm_matrix = self.land_cover.compute_transition_matrix()

        # Number of years between lc1 and lc2
        # Adjust these years to match your actual input data
        calibration_years = 23  # 2000 -> 2023

        print(f"\nSimulating {calibration_years} years for calibration (2000 ? 2023)...")
        simulated_2023 = self._run_simulation(
            start_array=deepcopy(self.land_cover.arr_lc1),
            years=calibration_years
        )

        self._evaluate(simulated_2023, self.land_cover.arr_lc2, label="Calibration (2000?2023)")
        print("Calibration complete.\n")

    def _run_simulation(self, start_array, years, on_step=None):
        """
        Core simulation loop.

        Key fixes vs original:
        - Uses convolution for speed (no nested loops)
        - Respects transition probabilities from historical data
        - Protects water pixels (class 1) from urbanization
        - Allows built-up to revert based on transition probability
        """
        current = deepcopy(start_array)
        water_mask = (self.land_cover.arr_lc1 == 1)  # Permanent water protection

        max_neighbors = self.kernel_size ** 2 - 1  # 8 for a 3x3 kernel

        for year in range(1, years + 1):
            neighbor_counts = count_builtup_neighbors(current, self.kernel_size)
            neighbor_ratio = neighbor_counts / max_neighbors  # 0.0 to 1.0

            new_state = deepcopy(current)

            for from_class in range(1, self.land_cover.num_classes + 1):
                # Probability of transitioning TO built-up (class 4)
                p_to_builtup = self.norm_matrix[from_class - 1, 3]  # column 3 = built-up

                # Mask: pixels of this class that are NOT water
                class_mask = (current == from_class) & ~water_mask

                # Spatial probability boost: more built-up neighbors ? higher chance
                spatial_prob = neighbor_ratio * p_to_builtup

                # Random draw � stochastic CA
                random_draw = self.rng.random(current.shape)
                convert_to_builtup = class_mask & (random_draw < spatial_prob)
                new_state[convert_to_builtup] = 4

                # Allow built-up pixels to revert (e.g., demolition)
                if from_class == 4:
                    for to_class in range(1, self.land_cover.num_classes + 1):
                        if to_class == 4:
                            continue
                        p_revert = self.norm_matrix[3, to_class - 1]
                        revert_mask = (current == 4) & ~water_mask
                        revert_draw = self.rng.random(current.shape)
                        revert = revert_mask & (revert_draw < p_revert * 0.1)  # dampened
                        new_state[revert] = to_class

            current = new_state
            if on_step is None:
                print(f"  Year {year}/{years} simulated.", end="\r")
            else:
                on_step(year, years)

        print()
        return current

    def forecast(self, projection_years=4, on_step=None):
        """Estimate a future map, starting at the latest observed raster."""
        if self.norm_matrix is None:
            _, self.norm_matrix = self.land_cover.compute_transition_matrix()
        return self._run_simulation(
            start_array=self.land_cover.arr_lc2,
            years=projection_years,
            on_step=on_step,
        )

    def predict(self, projection_years=4):
        """Run and report the forward projection for the command-line script."""
        if self.norm_matrix is None:
            raise RuntimeError("Run calibrate() before predict().")

        print(f"\n--- Prediction Phase: {projection_years} years forward ---")
        self.predicted = self.forecast(projection_years)
        self._evaluate(self.predicted, self.land_cover.arr_lc2, label="Predicted vs 2023 baseline")
        print("Prediction complete.\n")

    def _evaluate(self, predicted, reference, label="Evaluation"):
        """Compare predicted array to a reference map and print metrics."""
        actual_growth = area_difference(self.land_cover.arr_lc1, reference)
        predicted_growth = area_difference(self.land_cover.arr_lc1, predicted)

        ref_builtup = (reference == 4)
        pred_builtup = (predicted == 4)

        # Intersection over Union (IoU) for built-up class
        intersection = np.sum(ref_builtup & pred_builtup)
        union = np.sum(ref_builtup | pred_builtup)
        iou = (intersection / union * 100) if union > 0 else 0

        # Overall pixel accuracy
        pixel_accuracy = np.sum(predicted == reference) / predicted.size * 100

        print(f"\n  [{label}]")
        print(f"  Reference Built-up Area : {actual_growth:.2f} sq.km")
        print(f"  Predicted Built-up Area : {predicted_growth:.2f} sq.km")
        print(f"  Built-up IoU            : {iou:.2f}%")
        print(f"  Overall Pixel Accuracy  : {pixel_accuracy:.2f}%")

    def export_results(self, filename):
        """Write predicted raster to GeoTIFF preserving original georeferencing."""
        if self.predicted is None:
            raise RuntimeError("No prediction to export. Run predict() first.")

        import rasterio

        meta = self.land_cover.meta_lc2.copy()  # FIX: use lc2 metadata (2023 is the base)
        meta.update({
            "dtype": "uint8",
            "count": 1,
            "nodata": 0
        })
        with rasterio.open(filename, "w", **meta) as dst:
            dst.write(self.predicted.astype(np.uint8), 1)
        print(f"Exported predicted 2027 land cover to: {filename}")


# ---------------------------------------------
# Main Execution
# ---------------------------------------------

if __name__ == "__main__":
    # -- File paths ------------------------------
    input_2000_path = "c:/Landcover_2000.tif"
    input_2023_path = "c:/Landcover_2023.tif"
    output_2027_path = "c:/Users/user/Desktop/Predicted_Landcover_2027.tif"

    np.random.seed(42)  # Reproducibility

    # -- Load data -------------------------------
    lc = LandCover(input_2000_path, input_2023_path)

    # -- Initialize CA model ---------------------
    ca = CellularAutomata(lc)

    # -- Step 1: Calibrate (validates 2000?2023) --
    ca.calibrate()

    # -- Step 2: Predict 2023?2027 ---------------
    ca.predict(projection_years=4)

    # -- Step 3: Export result --------------------
    ca.export_results(output_2027_path)
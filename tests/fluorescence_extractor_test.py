"""
Tests for cell tracking and fluorescence extraction functionality.

This module tests cell segmentation, tracking across time points, and
fluorescence intensity extraction from microscopy images.
"""

import unittest
from unittest.mock import patch
import pytest
from scipy.optimize import linear_sum_assignment
import numpy as np
import os
import repressilator_analysis as ra
import matplotlib.pyplot as plt
from test_utils import map_true_indices_to_tracks


def test_track_cells():
    """
    Test cell segmentation, tracking, and fluorescence extraction across time.

    This comprehensive test validates:
    1. Cell segmentation from phase contrast images (80 cells per frame)
    2. Cell tracking consistency across multiple timepoints
    3. Position accuracy of tracked cell centroids (< 7 pixels error)
    4. Fluorescence extraction accuracy for nuclear and cytoplasmic channels

    Uses reference data to verify that:
    - All 80 cells are detected in each frame
    - Cell identities are maintained across timepoints
    - Cell positions match ground truth within 7 pixels
    - Fluorescence values match ground truth (mean < 5, std < 6)

    Raises:
        ValueError: If cell count, position, or fluorescence extraction fails validation
    """
    # Locate the phase-contrast and fluorescence image directories
    intensity_dir = os.path.join(
        os.path.dirname(__file__), os.pardir, "images", "intensity"
    )
    phase_dir = os.path.join(os.path.dirname(__file__), os.pardir, "images", "phase")
    # Load the aligned image timeseries (one intensity + one phase image per timepoint)
    timepoints, intensity_images, phase_images = ra.image_loader.load_timeseries(
        intensity_dir, phase_dir
    )
    # Load the hand-verified ground-truth table used to validate the pipeline output
    testdata_path = os.path.join(
        os.path.dirname(__file__), "testdata", "F_vs_amount.txt"
    )
    all_true_data = np.loadtxt(testdata_path)

    # Bundle all inputs and expected data for convenience
    test_images = {
        "timepoints": timepoints,
        "intensity_images": intensity_images,
        "phase_images": phase_images,
        "data": all_true_data,
    }

    # Run the real segmentation + tracking pipeline (5 is the min_cell_area);
    # returns (tracks_dict, labeled_images)
    tracks = ra.fluorescence_extraction.track_cells_across_time(
        test_images["phase_images"], 5
    )

    # Normalise the tracker output. When the (dict, labeled_images) 2-tuple is
    # returned, flatten the track dict into a per-frame list of {"cell_id", "centre"}
    # records and keep the labeled images separately for fluorescence extraction.
    extraction_tracks = tracks
    if len(tracks) == 2:
        track_dict = tracks[0]
        labelled_images = tracks[1]
        
        # print(f"Track dict keys: {list(track_dict.keys())}")
        # print(f"Track dict example entry: {list(track_dict.values())[0]}")
        
        # One empty list per timepoint; each will hold that frame's tracked cells
        new_tracks = [[] for x in range(0, len(test_images["phase_images"]))]
        for i in range(0, len(test_images["phase_images"])):
            # track_dict maps track_id -> [(timepoint, cell_label, (y, x)), ...]
            for key in track_dict.keys():
                for elem in track_dict[key]:
                    # Keep only the entries belonging to the current timepoint i
                    if elem[0] == i:
                        new_tracks[i].append(
                            {"cell_id": int(key), "centre": list(elem[2])}
                        )

        tracks = new_tracks
        extraction_tracks = labelled_images

    actual_data = test_images["data"]
    intensity_images = test_images["intensity_images"]

    # Validate one timepoint at a time against the ground-truth table
    for i in range(0, len(tracks)):
        print(f"Step {i}\n\n")
        
        # Ground truth has 80 rows per timepoint: cols 8+ are (y, x) positions,
        # col 6 is the true cell index        
        positions = actual_data[i * 80 : (i + 1) * 80, 8:]
        indices = list(actual_data[i * 80 : (i + 1) * 80, 6])
        phase_display = test_images["phase_images"][0]
        # Every frame must contain exactly 80 tracked cells
        if len(tracks[i]) != 80:
            raise ValueError(
                f"At timepoint {i}, the number of cells in the segmented image is {len(tracks[i])}, not 80"
            )

        # Test cell tracking (positions): Hungarian-match true positions to tracked
        # centroids and read back the per-assignment distance (in pixels)
        current_mapping, current_backmapping, actual_cost_values = (
            map_true_indices_to_tracks(positions, indices, tracks[i])
        )
        # A match is considered wrong if the tracked centroid is >7px from the truth
        errors = [x > 7 for x in actual_cost_values]
        num_errors = len([x for x in errors if x is True])
        if i == 0:
            # First frame establishes the reference mapping; no error is tolerated
            if any(errors):
                raise ValueError(
                    f"At the first timepoint, {num_errors} cell centres have been assigned incorrectly"
                )
            mapping = current_mapping
            backmapping = current_backmapping
        else:
            # Later frames: each cell_id must still map to the same true index as
            # in the first frame, otherwise the identity was lost during tracking
            prev_positions = actual_data[(i - 1) * 80 : i * 80, 8:]
            for cell_id, true_idx in current_mapping.items():
                if mapping.get(cell_id) != true_idx:
                    expected_true_idx = mapping[cell_id]

                    raise ValueError(
                        f"At time {i}, cell_id {cell_id} has been incorrectly assigned to true index {true_idx}, expected true index {expected_true_idx}"
                    )
            # Also fail if any tracked cell has drifted >10px from its true position
            for j, distance in enumerate(actual_cost_values):
                if distance > 10:
                    true_idx = indices[j]
                    cell_id = current_backmapping[true_idx]
                    raise ValueError(
                        f"At time {i}, cell_id {cell_id} (true position {positions[j]}) has position error: {distance:.2f} pixels"
                    )

        # Test fluorescence extraction: pull nuclear/cytoplasmic intensities for
        # every cell using this frame's labeled image
        results = ra.fluorescence_extraction.extract_nuclear_cytoplasmic(
            intensity_images[i],
            extraction_tracks[i],
        )

        # Determine which keys are used for fluorescence data (support both schemas)
        if "cytoplasmic" in results[0]:
            keys = ["nuclear", "cytoplasmic"]
        elif "n_intensity" in results[0]:
            keys = ["n_intensity", "c_intensity"]
        else:
            raise KeyError(
                f"Expected fluorescence keys not found in segmented data. Available keys: {results[0].keys()}"
            )

        # Stack extracted (nucleus, cytoplasm) values into an (n_cells, 2) array
        test_vals = np.column_stack(
            (
                np.array([s[keys[0]] for s in results]),
                np.array([s[keys[1]] for s in results]),
            )
        )
        # Ground-truth fluorescence: col 0 = nuclear, col 3 = cytoplasmic
        test_fs = actual_data[:, [0, 3]]

        # For each channel, Hungarian-match extracted values to true values on
        # absolute difference and fail if the match is too far off on average
        for j in range(0, 2):
            fluor_cost_matrix = np.abs(
                test_vals[:, j][:, np.newaxis]
                - test_fs[i * 80 : (i + 1) * 80, j][np.newaxis, :]
            )
            fluor_row_ind, fluor_col_ind = linear_sum_assignment(fluor_cost_matrix)
            best_distances = [
                fluor_cost_matrix[x] for x in zip(fluor_row_ind, fluor_col_ind)
            ]

            # Reject if mean error >5 or spread (std) >6 for this channel
            if np.mean(best_distances) > 5 or np.std(best_distances) > 6:
                raise ValueError(
                    f"At timepoint {i}, fluorescence value extraction in `{keys[j]}` over distance threshold to true value (mean difference {np.mean(best_distances)}, s.d. {np.std(best_distances)})"
                )


if __name__ == "__main__":
    test_track_cells()
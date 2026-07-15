"""
Visualise cell segmentation and tracking output.

Renders a labeled (segmented) frame with each cell tinted a distinct colour and
its ``cell_id`` printed at the cell centroid. Useful for eyeballing where
segmentation merges touching cells or drops cells at the border.

Run directly to save a PNG of the first timepoint:

    python scripts/plot_segmentation.py

or import ``plot_segmented_frame`` / ``frame_tracks`` to use elsewhere.
"""

import os

import numpy as np
import matplotlib.pyplot as plt
from skimage.color import label2rgb

import repressilator_analysis as ra


def frame_tracks(track_dict, timepoint):
    """Flatten the tracker's ``{track_id: [(t, label, (y, x)), ...]}`` dict into
    the per-frame ``[{"cell_id", "centre"}, ...]`` records for one timepoint.

    This mirrors the reshaping done in the test so the plot matches what the
    test actually validates.
    """
    records = []
    for track_id, entries in track_dict.items():
        for t, _label, centre in entries:
            if t == timepoint:
                records.append({"cell_id": int(track_id), "centre": list(centre)})
    return records


def plot_segmented_frame(labeled_image, tracks_frame, ax=None, title=None):
    """Draw a labeled image with each cell's ``cell_id`` at its centroid.

    Args:
        labeled_image: 2D integer array where each cell has a unique label
            (e.g. an element of the list returned by ``track_cells_across_time``).
        tracks_frame: list of ``{"cell_id": int, "centre": [y, x]}`` for this frame.
        ax: optional matplotlib Axes to draw into; created if omitted.
        title: optional axes title.

    Returns:
        The matplotlib Axes the frame was drawn on.
    """
    if ax is None:
        _fig, ax = plt.subplots(figsize=(9, 9))

    # Tint each label a distinct colour over a black background
    ax.imshow(label2rgb(labeled_image, bg_label=0, bg_color=(0, 0, 0)))

    # Annotate each tracked cell with its id at the (y, x) centroid
    for cell in tracks_frame:
        y, x = cell["centre"]
        ax.text(
            x,
            y,
            str(cell["cell_id"]),
            color="white",
            fontsize=7,
            ha="center",
            va="center",
            bbox=dict(boxstyle="round,pad=0.1", facecolor="black", alpha=0.5, lw=0),
        )

    ax.set_title(title or f"{len(tracks_frame)} cells")
    ax.set_axis_off()
    return ax


def main(timepoint=0, out_path=None):
    intensity_dir = os.path.join(
        os.path.dirname(__file__), os.pardir, "images", "intensity"
    )
    phase_dir = os.path.join(os.path.dirname(__file__), os.pardir, "images", "phase")
    _timepoints, _intensity_images, phase_images = ra.image_loader.load_timeseries(
        intensity_dir, phase_dir
    )

    # Only segment/track up to the timepoint we want to display (faster)
    track_dict, labeled_images = ra.fluorescence_extraction.track_cells_across_time(
        phase_images[: timepoint + 1], 5
    )

    ax = plot_segmented_frame(
        labeled_images[timepoint],
        frame_tracks(track_dict, timepoint),
        title=f"Segmented cells at timepoint {timepoint}",
    )

    if out_path is None:
        out_path = os.path.join(
            os.path.dirname(__file__), os.pardir, f"segmentation_t{timepoint}.png"
        )
    ax.figure.savefig(out_path, dpi=150, bbox_inches="tight")
    print(f"Saved {out_path}  ({len(frame_tracks(track_dict, timepoint))} cells)")


if __name__ == "__main__":
    main()

import os
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D  # noqa: F401 (enables 3D projection in matplotlib)


# Phantom geometry definitions
# Shifted coordinate system: Origin (0, 0, 0) is set at (0, -200, 0) of the original system.
# Therefore, all Y coordinates are shifted by +200 mm (y_new = y_old + 200).
ORIGIN_OFFSET_Y = 200.0

# Base ellipse at y1 = 150.00 mm (formerly -50.00 mm):
# semi-axes a = 35.0 mm (along X), b = 27.5 mm (along Z)
# The phantom has a linear taper of 1:10 (0.1 mm radius increase per mm towards the origin y=0)
A_BASE = 35.0
B_BASE = 27.5
Y_BASE = 150.00
TAPER_RATE = 0.10  # da/d|delta_y| and db/d|delta_y|

# Default Y positions of the 4 electrode rings in the new coordinate system
DEFAULT_RINGS_Y = [150.000, 116.832, 83.665, 50.497]


def get_ellipse_semi_axes(y: float) -> tuple[float, float]:
    """
    Calculate the semi-major axis (a) and semi-minor axis (b) of the elliptical
    surface at coordinate y, based on the phantom's linear 1:10 taper.
    """
    delta_y = abs(y - Y_BASE)
    a = A_BASE + TAPER_RATE * delta_y
    b = B_BASE + TAPER_RATE * delta_y
    return a, b


def compute_quadrant_arc_positions(
    a: float, b: float, y: float, num_electrodes: int = 4
) -> pd.DataFrame:
    """
    Computes equispaced electrode positions along the circumference of one quadrant
    (third quadrant: x <= 0, z <= 0) of an ellipse with semi-axes (a, b) at height y.
    Positions are spaced at equal arc length (L/8, 3L/8, 5L/8, 7L/8) so that
    when mirrored across both axes, all 4 * num_electrodes around the full ellipse
    have exactly equal spacing.
    """
    # High-resolution numerical integration of arc length along the quadrant
    num_samples = 10000
    t_samples = np.linspace(0, np.pi / 2, num_samples)
    # Parametric curve: x(t) = -a * cos(t), z(t) = -b * sin(t)
    # Arc element ds = sqrt( (dx/dt)^2 + (dz/dt)^2 ) dt = sqrt( a^2 sin^2(t) + b^2 cos^2(t) ) dt
    ds = np.sqrt((a * np.sin(t_samples)) ** 2 + (b * np.cos(t_samples)) ** 2)
    dt = np.diff(t_samples)
    arc_length = np.concatenate([[0.0], np.cumsum(0.5 * (ds[:-1] + ds[1:]) * dt)])
    total_quadrant_length = arc_length[-1]

    # Target arc lengths for equispaced electrodes
    target_arcs = (np.arange(num_electrodes) + 0.5) * (total_quadrant_length / num_electrodes)
    t_electrodes = np.interp(target_arcs, arc_length, t_samples)

    x = -a * np.cos(t_electrodes)
    z = -b * np.sin(t_electrodes)
    y_arr = np.full(num_electrodes, y)

    return pd.DataFrame(
        {
            "x": np.round(x, 3),
            "y": np.round(y_arr, 3),
            "z": np.round(z, 3),
        }
    )


def load_electrodes(csv_path: str | Path, auto_shift_y: bool = True) -> pd.DataFrame:
    """
    Load electrode coordinates from a CSV file.
    Expects comma-separated values for x, y, and z coordinates.
    Lines starting with '#' are treated as comments.
    If auto_shift_y is True and Y coordinates are detected to be in the unshifted
    system (y < 0), shifts them automatically by +200 mm along Y.
    """
    csv_path = Path(csv_path)
    if not csv_path.is_file():
        raise FileNotFoundError(f"Electrode CSV not found at: {csv_path}")

    df = pd.read_csv(
        csv_path,
        comment="#",
        header=None,
        names=["x", "y", "z"],
        skip_blank_lines=True,
    ).dropna()

    df = df.astype({"x": float, "y": float, "z": float})

    # Automatically shift Y if negative values from the old system are detected
    if auto_shift_y and (df["y"].max() < 0):
        print(f"Old coordinate system detected (Y < 0). Shifting Y by +{ORIGIN_OFFSET_Y} mm.")
        df["y"] = df["y"] + ORIGIN_OFFSET_Y

    return df


def complete_and_expand_rings(
    df: pd.DataFrame,
    target_y_levels: list[float] | None = None,
    num_per_quadrant: int = 4,
) -> pd.DataFrame:
    """
    Ensures all 4 rings (y1=150.000, y2=116.832, y3=83.665, y4=50.497 mm)
    have complete sets of quadrant electrodes (num_per_quadrant each).
    Preserves existing coordinates from CSV and generates any missing electrodes
    using the scaled ellipse arc-length model.
    """
    if target_y_levels is None:
        target_y_levels = DEFAULT_RINGS_Y

    rings = []

    for y_target in target_y_levels:
        # Check if electrodes at this y level exist in df (tolerance 0.1 mm)
        existing_ring = df[np.isclose(df["y"], y_target, atol=0.1)].copy()

        if len(existing_ring) == num_per_quadrant:
            rings.append(existing_ring)
        elif 0 < len(existing_ring) < num_per_quadrant:
            a, b = get_ellipse_semi_axes(y_target)
            ideal_ring = compute_quadrant_arc_positions(a, b, y_target, num_per_quadrant)

            completed_ring = pd.concat(
                [existing_ring, ideal_ring.iloc[len(existing_ring) :]],
                ignore_index=True,
            )
            rings.append(completed_ring)
        else:
            a, b = get_ellipse_semi_axes(y_target)
            new_ring = compute_quadrant_arc_positions(a, b, y_target, num_per_quadrant)
            rings.append(new_ring)

    return pd.concat(rings, ignore_index=True)


def mirror_electrodes(df: pd.DataFrame) -> dict[str, pd.DataFrame]:
    """
    Mirrors electrode coordinates across:
      1. YZ plane (x -> -x, y -> y, z -> z)
      2. YX plane (x -> x, y -> y, z -> -z)
      3. Both planes (x -> -x, y -> y, z -> -z)

    Returns a dictionary with dataframes for each quadrant and a combined dataframe.
    """
    original = df.copy()
    original["quadrant"] = "Q3 (Original: -X, -Z)"

    # Mirror across YZ plane (x -> -x)
    mirror_yz = df.copy()
    mirror_yz["x"] = -mirror_yz["x"]
    mirror_yz["quadrant"] = "Q4 (Mirrored YZ: +X, -Z)"

    # Mirror across YX plane (z -> -z)
    mirror_yx = df.copy()
    mirror_yx["z"] = -mirror_yx["z"]
    mirror_yx["quadrant"] = "Q2 (Mirrored YX: -X, +Z)"

    # Mirror across both YZ and YX planes (x -> -x, z -> -z)
    mirror_both = df.copy()
    mirror_both["x"] = -mirror_both["x"]
    mirror_both["z"] = -mirror_both["z"]
    mirror_both["quadrant"] = "Q1 (Mirrored Both: +X, +Z)"

    # Combine all 4 quadrants and drop duplicates
    all_electrodes = pd.concat(
        [original, mirror_yz, mirror_yx, mirror_both], ignore_index=True
    ).drop_duplicates(subset=["x", "y", "z"])

    return {
        "original": original,
        "mirror_yz": mirror_yz,
        "mirror_yx": mirror_yx,
        "mirror_both": mirror_both,
        "all": all_electrodes,
    }


def set_axes_equal_3d(ax: plt.Axes):
    """
    Set 3D plot axes to equal scale so that the elliptical geometry is not distorted.
    """
    limits = np.array([ax.get_xlim3d(), ax.get_ylim3d(), ax.get_zlim3d()])
    spans = np.abs(limits[:, 1] - limits[:, 0])
    max_span = np.max(spans)
    centers = np.mean(limits, axis=1)

    ax.set_xlim3d([centers[0] - max_span / 2, centers[0] + max_span / 2])
    ax.set_ylim3d([centers[1] - max_span / 2, centers[1] + max_span / 2])
    ax.set_zlim3d([centers[2] - max_span / 2, centers[2] + max_span / 2])


def plot_electrodes_3d(
    electrode_groups: dict[str, pd.DataFrame],
    color_by: str = "ring",
    connect_rings: bool = True,
    show_origin: bool = True,
    show_legend: bool = True,
):
    """
    Plot the electrode positions in 3D using matplotlib.

    Parameters:
      electrode_groups: Dictionary returned by mirror_electrodes
      color_by: 'ring' to color by height / ring, or 'quadrant' to color by symmetry quadrant
      connect_rings: Whether to draw closed elliptical outline loops around each ring
      show_origin: Whether to mark the origin (0, 0, 0)
      show_legend: Whether to display the plot legend
    """
    fig = plt.figure(figsize=(12, 9))
    ax = fig.add_subplot(111, projection="3d")
    all_df = electrode_groups["all"]
    unique_y = np.sort(all_df["y"].unique())

    if color_by == "quadrant":
        quadrant_styles = {
            "original": {"label": "Q3: Original (-X, -Z)", "color": "#1f77b4", "marker": "o", "s": 45},
            "mirror_yz": {"label": "Q4: Mirrored YZ (+X, -Z)", "color": "#ff7f0e", "marker": "^", "s": 45},
            "mirror_yx": {"label": "Q2: Mirrored YX (-X, +Z)", "color": "#2ca02c", "marker": "s", "s": 45},
            "mirror_both": {"label": "Q1: Mirrored Both (+X, +Z)", "color": "#d62728", "marker": "d", "s": 45},
        }
        for key, style in quadrant_styles.items():
            sub_df = electrode_groups[key]
            ax.scatter(
                sub_df["x"],
                sub_df["y"],
                sub_df["z"],
                label=style["label"],
                color=style["color"],
                marker=style["marker"],
                s=style["s"],
                depthshade=False,
            )
    else:  # Color by ring
        ring_colors = ["#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd", "#8c564b"]
        for idx, y_val in enumerate(unique_y):
            sub_df = all_df[np.isclose(all_df["y"], y_val)]
            c = ring_colors[idx % len(ring_colors)]
            ax.scatter(
                sub_df["x"],
                sub_df["y"],
                sub_df["z"],
                label=f"Ring {idx + 1} (Y = {y_val:.2f} mm, N={len(sub_df)})",
                color=c,
                marker="o",
                s=50,
                depthshade=False,
            )

    # Draw closed elliptical contour for each ring
    if connect_rings:
        for idx, y_val in enumerate(unique_y):
            ring = all_df[np.isclose(all_df["y"], y_val)].copy()
            angles = np.arctan2(ring["z"], ring["x"])
            ring = ring.assign(angle=angles).sort_values("angle")

            x_ring = np.append(ring["x"].to_numpy(), ring["x"].iloc[0])
            y_ring = np.append(ring["y"].to_numpy(), ring["y"].iloc[0])
            z_ring = np.append(ring["z"].to_numpy(), ring["z"].iloc[0])

            line_color = "gray" if color_by == "quadrant" else ring_colors[idx % len(ring_colors)]
            ax.plot(
                x_ring,
                y_ring,
                z_ring,
                linestyle="--",
                alpha=0.65,
                color=line_color,
                label=f"Outline @ Y = {y_val:.2f} mm" if color_by == "quadrant" else None,
            )

    # Plot origin (0, 0, 0)
    if show_origin:
        ax.scatter(
            [0],
            [0],
            [0],
            color="black",
            marker="x",
            s=100,
            linewidths=2.5,
            label="Origin (0, 0, 0)",
            depthshade=False,
        )

    ax.set_xlabel("X (mm)", fontsize=11, labelpad=10)
    ax.set_ylabel("Y (mm)", fontsize=11, labelpad=10)
    ax.set_zlabel("Z (mm)", fontsize=11, labelpad=10)
    total_count = len(all_df)
    ax.set_title(
        f"3D Electrode Configuration (Centered on Origin (0, -200, 0) -> Y shifted by +200 mm)\n"
        f"{len(unique_y)} Rings, {total_count} Electrodes Total",
        fontsize=13,
        pad=15,
    )

    if show_legend:
        ax.legend(loc="upper right", bbox_to_anchor=(1.30, 1.0))

    set_axes_equal_3d(ax)
    plt.tight_layout()
    return fig, ax


def save_electrodes_to_csv(df_all: pd.DataFrame, output_path: str | Path):
    """
    Saves all electrode positions to a CSV file.
    Format per row: layer_index, electrode_index, x, y, z
    Layer 1 is the top layer (Y = 150.000 mm) down to Layer 4 (Y = 50.497 mm).
    Electrode indices run 1-16 counter-clockwise around each layer's perimeter.
    """
    output_path = Path(output_path)
    unique_y = np.sort(df_all["y"].unique())[::-1]  # from top layer (Y=150) down to bottom (Y=50)

    lines = []
    for layer_idx, y_val in enumerate(unique_y, start=1):
        ring = df_all[np.isclose(df_all["y"], y_val)].copy()
        # Order angularly (counter-clockwise)
        angles = np.arctan2(ring["z"], ring["x"])
        # Shift [-pi, pi] to [0, 2*pi]
        angles = np.where(angles < 0, angles + 2 * np.pi, angles)
        ring = ring.assign(angle=angles).sort_values("angle")

        for elec_idx, (_, row) in enumerate(ring.iterrows(), start=1):
            lines.append(f"{layer_idx}, {elec_idx}, {row['x']:7.3f}, {row['y']:8.3f}, {row['z']:7.3f}")

    with open(output_path, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")

    print(f"Saved {len(df_all)} final electrode coordinates to: {output_path}")


def main():
    script_dir = Path(__file__).resolve().parent
    csv_file = script_dir / "electrodes.csv"
    output_csv = script_dir / "all_electrodes.csv"

    print(f"Loading base electrodes from: {csv_file}")
    df_raw = load_electrodes(csv_file, auto_shift_y=True)
    print(f"Loaded {len(df_raw)} quadrant coordinates from CSV.")

    # Expand to complete all 4 rings (16 quadrant electrodes total)
    df_quadrant_complete = complete_and_expand_rings(df_raw)
    print("\nCompleted Quadrant Electrodes (4 rings x 4 electrodes):")
    for y_val in DEFAULT_RINGS_Y:
        ring = df_quadrant_complete[np.isclose(df_quadrant_complete["y"], y_val)]
        a, b = get_ellipse_semi_axes(y_val)
        print(f"\n--- Ring @ Y = {y_val:.3f} mm (a={a:.3f} mm, b={b:.3f} mm) ---")
        for i, row in ring.iterrows():
            print(f"  e{i % 4 + 1}: x = {row['x']:7.3f}, y = {row['y']:8.3f}, z = {row['z']:7.3f}")

    # Mirror across YZ and YX planes
    groups = mirror_electrodes(df_quadrant_complete)
    total_electrodes = len(groups["all"])
    print(f"\nTotal electrodes after mirroring in YZ and YX planes: {total_electrodes}")

    # Save all final 64 points to CSV
    save_electrodes_to_csv(groups["all"], output_csv)

    print("\nPlotting 3D electrodes...")
    fig, ax = plot_electrodes_3d(groups, color_by="ring", connect_rings=True, show_origin=True)
    plt.show()


if __name__ == "__main__":
    main()

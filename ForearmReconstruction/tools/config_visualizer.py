import argparse
import csv
import math
from pathlib import Path
from matplotlib import pyplot as plt


def load_config(csv_path):
    electrodes = []
    with open(csv_path, mode="r", newline="", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        for row in reader:
            electrodes.append({
                "electrode_id": int(row["electrode_id"]),
                "x": float(row["x"]),
                "y": float(row["y"]),
                "z": float(row["z"]),
                "board_id": int(row["board_id"]),
            })
    return electrodes


def _compute_z_scaled_positions(electrodes, r_inner=2.2, r_outer=5.8):
    """
    Map each electrode's individual z-coordinate onto a radial ring scale
    [r_outer -> r_inner] (outer = lowest z, inner = highest z) while preserving
    its angular position and the cross-section's X/Y aspect ratio.
    """
    zs = [e["z"] for e in electrodes]
    z_min, z_max = min(zs), max(zs)
    z_span = z_max - z_min

    if z_span < 1e-9:
        return [(e["x"], e["y"]) for e in electrodes], None

    max_ax = max((abs(e["x"]) for e in electrodes), default=1.0) or 1.0
    max_ay = max((abs(e["y"]) for e in electrodes), default=1.0) or 1.0
    mean_r = 0.5 * (max_ax + max_ay)
    ax_ratio = max_ax / mean_r
    ay_ratio = max_ay / mean_r

    def radius_for_z(z_val):
        t = (z_val - z_min) / z_span
        return r_outer - t * (r_outer - r_inner)

    positions = []
    phis = []
    for e in electrodes:
        phi = math.atan2(e["y"] / ay_ratio, e["x"] / ax_ratio)
        phis.append(phi)
        rz = radius_for_z(e["z"])
        positions.append((rz * ax_ratio * math.cos(phi), rz * ay_ratio * math.sin(phi)))

    # Pick a label ray angle with maximum angular clearance from electrodes on the inner rings
    inner_phis = [
        math.atan2(e["y"] / ay_ratio, e["x"] / ax_ratio)
        for e in electrodes
        if (e["z"] - z_min) / z_span >= 0.65
    ] or phis

    best_angle = -0.5 * math.pi
    best_clearance = -1.0
    for k in range(360):
        cand = -math.pi + (2.0 * math.pi * k / 360.0)
        clearance = min(
            abs((cand - p + math.pi) % (2.0 * math.pi) - math.pi)
            for p in inner_phis
        )
        if clearance > best_clearance:
            best_clearance = clearance
            best_angle = cand

    guide_meta = {
        "z_min": z_min,
        "z_max": z_max,
        "ax_ratio": ax_ratio,
        "ay_ratio": ay_ratio,
        "radius_for_z": radius_for_z,
        "label_angle": best_angle,
    }
    return positions, guide_meta


def plot_config_2d(
    electrodes,
    title="Electrode Placement (Top-Down 2D View)",
    save_path=None,
    use_z_radial=True,
):
    # Sort by z ascending so higher z (top rings) are drawn on top if any overlap occurs
    electrodes = sorted(electrodes, key=lambda e: e["z"])

    if use_z_radial:
        xy_coords, guide_meta = _compute_z_scaled_positions(electrodes)
    else:
        xy_coords, guide_meta = [(e["x"], e["y"]) for e in electrodes], None

    pos_by_id = {
        e["electrode_id"]: xy
        for e, xy in zip(electrodes, xy_coords)
    }

    board_ids = sorted(set(e["board_id"] for e in electrodes))
    cmap = plt.get_cmap("tab10")
    board_colors = {b_id: cmap(i % 10) for i, b_id in enumerate(board_ids)}

    fig, ax = plt.subplots(figsize=(9.5, 9.5))

    # Draw dashed z-level guide contours when z-radial mapping is active
    if guide_meta is not None:
        uniq_z = sorted(set(round(e["z"], 3) for e in electrodes))
        if len(uniq_z) > 16:
            z_guides = [
                guide_meta["z_min"] + i * (guide_meta["z_max"] - guide_meta["z_min"]) / 4.0
                for i in range(5)
            ]
        else:
            z_guides = uniq_z

        n_pts = 240
        thetas = [2.0 * math.pi * i / n_pts for i in range(n_pts + 1)]
        ax_r = guide_meta["ax_ratio"]
        ay_r = guide_meta["ay_ratio"]
        lbl_ang = guide_meta["label_angle"]

        for zv in z_guides:
            rz = guide_meta["radius_for_z"](zv)
            gx = [rz * ax_r * math.cos(t) for t in thetas]
            gy = [rz * ay_r * math.sin(t) for t in thetas]
            ax.plot(
                gx,
                gy,
                linestyle="--",
                linewidth=0.9,
                color="#b0b8c4",
                alpha=0.75,
                zorder=1,
            )
            lx = rz * ax_r * math.cos(lbl_ang)
            ly = rz * ay_r * math.sin(lbl_ang)
            ax.text(
                lx,
                ly,
                f"z={zv:.1f}",
                fontsize=7.0,
                color="#4a5568",
                ha="center",
                va="center",
                zorder=2,
                bbox=dict(
                    boxstyle="round,pad=0.12",
                    facecolor="white",
                    edgecolor="none",
                    alpha=0.8,
                ),
            )

    # Plot by board_id to build clean legend entries
    for b_id in board_ids:
        b_elecs = [e for e in electrodes if e["board_id"] == b_id]
        xs = [pos_by_id[e["electrode_id"]][0] for e in b_elecs]
        ys = [pos_by_id[e["electrode_id"]][1] for e in b_elecs]
        ax.scatter(
            xs,
            ys,
            s=360,
            color=board_colors[b_id],
            edgecolors="black",
            linewidths=1.2,
            label=f"Board {b_id}",
            zorder=3,
        )

    # Draw electrode_id inside each circle
    for e in electrodes:
        px, py = pos_by_id[e["electrode_id"]]
        ax.text(
            px,
            py,
            str(e["electrode_id"]),
            ha="center",
            va="center",
            color="white",
            fontsize=8.5,
            fontweight="bold",
            zorder=4,
        )

    ax.set_aspect("equal", adjustable="box")
    if guide_meta is not None:
        ax.set_xlabel("X (radial ring position scaled by electrode Z: outer = low Z, inner = high Z)")
    else:
        ax.set_xlabel("X")
    ax.set_ylabel("Y")
    ax.set_title(title)
    ax.grid(True, linestyle=":", alpha=0.45, zorder=0)
    ax.legend(title="Board ID", loc="upper right", markerscale=0.75)

    # Add a small margin so circles near the edge aren't clipped
    ax.margins(0.08)
    plt.tight_layout()

    if save_path:
        plt.savefig(save_path, dpi=200)
        print(f"Saved plot to {save_path}")
    else:
        plt.show()


def main():
    default_csv = Path(__file__).parent.parent / "configs" / "config_hcp_rhombic_lattice_shifted_renumbered.csv"
    parser = argparse.ArgumentParser(
        description="Plot a top-down 2D view (X-Y plane, radially scaled by individual electrode Z) of an electrode configuration CSV."
    )
    parser.add_argument(
        "csv_file",
        nargs="?",
        default=str(default_csv),
        help="Path to the electrode configuration CSV file (default: ../configs/config_hcp_rhombic_lattice_shifted.csv)",
    )
    parser.add_argument(
        "--save",
        "-s",
        default=None,
        help="Optional path to save the figure as an image instead of displaying interactively",
    )
    parser.add_argument(
        "--raw-xy",
        action="store_true",
        help="Plot unscaled physical (X, Y) coordinates without Z-dependent radial ring spacing",
    )
    args = parser.parse_args()

    csv_path = Path(args.csv_file)
    electrodes = load_config(csv_path)
    view_tag = "Top View" if args.raw_xy else "Z-Scaled Top View"
    plot_config_2d(
        electrodes,
        title=f"Electrode Configuration ({view_tag}): {csv_path.name}",
        save_path=args.save,
        use_z_radial=not args.raw_xy,
    )


if __name__ == "__main__":
    main()

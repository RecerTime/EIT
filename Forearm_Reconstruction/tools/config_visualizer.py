import argparse
import csv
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


def plot_config_2d(electrodes, title="Electrode Placement (Top-Down 2D View)", save_path=None):
    # Sort by z ascending so higher z (top rings) are drawn on top if any overlap occurs
    electrodes = sorted(electrodes, key=lambda e: e["z"])

    board_ids = sorted(set(e["board_id"] for e in electrodes))
    cmap = plt.get_cmap("tab10")
    board_colors = {b_id: cmap(i % 10) for i, b_id in enumerate(board_ids)}

    fig, ax = plt.subplots(figsize=(9, 9))

    # Plot by board_id to build clean legend entries
    for b_id in board_ids:
        b_elecs = [e for e in electrodes if e["board_id"] == b_id]
        xs = [e["x"] for e in b_elecs]
        ys = [e["y"] for e in b_elecs]
        ax.scatter(
            xs,
            ys,
            s=420,
            color=board_colors[b_id],
            edgecolors="black",
            linewidths=1.2,
            label=f"Board {b_id}",
            zorder=3,
        )

    # Draw electrode_id inside each circle
    for e in electrodes:
        ax.text(
            e["x"],
            e["y"],
            str(e["electrode_id"]),
            ha="center",
            va="center",
            color="white",
            fontsize=8.5,
            fontweight="bold",
            zorder=4,
        )

    ax.set_aspect("equal", adjustable="box")
    ax.set_xlabel("X")
    ax.set_ylabel("Y")
    ax.set_title(title)
    ax.grid(True, linestyle="--", alpha=0.5, zorder=0)
    ax.legend(title="Board ID", loc="upper right", markerscale=0.7)

    # Add a small margin so circles near the edge aren't clipped
    ax.margins(0.1)
    plt.tight_layout()

    if save_path:
        plt.savefig(save_path, dpi=200)
        print(f"Saved plot to {save_path}")
    else:
        plt.show()


def main():
    default_csv = Path(__file__).parent.parent / "configs" / "config_4x16_interleaved_renumbered.csv"
    parser = argparse.ArgumentParser(
        description="Plot a top-down 2D view (X-Y plane) of an electrode configuration CSV."
    )
    parser.add_argument(
        "csv_file",
        nargs="?",
        default=str(default_csv),
        help="Path to the electrode configuration CSV file (default: ../configs/config_4x16_interleaved_renumbered.csv)",
    )
    parser.add_argument(
        "--save",
        "-s",
        default=None,
        help="Optional path to save the figure as an image instead of displaying interactively",
    )
    args = parser.parse_args()

    csv_path = Path(args.csv_file)
    electrodes = load_config(csv_path)
    plot_config_2d(
        electrodes,
        title=f"Electrode Configuration (Top View): {csv_path.name}",
        save_path=args.save,
    )


if __name__ == "__main__":
    main()


import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path

# Load conservation results
input_file = Path(
    "results/tables/alignment_conservation.csv"
)

output_dir = Path("results/figures")
output_dir.mkdir(parents=True, exist_ok=True)

df = pd.read_csv(input_file)

# Each position: 1 = fully conserved, 0 = variable
df["conservation_status"] = df["conserved"].astype(int)

# Calculate rolling conservation across 10 positions
df["rolling_conservation"] = (
    df["conservation_status"]
    .rolling(window=10, min_periods=1)
    .mean() * 100
)

# Figure 1: Conservation by position (two-row status plot)
# Colour-blind-safe Okabe-Ito colours
CONSERVED_COLOUR = "#0072B2"
VARIABLE_COLOUR = "#D55E00"

conserved_df = df[df["conservation_status"] == 1]
variable_df = df[df["conservation_status"] == 0]

with plt.rc_context({
    "font.family": "sans-serif",
    "font.size": 10,
    "axes.titlesize": 12,
    "axes.labelsize": 11,
    "legend.fontsize": 9.5,
}):
    fig, ax = plt.subplots(figsize=(12, 3.5))

    ax.scatter(
        conserved_df["position"],
        conserved_df["conservation_status"],
        marker="s",
        s=42,
        color=CONSERVED_COLOUR,
        edgecolors="white",
        linewidths=0.4,
        label=f"Fully conserved (n = {len(conserved_df)})",
        zorder=3,
    )
    ax.scatter(
        variable_df["position"],
        variable_df["conservation_status"],
        marker="s",
        s=42,
        color=VARIABLE_COLOUR,
        edgecolors="white",
        linewidths=0.4,
        label=f"Variable (n = {len(variable_df)})",
        zorder=3,
    )

    n_positions = int(df["position"].max())
    ax.set_xlim(0.5, n_positions + 0.5)
    ax.set_xticks([1] + list(range(10, n_positions + 1, 10)) + [n_positions])
    ax.set_xticks(df["position"], minor=True)
    ax.tick_params(axis="x", which="minor", length=2, color="0.6")

    ax.set_ylim(-0.6, 1.6)
    ax.set_yticks([0, 1], ["Variable", "Fully conserved"])
    ax.tick_params(axis="y", length=0)

    ax.grid(axis="x", which="major", color="0.88", linewidth=0.7, zorder=0)
    ax.set_axisbelow(True)
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)

    ax.set_xlabel("Amino acid position")
    ax.set_ylabel("Conservation status")
    ax.set_title(
        "Cytochrome c: Per-Position Conservation Across Five Vertebrate Species",
        pad=28,
    )
    ax.legend(
        loc="lower center",
        bbox_to_anchor=(0.5, 1.0),
        ncol=2,
        frameon=False,
        handletextpad=0.3,
        columnspacing=1.8,
    )

    fig.tight_layout()
    fig.savefig(
        output_dir / "cytochrome_c_conservation_by_position.png",
        dpi=300,
        bbox_inches="tight",
    )
    plt.close(fig)

# Figure 2: Rolling conservation
plt.figure(figsize=(13, 5))

plt.plot(
    df["position"],
    df["rolling_conservation"],
)

plt.xlabel("Amino acid position")
plt.ylabel("Conservation in rolling 10-position window (%)")
plt.title("Local Sequence Conservation Along Cytochrome c")
plt.ylim(0, 105)
plt.tight_layout()

plt.savefig(
    output_dir / "cytochrome_c_rolling_conservation.png",
    dpi=300
)

plt.close()

print("Visualisation completed!")
print("Figures saved:")
print(" - cytochrome_c_conservation_by_position.png")
print(" - cytochrome_c_rolling_conservation.png")

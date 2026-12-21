"""Draw a full specimen tree with the original signed branch lengths."""

from pathlib import Path

import matplotlib.pyplot as plt
from Bio.Phylo.BaseTree import Tree
from matplotlib.lines import Line2D


def plot_nj_tree(
    tree: Tree, species_by_id: dict[str, str], title: str,
    output: Path, flagged_id: str | None = None,
) -> None:
    """Export an unrooted NJ tree displayed in a rectangular layout."""
    names = sorted(set(species_by_id.values()))
    colors = dict(zip(names, plt.get_cmap("Dark2").colors, strict=False))
    tips = tree.get_terminals()
    depth = tree.depths()
    rows = {tip: i for i, tip in enumerate(tips)}
    for node in tree.get_nonterminals(order="postorder"):
        rows[node] = (rows[node.clades[0]] + rows[node.clades[-1]]) / 2

    fig, ax = plt.subplots(figsize=(10, max(5, len(tips) * 0.24 + 2.4)))
    for node in tree.get_nonterminals():
        ax.vlines(depth[node], rows[node.clades[0]], rows[node.clades[-1]],
                  color="#536176", linewidth=0.8)
        for child in node.clades:
            negative = (child.branch_length or 0) < -1e-12
            ax.hlines(rows[child], depth[node], depth[child],
                      color="#ba2337" if negative else "#536176",
                      linestyle="dashed" if negative else "solid", linewidth=0.8)

    for tip in tips:
        flagged = tip.name == flagged_id
        if flagged:
            ax.scatter(depth[tip], rows[tip], s=28, color="#ba2337", zorder=3)
        # "A. bisporus MH856148.1" is readable without the colour legend.
        genus, _, epithet = species_by_id[tip.name].partition(" ")
        label = f"{genus[0]}. {epithet}  {tip.name.removeprefix('ncbi_')}"
        ax.annotate(
            f"{label} *" if flagged else label, (depth[tip], rows[tip]),
            xytext=(6, 0), textcoords="offset points", va="center",
            fontsize=9, fontweight="bold" if flagged else "normal",
            color=colors[species_by_id[tip.name]],
        )

    ax.set_ylim(len(tips) - 0.25, -0.75)
    left, right = min(depth.values()), max(depth.values())
    span = max(right - left, 0.01)
    ax.set_xlim(left - 0.025 * span, right + 0.42 * span)
    ax.set_yticks([])
    ax.set_xlabel("Branch-length coordinate (p-distance units)")
    ax.spines[["left", "top", "right"]].set_visible(False)
    legend = [Line2D([], [], color=colors[name], linewidth=2, label=name) for name in names]
    fig.legend(handles=legend, loc="upper center", bbox_to_anchor=(0.5, 0.951),
               ncol=3, fontsize=9, frameon=False)
    fig.suptitle(title, fontsize=14, y=0.992)
    caption = "Unrooted tree shown in rectangular layout. Dashed red branches have negative length."
    if flagged_id in species_by_id:
        caption += "  * Accession under review."
    fig.text(0.5, 0.976, caption, ha="center", fontsize=9)
    fig.tight_layout(rect=(0, 0, 1, 0.925))
    fig.savefig(output.with_suffix(".png"), dpi=300)
    fig.savefig(output.with_suffix(".svg"), metadata={"Date": None})
    plt.close(fig)

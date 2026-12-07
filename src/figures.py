"""Figures for the report and presentation.

Every figure reads a committed table from results/tables/ rather than refitting,
so what is plotted is exactly what is reported.

Outputs, under results/figures/:
    fig1_score_scatter.png       the two features and where LOF variants sit
    fig2_paired_differences.png  each model vs ESM-1b, with bootstrap CIs
    fig3_recall_by_rna.png       recall split by RNA depletion
    fig4_conflicting.png         the 11 variants ESM-1b cannot separate
    fig5_fpr_sweep.png           recall across false-positive budgets
    fig6_rna_cutoff.png          effect size vs RNA-depletion cutoff
"""
import textwrap
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from config import ANALYSIS_TABLE, TABLES, FIGURES

_df = pd.read_csv(ANALYSIS_TABLE)
N_LOF = int(_df["y"].sum())
N_DEP = int((_df["y"].eq(1) & _df["rna_depleted"]).sum())

# categorical slots, fixed order, never cycled
BLUE, ORANGE, AQUA, YELLOW, MAGENTA = "#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac"
INK, MUTED, GRID, GREY = "#191919", "#666666", "#f0f0f0", "#8a8a8a"

MODEL_COLOR = {"esm_only": BLUE, "or_rule": ORANGE, "combined": AQUA,
               "tree": YELLOW, "spliceai_only": MAGENTA}
MODEL_ORDER = ["esm_only", "or_rule", "combined", "tree", "spliceai_only"]
LABEL = {"esm_only": "ESM-1b", "or_rule": "OR Rule", "combined": "Combined",
         "tree": "Tree", "spliceai_only": "SpliceAI"}
WIDTH = 6.6          # one figure width, so slides line up
plt.rcParams.update({
    "font.size": 9, "axes.titlesize": 11, "axes.labelsize": 9.5,
    "xtick.labelsize": 8.5, "ytick.labelsize": 8.5, "legend.fontsize": 8.5,
    "figure.dpi": 110, "savefig.dpi": 200,
})


def _style(ax, xlabel="", ylabel="", title=""):
    """Recessive axes and grid; the data should be the darkest thing on screen."""
    ax.set_xlabel(xlabel, color=MUTED)
    ax.set_ylabel(ylabel, color=MUTED)
    if title:
        ax.set_title(title, color=INK, loc="left", pad=10)
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color(GRID)
    ax.tick_params(colors=MUTED, length=0)
    ax.set_axisbelow(True)

def _note(fig, text, width=105):
    """Footnote under the axes, wrapped so a long note cannot stretch the canvas."""
    fig.text(0.01, -0.035, textwrap.fill(text, width),
             fontsize=7.5, color=MUTED, va="top")

def _save(fig, name):
    fig.tight_layout()
    path = FIGURES / name
    fig.savefig(path, dpi=200, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"  wrote {path.name}")


def fig1_score_scatter(df: pd.DataFrame) -> None:
    """The two features, coloured by measured outcome.
    Shows why SpliceAI alone is weak, most LOF variants sit at delta 0 - while
    making the top-left corner (damaging by both scores) visible.
    """
    fig, ax = plt.subplots(figsize=(WIDTH, 4.3))
    for y, color, marker, name in ((0, BLUE, "o", "Functional"),
                                   (1, ORANGE, "^", "Loss of Function")):
        s = df[df["y"] == y]
        ax.scatter(s["esm1b_score"], s["spliceai_max_delta"], s=10, alpha=0.5,
                   c=color, marker=marker, linewidths=0, label=f"{name} (n={len(s)})")
    ax.axhline(0.2, color=MUTED, lw=1, ls="--")
    ax.text(ax.get_xlim()[0] + 0.3, 0.225, "SpliceAI 0.2", color=MUTED, fontsize=7.5)
    _style(ax, "ESM-1b Score (Lower = More Damaging)", "SpliceAI Max Delta",
           "ESM-1b and SpliceAI scores are nearly uncorrelated "
           "(Spearman rho = -0.05)")
    leg = ax.legend(frameon=False, labelcolor=INK, loc="upper left", markerscale=2.2)
    for h in leg.legend_handles:
        h.set_alpha(1)
    _note(fig, "Of the 299 loss-of-function variants flagged by either model at a target 5% "
               "false-positive rate, only 19 (6%) are flagged by both.")
    _save(fig, "fig1_score_scatter.png")

def fig2_paired_differences(diffs: pd.DataFrame) -> None:
    """Each model minus ESM-1b, with exon-clustered 95% CIs.
    The main result: nothing separates overall, three models separate among
    RNA-depleted variants.
    """
    subsets = [("all", f"All LOF Variants (n = {N_LOF})", GREY),
           ("rna_depleted", f"RNA-Depleted LOF Only (n = {N_DEP})", ORANGE)]
    fig, axes = plt.subplots(1, 2, figsize=(WIDTH * 1.55, 3.4), sharex=True)
    
    for ax, (key, title, color) in zip(axes, subsets):
        d = diffs[diffs["subset"] == key].set_index("model").reindex(
            [m for m in MODEL_ORDER if m != "esm_only"]).dropna(subset=["difference"])
        ypos = range(len(d))
        ax.axvline(0, color=MUTED, lw=1)
        ax.errorbar(d["difference"] * 100, ypos,
                    xerr=[(d["difference"] - d["ci_low"]) * 100,
                          (d["ci_high"] - d["difference"]) * 100],
                    fmt="o", ms=7, lw=2, color=color, ecolor=color, capsize=0,
                    markeredgecolor="white", markeredgewidth=1.5)
        for i, (m, r) in enumerate(d.iterrows()):
            sig = bool(r["excludes_zero"])
            ax.text(r["ci_high"] * 100 + 3, i,
                    f"{r['difference'] * 100:+.1f}{'*' if sig else ''}",
                    va="center", fontsize=8.5, color=INK,
                    fontweight="bold" if sig else "normal")
        ax.set_yticks(list(ypos))
        ax.set_yticklabels([LABEL[m] for m in d.index])
        ax.invert_yaxis()          # read top-down in MODEL_ORDER
        _style(ax, "Difference in Recall vs. ESM-1b (Percentage Points)", "", title)
        ax.grid(axis="x", color=GRID, lw=0.8)
        ax.set_xlim(-75, 85)
    _note(fig, "Bold and * mark differences whose 95% CI excludes zero. Intervals from "
               "2,000 exon-clustered bootstrap resamples (13 exons).")
    _save(fig, "fig2_paired_differences.png")


def fig3_recall_by_rna(cis: pd.DataFrame) -> None:
    """Recall among LOF variants, split by RNA depletion, with 95% CIs.

    Error bars included so this figure stands alone on a slide without
    figure 2 beside it.
    """
    piv = cis.pivot(index="model", columns="subset", values="recall").reindex(MODEL_ORDER)
    lo = cis.pivot(index="model", columns="subset", values="ci_low").reindex(MODEL_ORDER)
    hi = cis.pivot(index="model", columns="subset", values="ci_high").reindex(MODEL_ORDER)

    fig, ax = plt.subplots(figsize=(WIDTH, 4.0))
    x = range(len(piv))
    w = 0.38
    for off, col, color, name in ((-w / 2, "all", GREY, f"All LOF (n = {N_LOF})"),
                              (w / 2, "rna_depleted", ORANGE, f"RNA-Depleted (n = {N_DEP})")):
        pos = [i + off for i in x]
        ax.bar(pos, piv[col] * 100, w * 0.94, color=color, label=name)
        ax.errorbar(pos, piv[col] * 100,
                    yerr=[(piv[col] - lo[col]) * 100, (hi[col] - piv[col]) * 100],
                    fmt="none", ecolor=INK, elinewidth=1, capsize=3, alpha=0.65)
        for i, v, h in zip(pos, piv[col] * 100, hi[col] * 100):
            ax.text(i, h + 2.5, f"{v:.0f}%", ha="center", fontsize=8, color=INK)
    ax.set_xticks(list(x))
    ax.set_xticklabels([LABEL[m] for m in piv.index])
    ax.set_ylim(0, 100)
    _style(ax, "", "Recall Among Loss-of-Function Variants (%)",
           "Recall inverts between all LOF variants and the RNA-depleted subset")
    ax.grid(axis="y", color=GRID, lw=0.8)
    ax.legend(frameon=False, labelcolor=INK, loc="upper center", ncol=2)
    _note(fig, "Error bars are 95% exon-clustered bootstrap CIs.")
    _save(fig, "fig3_recall_by_rna.png")

def fig4_conflicting(conf: pd.DataFrame) -> None:
    """The 11 variants on which ESM-1b is uninformative by construction.
    Each substitution appears as a connected pair: same amino-acid change, same
    ESM-1b score, opposite measured outcome. Only SpliceAI separates them.
    """
    order = conf.groupby("variant")["spliceai_max_delta"].max().sort_values().index
    counts = conf.groupby("variant").size()
    fig, ax = plt.subplots(figsize=(WIDTH, 3.7))
    for i, v in enumerate(order):
        g = conf[conf["variant"] == v]
        ax.plot([g["spliceai_max_delta"].min(), g["spliceai_max_delta"].max()],
                [i, i], color=GRID, lw=2.5, zorder=1)
        for _, r in g.iterrows():
            ax.scatter(r["spliceai_max_delta"], i, s=70, zorder=2,
                       color=ORANGE if r["y"] == 1 else BLUE,
                       edgecolor="white", linewidth=1.5)
    ax.set_yticks(range(len(order)))
    ax.set_yticklabels([f"{v}  ({counts[v]})" for v in order])
    ax.scatter([], [], s=70, color=BLUE, label="Functional")
    ax.scatter([], [], s=70, color=ORANGE, label="Loss of Function")
    _style(ax, "SpliceAI Max Delta", "",
           "Identical ESM-1b scores, opposite measured outcomes")
    ax.grid(axis="x", color=GRID, lw=0.8)
    ax.legend(frameon=False, labelcolor=INK, loc="lower right")
    _note(fig, "Brackets give the number of DNA variants per substitution. F1668L has two "
               "functional variants both at 0.00, which overlap: 11 variants, 10 visible points.")
    _save(fig, "fig4_conflicting.png")

def fig5_fpr_sweep(sweep: pd.DataFrame) -> None:
    """Recall across false-positive budgets, with 5% marked.
    Reports the whole trade-off rather than one chosen operating point.
    """
    fig, ax = plt.subplots(figsize=(WIDTH, 4.2))
    piv = sweep.pivot(index="target_fpr", columns="model", values="recall") * 100
    for m in MODEL_ORDER:
        ax.plot(piv.index * 100, piv[m], lw=2, color=MODEL_COLOR[m], marker="o", ms=5,
                markeredgecolor="white", markeredgewidth=1, label=LABEL[m])
    ax.axvline(5, color=MUTED, lw=1, ls="--")
    ax.text(5.8, 4, "Pre-specified 5% target", color=MUTED, fontsize=7.5)    
    ax.set_xlim(0.2, 30.8)
    ax.set_ylim(0, 100)
    _style(ax, "Target False-Positive Rate (%)", "Recall Among LOF Variants (%)",
           "Combined models offer limited overall recall gains across operating points")
    ax.grid(color=GRID, lw=0.8)
    ax.legend(frameon=False, labelcolor=INK, loc="lower right", ncol=2)
    _note(fig, "Point estimates. Paired bootstrap CIs computed at every budget shown "
               "(paired_diffs_by_budget.csv): neither the OR rule nor the combined model "
               "differs significantly from ESM-1b at any budget; the tree is significantly "
               "worse at 1%, 2% and 30%, and SpliceAI alone at all seven.")
    _save(fig, "fig5_fpr_sweep.png")

def fig6_rna_cutoff(sens: pd.DataFrame) -> None:
    """Effect size against the RNA-depletion cutoff.
    A tighter cutoff means a purer subgroup and fewer variants. 
    """
    fig, ax = plt.subplots(figsize=(WIDTH, 4.2))
    ax.axhline(0, color=MUTED, lw=1)
    for m in [x for x in MODEL_ORDER if x != "esm_only"]:
        d = sens[sens["model"] == m].sort_values("cutoff")
        ax.plot(d["cutoff"], d["difference"] * 100, lw=2, marker="o", ms=5,
                color=MODEL_COLOR[m], markeredgecolor="white", markeredgewidth=1,
                label=LABEL[m])
        ax.fill_between(d["cutoff"], d["ci_low"] * 100, d["ci_high"] * 100,
                        color=MODEL_COLOR[m], alpha=0.06, linewidth=0)
    for _, r in sens.drop_duplicates("cutoff").sort_values("cutoff").iterrows():
        ax.text(r["cutoff"], -52, f"n = {int(r['n_variants'])}",
                ha="center", fontsize=7.5, color=MUTED)
    ax.annotate("Not distinguishable\nfrom zero at -0.5",
                xy=(-0.5, -13.6), xytext=(-0.63, -38),
                fontsize=7.5, color=MUTED, ha="center",
                arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.8))
    ax.invert_xaxis()
    ax.set_ylim(-55, 95)
    _style(ax, "RNA-Depletion Cutoff (More Severe to the Right)",
           "Difference in Recall vs. ESM-1b (Percentage Points)",
           "SpliceAI's advantage increases with RNA-depletion severity")
    ax.grid(color=GRID, lw=0.8)
    ax.legend(frameon=False, labelcolor=INK, loc="upper left")
    _note(fig, "Bands are 95% exon-clustered bootstrap CIs. RNA depletion is a measured "
               "transcript-abundance threshold, not a confirmed splicing defect.")
    _save(fig, "fig6_rna_cutoff.png")

def main() -> None:
    print("writing figures")
    fig1_score_scatter(pd.read_csv(ANALYSIS_TABLE))
    fig2_paired_differences(pd.read_csv(TABLES / "paired_diffs.csv"))
    fig3_recall_by_rna(pd.read_csv(TABLES / "model_cis.csv"))
    fig4_conflicting(pd.read_csv(TABLES / "conflicting_substitutions.csv"))
    fig5_fpr_sweep(pd.read_csv(TABLES / "fpr_sweep.csv"))
    fig6_rna_cutoff(pd.read_csv(TABLES / "rna_cutoff_sensitivity.csv"))

if __name__ == "__main__":
    main()
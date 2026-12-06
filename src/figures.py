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
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from config import ANALYSIS_TABLE, TABLES, FIGURES

# categorical slots, fixed order, never cycled
BLUE, ORANGE, AQUA, YELLOW, MAGENTA = "#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac"
INK, MUTED, GRID = "#191919", "#666666", "#e6e6e6"

MODEL_COLOR = {"esm_only": BLUE, "or_rule": ORANGE, "combined": AQUA,
               "tree": YELLOW, "spliceai_only": MAGENTA}
MODEL_ORDER = ["esm_only", "or_rule", "combined", "tree", "spliceai_only"]
LABEL = {"esm_only": "ESM-1b", "or_rule": "OR rule", "combined": "Combined",
         "tree": "Tree", "spliceai_only": "SpliceAI"}


def _style(ax, xlabel="", ylabel="", title=""):
    """Recessive axes and grid; the data should be the darkest thing on screen."""
    ax.set_xlabel(xlabel, color=MUTED, fontsize=9)
    ax.set_ylabel(ylabel, color=MUTED, fontsize=9)
    if title:
        ax.set_title(title, color=INK, fontsize=11, loc="left", pad=10)
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color(GRID)
    ax.tick_params(colors=MUTED, labelsize=8, length=0)
    ax.set_axisbelow(True)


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
    fig, ax = plt.subplots(figsize=(5.6, 4.2))
    for y, color, marker, name in ((0, BLUE, "o", "Functional"),
                                   (1, ORANGE, "^", "Loss of function")):
        s = df[df["y"] == y]
        ax.scatter(s["esm1b_score"], s["spliceai_max_delta"], s=14, alpha=0.55,
                   c=color, marker=marker, linewidths=0, label=f"{name} (n={len(s)})")
    ax.axhline(0.2, color=MUTED, lw=1, ls="--")
    ax.text(ax.get_xlim()[0] + 0.3, 0.225, "SpliceAI 0.2", color=MUTED, fontsize=7.5)
    _style(ax, "ESM-1b score (lower = more damaging)", "SpliceAI max delta",
           "The two predictors disagree about which variants are damaging")
    ax.legend(frameon=False, fontsize=8.5, labelcolor=INK, loc="upper left")
    _save(fig, "fig1_score_scatter.png")


def fig2_paired_differences(diffs: pd.DataFrame) -> None:
    """Each model minus ESM-1b, with exon-clustered 95% CIs.
    The main result: nothing separates overall, three models separate among
    RNA-depleted variants.
    """
    subsets = [("all", "All LOF variants (n=441)", BLUE),
               ("rna_depleted", "RNA-depleted LOF only (n=63)", ORANGE)]
    fig, axes = plt.subplots(1, 2, figsize=(9.5, 3.4), sharex=True)

    for ax, (key, title, color) in zip(axes, subsets):
        d = diffs[diffs["subset"] == key].set_index("model").reindex(
            [m for m in MODEL_ORDER if m != "esm_only"]).dropna(subset=["difference"])
        ypos = range(len(d))
        ax.axvline(0, color=MUTED, lw=1)
        ax.errorbar(d["difference"], ypos,
                    xerr=[d["difference"] - d["ci_low"], d["ci_high"] - d["difference"]],
                    fmt="o", ms=7, lw=2, color=color, ecolor=color, capsize=0,
                    markeredgecolor="white", markeredgewidth=1.5)
        for i, (m, r) in enumerate(d.iterrows()):
            star = "*" if r["excludes_zero"] else ""
            ax.text(r["ci_high"] + 0.03, i, f"{r['difference']:+.3f}{star}",
                    va="center", fontsize=8, color=INK)
        ax.set_yticks(list(ypos))
        ax.set_yticklabels([LABEL[m] for m in d.index])
        ax.invert_yaxis()          # read top-down in MODEL_ORDER
        _style(ax, "difference in recall vs ESM-1b", "", title)
        ax.grid(axis="x", color=GRID, lw=0.8)
        ax.set_xlim(-0.75, 0.85)

    fig.text(0.01, -0.04, "* 95% CI excludes zero. Intervals from 2,000 exon-clustered "
             "bootstrap resamples (13 exons).", fontsize=7.5, color=MUTED)
    _save(fig, "fig2_paired_differences.png")


def fig3_recall_by_rna(cis: pd.DataFrame) -> None:
    """Recall among LOF variants, split by whether their RNA was destroyed."""
    piv = cis.pivot(index="model", columns="subset", values="recall").reindex(MODEL_ORDER)
    fig, ax = plt.subplots(figsize=(6.4, 3.8))
    x = range(len(piv))
    w = 0.38
    for off, col, color, name in ((-w / 2, "all", BLUE, "All LOF (n=441)"),
                                  (w / 2, "rna_depleted", ORANGE, "RNA-depleted (n=63)")):
        vals = piv[col]
        ax.bar([i + off for i in x], vals, w * 0.94, color=color, label=name)
        for i, v in zip(x, vals):
            ax.text(i + off, v + 0.015, f"{v:.2f}", ha="center", fontsize=8, color=INK)
    ax.set_xticks(list(x))
    ax.set_xticklabels([LABEL[m] for m in piv.index])
    ax.set_ylim(0, 0.8)
    _style(ax, "", "recall among loss-of-function variants",
           "SpliceAI and ESM-1b trade places between the subgroups")
    ax.grid(axis="y", color=GRID, lw=0.8)
    ax.legend(frameon=False, fontsize=8.5, labelcolor=INK)
    _save(fig, "fig3_recall_by_rna.png")


def fig4_conflicting(conf: pd.DataFrame) -> None:
    """The 11 variants on which ESM-1b is uninformative by construction.
    Each substitution appears as a connected pair: same amino-acid change, same
    ESM-1b score, opposite measured outcome. Only SpliceAI separates them.
    """
    order = conf.groupby("variant")["spliceai_max_delta"].max().sort_values().index
    fig, ax = plt.subplots(figsize=(6.2, 3.6))
    for i, v in enumerate(order):
        g = conf[conf["variant"] == v]
        ax.plot([g["spliceai_max_delta"].min(), g["spliceai_max_delta"].max()],
                [i, i], color=GRID, lw=2, zorder=1)
        for _, r in g.iterrows():
            ax.scatter(r["spliceai_max_delta"], i, s=70, zorder=2,
                       color=ORANGE if r["y"] == 1 else BLUE,
                       edgecolor="white", linewidth=1.5)
    ax.set_yticks(range(len(order)))
    ax.set_yticklabels(order)
    ax.scatter([], [], s=70, color=BLUE, label="Functional")
    ax.scatter([], [], s=70, color=ORANGE, label="Loss of function")
    _style(ax, "SpliceAI max delta", "",
           "Same amino-acid change, same ESM-1b score, opposite outcome")
    ax.grid(axis="x", color=GRID, lw=0.8)
    ax.legend(frameon=False, fontsize=8.5, labelcolor=INK, loc="lower right")
    _save(fig, "fig4_conflicting.png")


def fig5_fpr_sweep(sweep: pd.DataFrame) -> None:
    """Recall across false-positive budgets, with 5% marked.
    Reports the whole trade-off rather than one chosen operating point.
    """
    fig, ax = plt.subplots(figsize=(6.4, 4.0))
    piv = sweep.pivot(index="target_fpr", columns="model", values="recall")
    for m in MODEL_ORDER:
        ax.plot(piv.index, piv[m], lw=2, color=MODEL_COLOR[m], marker="o", ms=5,
                markeredgecolor="white", markeredgewidth=1, label=LABEL[m])
    ax.axvline(0.05, color=MUTED, lw=1, ls="--")
    ax.text(0.053, 0.03, "pre-specified 5%", color=MUTED, fontsize=7.5)
    ax.set_xlim(0, 0.32)
    ax.set_ylim(0, 1)
    _style(ax, "target false-positive rate", "recall among LOF variants",
           "The ordering is stable across operating points")
    ax.grid(color=GRID, lw=0.8)
    ax.legend(frameon=False, fontsize=8.5, labelcolor=INK, loc="upper left")
    _save(fig, "fig5_fpr_sweep.png")


def fig6_rna_cutoff(sens: pd.DataFrame) -> None:
    """Effect size against the RNA-depletion cutoff.
    A tighter cutoff means a purer subgroup and fewer variants. 
    """
    fig, ax = plt.subplots(figsize=(6.4, 4.0))
    ax.axhline(0, color=MUTED, lw=1)
    for m in [x for x in MODEL_ORDER if x != "esm_only"]:
        d = sens[sens["model"] == m].sort_values("cutoff")
        ax.plot(d["cutoff"], d["difference"], lw=2, marker="o", ms=5,
                color=MODEL_COLOR[m], markeredgecolor="white", markeredgewidth=1,
                label=LABEL[m])
        ax.fill_between(d["cutoff"], d["ci_low"], d["ci_high"],
                        color=MODEL_COLOR[m], alpha=0.10, linewidth=0)
    ns = sens.drop_duplicates("cutoff").sort_values("cutoff")
    for _, r in ns.iterrows():
        ax.text(r["cutoff"], -0.52, f"n={int(r['n_variants'])}",
                ha="center", fontsize=7.5, color=MUTED)
    ax.invert_xaxis()
    ax.set_ylim(-0.55, 0.95)
    _style(ax, "RNA-depletion cutoff (tighter to the right)",
           "difference in recall vs ESM-1b",
           "The advantage grows as the subgroup gets purer")
    ax.grid(color=GRID, lw=0.8)
    ax.legend(frameon=False, fontsize=8.5, labelcolor=INK, loc="upper left")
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
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


method_colors = {
    "Federated Topic-SCORE": "#F8766D",
    "Federated LDA": "#A3A500",
    "Pooled Topic-SCORE": "#00BF7D",
    "Single-site Topic-SCORE": "#C77CFF",
    "Single-site Topic-SCORE\n(Site 1: 1 topic unbalanced)": "#00B0F6",
    (
        "Single-site Topic-SCORE\n"
        "(Site 2: balanced for Scenarios 1, 2;\n"
        "1 different topic unbalanced for Scenarios 3, 4)"
    ): "#E76BF3",
    "Single-site Topic-SCORE\n(Site 2: balanced)": "#E76BF3",
}


def panel_method_plot(
    ax, summary_results, exp_name, x_label, method_label_map=None
):
    df = summary_results.loc[
        summary_results.experiment == exp_name
    ].copy()
    if method_label_map:
        df["method"] = df.method.replace(method_label_map)
    settings = sorted(df.setting.unique(), key=float)
    x = np.arange(len(settings))

    for method in method_colors:
        part = df.loc[df.method == method].set_index("setting")
        part = part.reindex(settings)
        if part["median_dist"].notna().any():
            y = part.median_dist.to_numpy(float)
            lower = y - part.lower.to_numpy(float)
            upper = part.upper.to_numpy(float) - y
            ax.errorbar(
                x,
                y,
                yerr=np.vstack([lower, upper]),
                color=method_colors[method],
                marker="o",
                linewidth=1.1,
                markersize=4,
                capsize=2,
                label=method,
            )

    labels = settings
    if exp_name == "homogeneous_delta_p":
        labels = [f"{float(value):.1e}" for value in settings]
    ax.set_xticks(x, labels)
    ax.set_xlabel(x_label)
    ax.grid(False)
    for spine in ax.spines.values():
        spine.set_visible(True)
        spine.set_linewidth(0.6)


def panel_nsite_plot(ax, summary_results):
    df = summary_results.loc[
        (summary_results.experiment == "nsite_scaling")
        & (summary_results.method == "Federated Topic-SCORE")
    ].copy()
    settings = sorted(df.setting.unique(), key=float)
    colors = ["#9ecae1", "#6baed6", "#2171b5", "#08519c", "#08306b"]
    x = np.arange(len(settings))
    for color, p in zip(colors, sorted(df.p.unique())):
        part = df.loc[df.p == p].set_index("setting").reindex(settings)
        y = part.median_dist.to_numpy(float)
        ax.errorbar(
            x,
            y,
            yerr=np.vstack(
                [
                    y - part.lower.to_numpy(float),
                    part.upper.to_numpy(float) - y,
                ]
            ),
            color=color,
            marker="o",
            linewidth=1.1,
            markersize=4,
            capsize=2,
            label=str(p),
        )
    ax.set_xticks(x, settings)
    ax.set_xlabel("Number of federated sites")
    ax.set_ylabel("L1 distance from true A")
    for spine in ax.spines.values():
        spine.set_visible(True)
        spine.set_linewidth(0.6)


def collect_legend(fig, axes, ncol=4):
    handles = {}
    for ax in np.ravel(axes):
        h, labels = ax.get_legend_handles_labels()
        handles.update(dict(zip(labels, h)))
    if handles:
        fig.legend(
            handles.values(),
            handles.keys(),
            loc="lower center",
            ncol=ncol,
            frameon=False,
            fontsize=7,
        )


def save_pair(fig, output_dir, stem):
    output_dir = Path(output_dir)
    fig.savefig(output_dir / f"{stem}.png", dpi=300, bbox_inches="tight")
    fig.savefig(output_dir / f"{stem}.pdf", bbox_inches="tight")
    plt.close(fig)


def save_paper_figures(summary_results, output_dir, mode, stamp):
    fig, axes = plt.subplots(1, 4, figsize=(12, 3.8))
    panels = [
        ("homogeneous_p", "p: number of unique words"),
        ("homogeneous_n", "n: number of documents"),
        ("homogeneous_N", "N: words per document"),
        (
            "homogeneous_first_site_prop",
            "Proportion of individuals\nin the single site",
        ),
    ]
    for ax, (experiment, label) in zip(axes, panels):
        panel_method_plot(ax, summary_results, experiment, label)
    axes[0].set_ylabel("L1 distance from true A")
    collect_legend(fig, axes)
    fig.subplots_adjust(bottom=0.34, wspace=0.3)
    save_pair(fig, output_dir, f"fig1_{mode}_{stamp}")

    fig, axes = plt.subplots(1, 2, figsize=(9.5, 3.8))
    panel_nsite_plot(axes[0], summary_results)
    old_label = (
        "Single-site Topic-SCORE\n"
        "(Site 2: balanced for Scenarios 1, 2;\n"
        "1 different topic unbalanced for Scenarios 3, 4)"
    )
    panel_method_plot(
        axes[1],
        summary_results,
        "heterogeneous_one_site_skew",
        "Weight of unbalanced topic",
        {old_label: "Single-site Topic-SCORE\n(Site 2: balanced)"},
    )
    collect_legend(fig, axes, ncol=3)
    fig.subplots_adjust(bottom=0.35, wspace=0.25)
    save_pair(fig, output_dir, f"fig2_{mode}_{stamp}")


def save_appendix_figures(summary_results, output_dir, mode, stamp):
    fig, axes = plt.subplots(2, 4, figsize=(12, 7.6))
    panels = [
        ("homogeneous_p", "p: number of unique words"),
        ("homogeneous_n", "n: number of documents"),
        ("homogeneous_N", "N: words per document"),
        ("homogeneous_m_p", "a_p: anchor words per topic"),
        ("homogeneous_delta_p", "delta_p: anchor-word magnitude"),
        ("homogeneous_m_n", "b_n: pure documents per topic"),
        ("homogeneous_K", "K: number of topics"),
        (
            "homogeneous_first_site_prop",
            "Proportion of individuals\nin the single site",
        ),
    ]
    for ax, (experiment, label) in zip(axes.flat, panels):
        panel_method_plot(ax, summary_results, experiment, label)
    axes[0, 0].set_ylabel("L1 distance from true A")
    axes[1, 0].set_ylabel("L1 distance from true A")
    collect_legend(fig, axes)
    fig.subplots_adjust(bottom=0.25, hspace=0.45, wspace=0.3)
    save_pair(fig, output_dir, f"fig_sim_homo_{mode}_{stamp}")

    fig, axes = plt.subplots(2, 2, figsize=(12.5, 8.8))
    panels = [
        (
            "heterogeneous_one_site_skew",
            "Weight of unbalanced topic",
            "Scenario 1",
        ),
        (
            "heterogeneous_one_site_prop",
            "Proportion with 90% weight on one topic",
            "Scenario 2",
        ),
        (
            "heterogeneous_all_sites_skew",
            "Weight of unbalanced topic",
            "Scenario 3",
        ),
        (
            "heterogeneous_all_sites_prop",
            "Proportion with 90% weight on one topic",
            "Scenario 4",
        ),
    ]
    for ax, (experiment, label, title) in zip(axes.flat, panels):
        panel_method_plot(ax, summary_results, experiment, label)
        ax.set_title(title)
    axes[0, 0].set_ylabel("L1 distance from true A")
    axes[1, 0].set_ylabel("L1 distance from true A")
    collect_legend(fig, axes, ncol=3)
    fig.subplots_adjust(bottom=0.24, hspace=0.45, wspace=0.3)
    save_pair(fig, output_dir, f"fig_sim_het_{mode}_{stamp}")

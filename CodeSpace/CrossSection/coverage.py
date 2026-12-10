"""Coverage QA for the full set of requested cells."""


def status_plot(table, out, title="LHC25 Pb-Pb | both charges"):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.collections import PatchCollection
    from matplotlib.patches import Patch, Rectangle

    palette = {
        "No training class": "#eeeeee",
        "Training failed": "#c96d55",
        "WP failed": "#e8b64c",
        "Fit or response failed": "#747da0",
        "In scan": "#168577",
    }

    def category(s):
        if s == "accepted":
            return "In scan"
        if s.startswith("empty_"):
            return "No training class"
        return {"train_failed": "Training failed", "wp_failed": "WP failed"}.get(
            s, "Fit or response failed"
        )

    bins = list(table.groupby(["pt_lo", "pt_hi"], sort=True))
    fig, axs = plt.subplots(1, len(bins), figsize=(3 * len(bins), 3.8), squeeze=False)
    for ax, ((pl, ph), g) in zip(axs[0], bins):
        patches = [
            Rectangle(
                (c.ct_lo, c.radius_lo), c.ct_hi - c.ct_lo, c.radius_hi - c.radius_lo
            )
            for c in g.itertuples()
        ]
        ax.add_collection(
            PatchCollection(
                patches,
                facecolors=[palette[category(s)] for s in g.status],
                edgecolors="white",
                linewidth=0.5,
            )
        )
        ax.autoscale()
        ax.set_title(f"{pl:g} < pT < {ph:g} GeV/c")
        ax.set_xlabel("Reco ct (cm)")
    axs[0, 0].set_ylabel("Reco decay radius (cm)")
    fig.suptitle(
        f"{title} | {table.in_scan.sum()} / {table.eligible.sum()} attempted cells in scan"
    )
    fig.legend(
        [Patch(facecolor=c) for c in palette.values()],
        list(palette),
        ncol=len(palette),
        loc="lower center",
        frameon=False,
    )
    fig.tight_layout(rect=[0, 0.1, 1, 0.92])
    fig.savefig(out / "grid_coverage.pdf")
    plt.close(fig)

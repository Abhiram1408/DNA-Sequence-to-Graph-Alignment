"""Basic comparison charts generated only from measured benchmark data."""
from pathlib import Path


def plot_summary(summaries: list[dict], output: Path) -> None:
    import matplotlib.pyplot as plt
    if not summaries:
        return
    names = [r["algorithm"] for r in summaries]
    measures = [
        ("mean_time_ms", "Mean alignment runtime (ms)", "runtime.png"),
        ("mean_peak_python_kib", "Mean traced Python memory (KiB)", "memory.png"),
        ("mean_dp_states", "Mean attempted DP states", "states.png"),
        ("optimal_score_agreement_rate", "Optimal-score agreement (fraction)", "correctness.png"),
    ]
    for column, ylabel, filename in measures:
        fig, ax = plt.subplots(figsize=(7.2, 4.3))
        ax.bar(names, [r[column] for r in summaries])
        ax.set_ylabel(ylabel)
        ax.set_xlabel("Alignment algorithm")
        ax.set_title(ylabel + " by algorithm")
        fig.tight_layout()
        fig.savefig(output / filename, dpi=160)
        plt.close(fig)

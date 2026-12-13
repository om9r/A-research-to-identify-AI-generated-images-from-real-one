import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

metrics = pd.read_csv(
    ROOT / "results/metrics.csv"
)

pred = pd.read_csv(
    ROOT / "results/predictions.csv",
    index_col=0
)

print(metrics)


plt.figure(figsize=(10, 6))

plt.barh(
    metrics["model"],
    metrics["test_c_index"]
)

plt.axvline(
    0.5,
    linestyle="--",
    color="gray",
    label="Chance-like ranking"
)

plt.xlim(0, 1)

plt.xlabel("Held-out C-index")
plt.title("Multi-omics survival model comparison")

plt.legend()
plt.tight_layout()

plt.savefig(
    ROOT / "figures/model_comparison.png",
    dpi=300
)

plt.show()


from sksurv.metrics import (
    concordance_index_censored
)

event = pred["event"].astype(bool).to_numpy()
time = pred["time"].to_numpy()

rng = np.random.default_rng(42)


def paired_bootstrap(
    model_a,
    model_b,
    n_bootstrap=1000
):

    risk_a = pred[model_a].to_numpy()
    risk_b = pred[model_b].to_numpy()

    deltas = []
    skipped = 0

    for _ in range(n_bootstrap):

        idx = rng.integers(
            0, len(pred), len(pred)
        )

        try:

            score_a = concordance_index_censored(
                event[idx],
                time[idx],
                risk_a[idx]
            )[0]

            score_b = concordance_index_censored(
                event[idx],
                time[idx],
                risk_b[idx]
            )[0]

            deltas.append(score_a - score_b)

        except ValueError:
            skipped += 1

    if not deltas:
        raise ValueError(
            "No valid bootstrap comparisons"
        )

    return np.array(deltas), skipped


delta_primary, skipped_primary = paired_bootstrap(
    "clinical+rna+rppa",
    "clinical"
)

delta_secondary, skipped_secondary = paired_bootstrap(
    "clinical+rna+rppa",
    "clinical+rna"
)

for name, delta, skipped in [
    ("Primary", delta_primary, skipped_primary),
    ("Secondary", delta_secondary, skipped_secondary)
]:

    lower, median, upper = np.quantile(
        delta,
        [0.025, 0.5, 0.975]
    )

    print(name)
    print("Median delta:", median)
    print("95% CI:", lower, upper)
    print("Skipped draws:", skipped)


pd.DataFrame({
    "primary_delta": pd.Series(delta_primary),
    "secondary_delta": pd.Series(delta_secondary)
}).to_csv(
    ROOT / "results/bootstrap_results.csv",
    index=False
)

plt.figure(figsize=(8, 5))

plt.hist(
    delta_primary,
    bins=40,
    alpha=0.8
)

plt.axvline(
    0,
    color="red",
    linestyle="--"
)

lower, upper = np.quantile(
    delta_primary,
    [0.025, 0.975]
)

plt.axvline(lower, linestyle=":")
plt.axvline(upper, linestyle=":")

plt.xlabel("Difference in C-index")
plt.ylabel("Bootstrap frequency")

plt.title(
    "Incremental value of multi-omics integration"
)

plt.tight_layout()

plt.savefig(
    ROOT / "figures/bootstrap_delta.png",
    dpi=300
)

plt.show()


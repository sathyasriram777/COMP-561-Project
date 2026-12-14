"""Diagnostics figure. PWM score and GC distributions, both groups, per factor.

    python src/figures.py

Writes out/diagnostics.png. This is the figure PREREGISTRATION.md section 9
requires, showing whether the matching produced two groups that overlap on the
variables it matched.

One column per factor, two rows: PWM score over the motif, GC count over the
feature window. The paired signed difference and the matching test p-value are
printed on each panel, since the eye cannot see a residual of 0.06 bits in a
histogram but it is what model A responds to.
"""

import json
import os
import sys

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

PANEL = ["MEF2", "E2F4", "MAX"]
POSITIVE_COLOUR = "#2b6cb0"
NEGATIVE_COLOUR = "#c05621"


def main():
    checks = json.load(open("out/checks.json"))
    figure, axes = plt.subplots(2, len(PANEL), figsize=(13, 7))

    for column, tf in enumerate(PANEL):
        pairs = pd.read_csv(f"out/{tf}/pairs.csv")
        positives = pairs[pairs["label"] == 1]
        negatives = pairs[pairs["label"] == 0]
        balance = checks["per_factor"][tf]["balance"]

        axis = axes[0, column]
        low = min(positives["pwm_score"].min(), negatives["pwm_score"].min())
        high = max(positives["pwm_score"].max(), negatives["pwm_score"].max())
        bins = np.linspace(low, high, 60)
        axis.hist(positives["pwm_score"], bins=bins, alpha=0.55,
                  color=POSITIVE_COLOUR, label="bound")
        axis.hist(negatives["pwm_score"], bins=bins, alpha=0.55,
                  color=NEGATIVE_COLOUR, label="unbound")
        axis.set_title(f"{tf}, {len(positives)} pairs")
        axis.set_xlabel("PWM score, bits")
        axis.set_ylabel("sites" if column == 0 else "")
        signed = balance["pwm_score"]["mean_signed_paired"]
        p_value = balance["pwm_score"]["mannwhitney_p"]
        shown = "< 0.001" if p_value < 0.001 else f"{p_value:.3f}"
        axis.text(
            0.02, 0.97,
            f"paired mean difference {signed:+.4f}\nMann-Whitney p {shown}",
            transform=axis.transAxes, va="top", fontsize=8,
        )
        if column == 0:
            axis.legend(loc="upper right", fontsize=8)

        axis = axes[1, column]
        low = int(min(positives["gc_count"].min(), negatives["gc_count"].min()))
        high = int(max(positives["gc_count"].max(), negatives["gc_count"].max()))
        bins = np.arange(low - 0.5, high + 1.5)
        axis.hist(positives["gc_count"], bins=bins, alpha=0.55,
                  color=POSITIVE_COLOUR, label="bound")
        axis.hist(negatives["gc_count"], bins=bins, alpha=0.55,
                  color=NEGATIVE_COLOUR, label="unbound")
        axis.set_xlabel("GC count over the feature window")
        axis.set_ylabel("sites" if column == 0 else "")
        p_value = balance["gc_count"]["mannwhitney_p"]
        shown = "< 0.001" if p_value < 0.001 else f"{p_value:.3f}"
        axis.text(
            0.02, 0.97,
            f"max paired difference {balance['gc_count']['max_abs_paired']}\n"
            f"Mann-Whitney p {shown}",
            transform=axis.transAxes, va="top", fontsize=8,
        )

    figure.suptitle(
        "Matching diagnostics: bound and unbound groups on the matched variables",
        fontsize=11,
    )
    figure.tight_layout()
    figure.savefig("out/diagnostics.png", dpi=150)
    print("written to out/diagnostics.png")


if __name__ == "__main__":
    main()

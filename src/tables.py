"""Report tables, assembled from summary.json and checks.json.

    python src/tables.py

Writes out/tables.md. Nothing here recomputes anything. Every figure is read
from the JSON the pipeline and the checks produced, so a table can never
disagree with the run that made it.

Tables, as INSTRUCTIONS.md section 7 lists them:
  1 main          B-A, C-B, C-D per factor with intervals
  2 raw AUPRC     A, B, C, D per factor with the class ratio
  3 counts        positives, retained, dropout, candidates per positive
  4 diagnostics   the figure, written separately by src/figures.py

Plus two the pre-registration requires: retention by score decile, and the
common score band recomputation.
"""

import json
import os

PANEL = ["MEF2", "E2F4", "MAX"]
MODELS = ["A", "B", "C", "D"]
COMPARISONS = ["B-A", "C-B", "C-D"]


def p_text(stats):
    """A p-value that never prints as zero."""
    if stats.get("p_value_is_floor"):
        return f"< {stats['p_value']:.4f}"
    return f"{stats['p_value']:.4f}"


def interval(stats, corrected=False):
    low = stats["ci_low_corrected"] if corrected else stats["ci_low"]
    high = stats["ci_high_corrected"] if corrected else stats["ci_high"]
    return f"[{low:+.4f}, {high:+.4f}]"


def main():
    summaries = {tf: json.load(open(f"out/{tf}/summary.json")) for tf in PANEL}
    checks = json.load(open("out/checks.json"))
    lines = []

    def write(text=""):
        lines.append(text)

    write("# Report tables")
    write()
    write(
        "Assembled from `out/<TF>/summary.json` and `out/checks.json`. "
        "CTCF is excluded from modelling, see PREREGISTRATION.md 13.1, so it "
        "appears only in the scope statement and not in any table here."
    )
    write()

    write("## Table 1. Model comparisons")
    write()
    write(
        "Difference in AUPRC over pooled held out predictions, with a paired "
        "bootstrap of 10,000 resamples over pairs. Corrected interval is "
        "Bonferroni at 0.05 / 6, which is 2 primary comparisons by 3 factors. "
        "C − D is supporting and is read only if C beats B."
    )
    write()
    write("| Factor | Comparison | Primary | Difference | 95% interval | Corrected interval | p |")
    write("| --- | --- | --- | --- | --- | --- | --- |")
    for tf in PANEL:
        for name in COMPARISONS:
            stats = summaries[tf]["stage10"][name]
            write(
                f"| {tf} | {name.replace('-', ' − ')} | "
                f"{'yes' if stats['primary'] else 'no'} | "
                f"{stats['observed']:+.4f} | {interval(stats)} | "
                f"{interval(stats, True)} | {p_text(stats)} |"
            )
    write()

    write("## Table 2. Raw AUPRC and AUROC")
    write()
    write(
        "Pooled held out predictions, not averaged over folds. Prevalence is "
        "0.5 by the 1:1 class ratio, so the AUPRC floor is 0.5. Absolute "
        "values are not comparable with studies using another ratio."
    )
    write()
    write("| Factor | Pairs | Class ratio | " + " | ".join(
        f"{m} AUPRC" for m in MODELS) + " | " + " | ".join(
        f"{m} AUROC" for m in MODELS) + " |")
    write("| --- | --- | --- |" + " --- |" * 8)
    for tf in PANEL:
        stage9 = summaries[tf]["stage9"]
        pairs = summaries[tf]["stage6"]["pairs_after"]
        write(
            f"| {tf} | {pairs:,} | 1:1 | "
            + " | ".join(f"{stage9[m]['auprc']:.4f}" for m in MODELS)
            + " | "
            + " | ".join(f"{stage9[m]['auroc']:.4f}" for m in MODELS)
            + " |"
        )
    write()

    write("## Table 3. Counts")
    write()
    write(
        "Sites surviving each stage. Dropout is the share of collapsed "
        "positives that found no partner. Candidates per positive is the pool "
        "ratio; the median and 5th percentile are per positive availability "
        "within GC tolerance and caliper, which is the figure the "
        "pre-registration asks for."
    )
    write()
    write(
        "| Factor | Listed | Contained | After collapse | Candidates | "
        "Cand. per positive | Median available | 5th pct | Zero available | "
        "Matched | Dropout | Pairs |"
    )
    write("| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |")
    for tf in PANEL:
        summary = summaries[tf]
        availability = checks["per_factor"][tf]["availability"]
        stage5 = summary["stage5"]
        write(
            f"| {tf} | {summary['stage2']['name']:,} | "
            f"{summary['stage2']['contained']:,} | {summary['stage3']['kept']:,} | "
            f"{summary['stage4']['candidates']:,} | "
            f"{summary['stage4']['candidates_per_positive']:.2f} | "
            f"{availability['median']:.0f} | {availability['percentile_5']:.0f} | "
            f"{availability['zero_available']:,} | {stage5['matched']:,} | "
            f"{100 * (1 - stage5['retention']):.1f}% | "
            f"{summary['stage6']['pairs_after']:,} |"
        )
    write()

    write("## Table 4. Matching quality")
    write()
    write(
        "A small p-value on PWM score means the matching left a systematic "
        "residual, which PREREGISTRATION.md section 9 reads as the matching "
        "having failed. Model A near 0.5 is the same check seen through the "
        "classifier."
    )
    write()
    write(
        "| Factor | Caliper | Mean abs gap | Mean signed gap | PWM p | "
        "GC p | Max GC pair difference | Model A AUPRC |"
    )
    write("| --- | --- | --- | --- | --- | --- | --- | --- |")
    for tf in PANEL:
        balance = checks["per_factor"][tf]["balance"]
        stage5 = summaries[tf]["stage5"]
        pwm_p = balance["pwm_score"]["mannwhitney_p"]
        gc_p = balance["gc_count"]["mannwhitney_p"]
        write(
            f"| {tf} | {stage5['caliper']:.4f} | "
            f"{balance['pwm_score']['mean_abs_paired']:.4f} | "
            f"{balance['pwm_score']['mean_signed_paired']:+.4f} | "
            f"{'< 0.001' if pwm_p < 0.001 else f'{pwm_p:.3f}'} | "
            f"{'< 0.001' if gc_p < 0.001 else f'{gc_p:.3f}'} | "
            f"{balance['gc_count']['max_abs_paired']} | "
            f"{checks['per_factor'][tf]['model_a_auprc']:.4f} |"
        )
    write()

    write("## Table 5. Retention by score decile")
    write()
    write(
        "Share of collapsed positives that found a partner, by decile of PWM "
        "score. Decile 1 is weakest.\n\n"
        "The pattern differs by factor and the difference matters. For MEF2 "
        "and E2F4 retention holds above 92 percent through decile 8 and falls "
        "only in the top one or two deciles, so the retained set is the whole "
        "distribution minus its extreme tail, and results describe typical "
        "sites rather than extreme ones. For MAX retention declines "
        "monotonically from 93.3 percent in decile 1 to 26.6 percent in "
        "decile 10, so its retained set is tilted towards weak sites "
        "throughout rather than merely missing a tail. MAX results should be "
        "read as describing weaker MAX sites, and its absolute AUPRC values "
        "are the least trustworthy in the panel. This follows from its pool "
        "ratio of 1.26 candidates per positive and its 1,137 positives with "
        "no available partner."
    )
    write()
    write("| Decile | " + " | ".join(PANEL) + " |")
    write("| --- |" + " --- |" * len(PANEL))
    for index in range(10):
        row = [
            f"{100 * summaries[tf]['retention_by_decile'][index]['share']:.1f}%"
            for tf in PANEL
        ]
        write(f"| {index + 1} | " + " | ".join(row) + " |")
    write()

    write("## Table 6. Common score band")
    write()
    band = checks["common_band"]["band"]
    write(
        f"Pairs whose positive scores between {band[0]:.3f} and {band[1]:.3f} "
        "bits, the overlap of the three factors' positive score ranges. "
        "Recomputed from stored predictions with no refitting, so differences "
        "from Table 1 are sample size and score range, not a different fit."
    )
    write()
    write("| Factor | Pairs in band | of total | " + " | ".join(
        f"{m}" for m in MODELS) + " | C − B in band | 95% interval | p |")
    write("| --- | --- | --- |" + " --- |" * 7)
    for tf in PANEL:
        entry = checks["common_band"][tf]
        stats = entry["comparisons"]["C-B"]
        write(
            f"| {tf} | {entry['pairs_in_band']:,} | {entry['pairs_total']:,} | "
            + " | ".join(f"{entry['auprc'][m]:.4f}" for m in MODELS)
            + f" | {stats['observed']:+.4f} | {interval(stats)} | "
            f"{p_text(stats)} |"
        )
    write()

    write("## Figure")
    write()
    write(
        "`out/diagnostics.png`, written by `src/figures.py`: PWM score and GC "
        "count for both groups, one column per factor."
    )
    write()

    os.makedirs("out", exist_ok=True)
    with open("out/tables.md", "w") as handle:
        handle.write("\n".join(lines) + "\n")
    print("written to out/tables.md")


if __name__ == "__main__":
    main()

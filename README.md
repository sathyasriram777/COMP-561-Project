# Deep DNAshape against pentamer DNAshape for in vivo TF binding

Does Deep DNAshape's wider sequence context improve prediction of transcription
factor binding in living cells, compared to the older pentamer DNAshapeR method?

Deep DNAshape was validated against laboratory binding data. This is the in vivo
test, on ENCODE ChIP-seq in GM12878.

## Answer

**No.** Across three factors the Deep DNAshape model never beats the pentamer
model. The only interval excluding zero points the wrong way.

Shape of either kind does add substantially over PWM score alone. But a one hot
encoding of the same window matches or beats both shape encodings, which points
at sequence context rather than shape as the source of the gain.

| Factor | Pairs | B − A (shape over PWM) | C − B (deep over pentamer) | C − D (deep over sequence) |
| --- | --- | --- | --- | --- |
| MEF2 | 2,136 | +0.1019 [+0.0795, +0.1245] | +0.0030 [−0.0168, +0.0224] | +0.0035 [−0.0167, +0.0246] |
| E2F4 | 34,568 | +0.1390 [+0.1337, +0.1443] | **−0.0070** [−0.0112, −0.0027] | −0.0119 [−0.0163, −0.0076] |
| MAX | 5,086 | +0.0936 [+0.0788, +0.1084] | −0.0079 [−0.0206, +0.0044] | −0.0173 [−0.0304, −0.0041] |

AUPRC differences over pooled held out predictions, with 95 percent paired
bootstrap intervals. Prevalence is 0.5, so the AUPRC floor is 0.5.

## Design

Bound sites are paired 1:1 with unbound sites from the same active regions,
matched on motif strength and GC content, so a gain cannot be motif strength,
base composition or accessibility in disguise.

| Model | Features |
| --- | --- |
| A | PWM score only |
| B | PWM plus pentamer DNAshape |
| C | PWM plus Deep DNAshape |
| D | PWM plus one hot sequence |

B − A and C − B are primary. C − D is supporting, read only if C beats B.
Cross validation is by whole chromosomes, five folds, predictions pooled before
one AUPRC is computed. Bonferroni at 0.05 / 6. Seed 561 throughout.

**Panel: MEF2, E2F4, MAX.** CTCF was excluded before any AUPRC existed: it has
82,207 positives chasing 62,427 candidates, so scarcity alone leaves at least
19,780 unpairable, and its strongest decile retains 0.6 percent. Loosening the
score threshold was tested and rejected, since a 4.6 fold larger pool bought
0.2 percentage points. See `PREREGISTRATION.md` 13.1.

## Layout

```
src/pwm.py          stage 1   frequency matrices to log2 odds
src/positives.py    stage 2   sites strictly inside an active region
src/score.py        stage 3   scoring, opposite strand collapse, threshold
src/candidates.py   stage 4   candidate pool
src/matching.py     stage 5   nearest score matching under GC and caliper
src/extract.py      stage 6   feature windows to FASTA
src/shape_classic.R stage 7   DNAshapeR
src/shape_deep.sh   stage 7   deepDNAshape, layer 7
src/features.py     stage 8   four feature tables, folds, standardisation
src/train.py        stage 9   cross validation
src/bootstrap.py    stage 10  paired bootstrap
src/pipeline.py     driver, one factor end to end
src/checks.py       balance, leakage, availability, second seed, common band
src/figures.py      diagnostics figure
src/tables.py       report tables
```

`PREREGISTRATION.md` is authoritative for every parameter and decision.

## Running

Three environments, deliberately separate:

- `~/tfshape-env` for all analysis code (numpy, pandas, scikit-learn, xgboost 3.2.0, matplotlib)
- `src/.venv` for deepDNAshape only, which needs `numpy<1.24` and `tensorflow<2.16`
- R with DNAshapeR 1.40.0 from Bioconductor

Rebuilding the deepDNAshape environment, which is gitignored:

```bash
git clone https://github.com/JinsenLi/deepDNAshape /tmp/dds && python3.11 -m venv src/.venv && src/.venv/bin/pip install 'numpy<1.24' 'tensorflow<2.16' /tmp/dds
```

Then, per factor:

```bash
python src/pipeline.py MEF2
```

`--reuse-shape` skips both shape tools when their output already matches the
current `windows.fa`. Afterwards, `python src/checks.py`, then `figures.py` and
`tables.py`.

Inputs expected under `data/`: `hg19.main.fa`, `factorbookMotifPos.txt`,
`factorbookMotifPwm.txt`, and the merged GM12878 TFBS BED. Outputs land in
`out/<TF>/`, with `summary.json` carrying every count, metric and interval.

## Read the results with these caveats

- **The matching check fails on its own stated criterion for E2F4 and MAX.**
  Model A sits at 0.5050, 0.5175 and 0.5376 against pool depths of 9.69, 3.20
  and 1.26 candidates per positive. Thin pools force partners below the
  positive, leaving a small systematic residual. It inflates absolute AUPRC but
  not C − B, where it is available to both models equally.
- **MAX's retained set is biased across its whole score range**, falling
  monotonically from 93.3 percent retention in decile 1 to 26.6 percent in
  decile 10, so its results describe weaker MAX sites specifically.
- **E2F4's significant C − B does not survive the common score band**, where
  the estimate barely moves but 81 percent of its pairs are lost. That is a loss
  of power, not a change of direction.
- Shape values are predictions for free DNA, not measurements, and only layer 7
  was tested. One cell line.

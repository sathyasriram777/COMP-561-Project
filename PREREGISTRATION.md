# Pre-registration

**Working title:** How much does DNA shape add to transcription factor binding prediction? A motif-controlled comparison of pentamer and Deep DNAshape features in human cells

**Course:** COMP 561, McGill University
**Date fixed:** 2026-12-13

Every analysis choice below was made before any results existed. Nothing here was chosen after seeing an outcome.

---

## 1. Question

Deep DNAshape predicts DNA shape using a wider sequence context than the older pentamer lookup method. Its authors tested it against laboratory binding data only. This study asks whether that wider context also improves prediction of binding inside living cells.

| Sub-question | What it asks |
| --- | --- |
| Q1 | How much does classic shape improve on the PWM alone? |
| Q2 | Does Deep DNAshape add more than classic shape? |
| Q2b | If so, is that better shape, or just seeing more surrounding sequence? |

---

## 2. Models

All four models use the same rows, the same labels, the same window, and the same classifier. Only the feature columns differ.

| Model | Features | Role |
| --- | --- | --- |
| A | PWM score | Baseline. Sits near the AUPRC floor by design. |
| B | PWM score plus classic DNAshape | Q1 |
| C | PWM score plus Deep DNAshape | Q1 and Q2 |
| D | PWM score plus one hot encoded sequence, same window | Q2b control |

| Comparison | Null hypothesis | Status |
| --- | --- | --- |
| B against A | Classic shape adds nothing | Primary |
| C against B | Deep DNAshape is no better than classic shape | Primary |
| C against D | Shape is no better than the raw sequence it is computed from | Supporting, read only if C beats B |

Model E (shuffled shape) is dropped. Matching already answers the objection it addressed.

---

## 3. Data

| Source | Use |
| --- | --- |
| hg19, chromosomes 1 to 22 and X | Sequence. Alternate haplotypes and unplaced contigs excluded. |
| factorbookMotifPos.txt | Bound sites (positives) |
| factorbookMotifPwm.txt | Motif frequency matrices |
| wgEncodeRegTfbsClusteredV3.GM12878.merged.bed | Active regulatory regions in GM12878 |

Positives are Factorbook sites for the given factor contained in the GM12878 active regions. Containment is strict and applies to the motif only: both ends of the motif must lie within a single region. A motif straddling a region boundary is dropped. The feature window and padding around a kept motif may extend past the region edge, because a region boundary marks where measured signal crossed a cutoff rather than an edge of meaningful sequence. Strict containment of the motif keeps positives and negatives symmetric, since candidates are found by scanning within the regions and so cannot straddle a boundary. Negatives are other positions inside those same regions, so both groups come from the same population of DNA.

Active regions total 54,548,349 bp across 78,792 regions.

All extracted sequence is uppercased, because parts of hg19 are soft masked in lowercase. Minus strand sites are reverse complemented before anything else happens to them.

Specific ENCODE accessions to be cited in Methods.

---

## 4. Transcription factors

Chosen before looking at any results.

| Factor | Sites in active regions | Family | Expected gain | Rationale |
| --- | --- | --- | --- | --- |
| MEF2 | 2,373 | MADS | High | MADS gained most in Mathelier et al. Named in Rohs 2010 as reading a narrow minor groove. |
| E2F4 | 36,829 | E2F | High | The other family Mathelier et al. singled out |
| MAX | 11,111 | bHLH | Medium | Zhou et al. 2015 analysed MAX in detail, giving a comparison point |
| CTCF | 86,547 | C2H2 zinc finger | Low | **Excluded from modelling 2026-12-14, see 13.1.** Reported in Results as a scope statement only. |

Expected ordering, fixed in advance: MEF2 and E2F4 gain more than MAX, which gains more than CTCF. With CTCF excluded from modelling the testable part of that ordering reduces to MEF2 and E2F4 above MAX, and the low expectation end of the panel is no longer represented. This weakens the pattern claim and is stated as such.

MEF2's small site count gives it wider confidence intervals than the other three. Accepted rather than avoided, because MEF2 is where the effect is predicted to be largest.

---

## 5. Site construction

**Positives:** Factorbook motif hits strictly contained in the GM12878 active regions, as defined in section 3. Where two hits overlap on opposite strands they are one locus recorded from both directions, and the lower scoring one is dropped. Same strand overlaps are retained, since those come from shifted matches over a long motif rather than from the two readings of one locus. This matters for the bootstrap, which treats pairs as independent, and most for MAX, whose palindromic CACGTG core is found on both strands at 59 percent of its rows.

**Window exclusions:** a row whose extraction window, motif plus 44 bp, runs off a chromosome end or contains an N is dropped together with its pair, so pairs stay intact. Measured cost: 1 pair for MEF2, 2 for E2F4, 0 for MAX, all from N blocks rather than chromosome ends. Counts are reported per factor.

**PWM scoring scope:** the PWM scores the motif only, never the feature window, for positives and candidates alike.

**Negatives:** built by selection, not by taking whatever is available.

1. Scan the active regions with the factor's PWM to build a pool of strong motif hits with no listed site. A position is excluded if its motif interval expanded by 10 bp on each side touches any listed site for that factor, so a candidate cannot sit beside a bound site while sharing nearly its whole window. At each position both strand readings are scored and only the higher scoring one becomes a candidate. Positives were verified to carry the higher scoring strand in all 136,860 cases, so both groups are one entry per locus on the better strand.
2. For each positive, draw the candidate matching on GC content and nearest in PWM score.
3. Remove drawn candidates from the pool. Target 1:1.

| Variable | Bound | Unbound | Why matched |
| --- | --- | --- | --- |
| PWM score | Strong | Matched | Shape cannot win by proxying motif strength |
| Chromatin | Accessible | Accessible | Removes the openness shortcut |
| GC content | Measured | Matched | Prevents shape acting as a GC detector |
| Bound | Yes | No | The label |

---

## 6. Parameters

### 6.1 Pseudocount

**0.01**, applied as (f + 0.01) / (1 + 0.04).

The Factorbook matrices hold exact zeros, which would score an unseen base at minus infinity. At 0.01 an unseen base costs about 4.7 bits, firm without being fatal. A value of 1 would flatten the matrix until it stops discriminating.

### 6.2 Background base frequencies

Measured from the GM12878 active regions, with A set equal to T and C equal to G.

```
q(A) = q(T) = 0.24
q(C) = q(G) = 0.26
```

The regions searched are about 52 percent GC against roughly 41 percent genome wide, so a genome wide background would inflate GC rich motif scores. A is averaged with T and C with G because both strands are scanned.

### 6.3 Score threshold

**The 1st percentile of that factor's positive scores**, computed per factor.

Shape cannot be computed at every position in 54 Mb, so a filter is needed. The threshold must sit below almost every positive, or weak positives have no partner available. Using the single lowest positive would let one bad annotation set the bar.

### 6.4 Flank size

**15 bp each side.** Feature window length is motif length plus 30.

Matches Mathelier et al.'s plus or minus 15 bp. Fixed in advance and not tuned on results. One alternative flank size is acceptable only as a clearly labelled sensitivity check.

Flanking positions do contribute features. Model D controls for whether a gain comes from the flanking sequence itself rather than from its shape.

### 6.5 Extraction padding

**7 bp beyond the flank on each side, trimmed after computing shape.**

Deep DNAshape reaches up to 7 bp of context, and pentamer DNAshape returns nothing for the two end positions of a window. The padding absorbs both so every feature window position gets a real value. Total extraction is motif length plus 44.

### 6.6 Matching on motif score

**Nearest neighbour, without replacement, strongest positives first, caliper of 0.2 standard deviations** of the positive score distribution.

The caliper is a maximum allowed gap, needed because strong positives are rare and accepting a distant partner would reintroduce the difference the matching removes. Strongest positives go first because they have the fewest options.

### 6.7 Matching on GC content

**GC count within plus or minus 1 of the positive's**, over the full feature window, applied as a filter before score matching.

Only GC is matched and not dinucleotide composition, because dinucleotide composition explains almost all variation in shape values and matching on it would remove the signal being measured.

Counts rather than fractions, because the window changes GC content only in discrete steps.

### 6.8 Class ratio

**One negative per positive.** Prevalence is 50 percent and the AUPRC floor is 0.5.

Two limits follow. Absolute AUPRC values are not comparable to studies using a different ratio, and no claim can be made about genome wide scanning performance.

### 6.9 Cross validation

**5 folds of whole chromosomes**, the same folds for every model. Chromosomes sorted by total active region size and placed into the smallest fold so far. Matching restricted to within a chromosome. No site in more than one fold.

Nearby sites share local sequence, so random splits let a model recognise what it has seen. Matching within a chromosome stops a pair being split across folds.

Features standardised using training fold statistics only.

### 6.10 Bootstrap

**10,000 resamples, paired, resampling pairs rather than rows.** Both models scored on the same resampled sites each round. The reported p-value is twice the fraction of resamples on the wrong side of zero.

Pairs are resampled so the matching survives. 10,000 rather than 2,000 because eight tests put each corrected tail at about 0.31 percent, which at 2,000 resamples would rest on the sixth sorted value.

### 6.11 Random seed

**One fixed integer**, passed to the classifier, the bootstrap, and tie breaking in matching.

```
seed = 561
```

Several seeds will not be tried in order to pick the best. One rerun with a different seed will confirm the intervals barely move, which checks that 10,000 resamples was enough.

---

## 7. Classifier

**XGBoost with default hyperparameters.**

Revised from the L2 regularised logistic regression in the original outline. The reference study's published code uses `XGBClassifier(nthread=1)` and sets no hyperparameters, so no tuning is performed here either. The paper text names scikit learn's GradientBoostingClassifier, but the code imports it without using it.

Defaults have changed between 2016 and now, so this does not reproduce the settings their run actually used. The claim is that no tuning was performed, not that the settings are identical.

A non linear classifier also means a null result cannot be blamed on a linear model missing a curved relationship.

Resolved values recorded rather than described as defaults, since `get_params()` returns `None` for most fields and the real values are set inside the native library at fit time.

```
xgboost version: 3.2.0

objective        : binary:logistic
num_boost_round  : 100
eta              : 0.3
max_depth        : 6
min_child_weight : 1
subsample        : 1
colsample_bytree : 1
lambda           : 1
alpha            : 0
gamma            : 0
grow_policy      : depthwise
base_score       : 0.5
```

Note that `subsample` is 1 and `grow_policy` is depthwise, so the classifier itself is effectively deterministic. The random seed matters mainly for the bootstrap and for tie breaking in matching.

---

## 8. Metrics and correction

AUPRC primary, matching Mathelier et al. AUROC secondary. The class ratio and the AUPRC floor it implies are reported alongside, because the floor moves with prevalence.

**Multiple testing:** 2 primary comparisons by 3 modelled factors is 6 tests. Bonferroni at 0.05 / 6 which is about 0.0083. Supporting comparisons are read as evidence and not corrected. The divisor was 8 while CTCF was in the panel, and changed with the exclusion recorded in 13.1, before any AUPRC existed.

Both the uncorrected 95 percent interval and the corrected interval are reported.

**No across-factor significance test.** With four factors a Wilcoxon signed rank test cannot reach significance even with a clean sweep. Per-factor results are reported and the pattern described in words.

---

## 9. Checks to run and report

| Check | What it catches |
| --- | --- |
| Model A sits near 0.5 | Matching that silently failed |
| PWM score and GC distributions for both groups, overlap reported | Matching that silently failed |
| Test on PWM score between groups, expecting a large p-value | A small p-value means matching failed |
| Mean absolute paired score difference | How tight the matching is |
| Positives dropped per factor | What the matching cost |
| Candidates per positive, median and 5th percentile | Whether the pool came close to running dry |
| No site in more than one fold, both groups built by the same code | Leakage and batch artifacts |
| Rerun with a second seed | 10,000 resamples was sufficient |
| Retention by score decile, per factor | Whether the retained set represents the factor or only its weaker sites |
| Common score band AUPRC, per factor | Whether a gain survives when factors are compared over the same score range |

Dropped positives are not a random sample. They are the strongest and most unusual sites, so results apply to typical binding sites rather than extreme ones. This will be stated plainly.

**Retention by score decile** is reported for every factor, not summarised as a single retention figure. It was added on the expectation that losses would sit at the strong end.

*Observed, recorded 2026-12-14 after the panel ran.* The expectation held for two factors of three. MEF2 and E2F4 retain above 92 percent through decile 8 and fall only in the top one or two deciles, to 57.8 and 76.1 percent, so for them the dropped positives are the strongest sites as the paragraph above predicts. MAX does not follow that pattern: retention declines monotonically from 93.3 percent in decile 1 to 26.6 percent in decile 10, with every intermediate decile in between. Its retained set is therefore tilted towards weaker sites across the whole score range rather than missing only a tail.

The consequence is that the pre-registered caveat, that results describe typical rather than extreme sites, is accurate for MEF2 and E2F4 but understates the problem for MAX, whose results describe weaker MAX sites specifically. MAX's absolute AUPRC values are the least trustworthy in the panel, which is consistent with its pool ratio of 1.26 candidates per positive, its 1,137 positives with no available partner, its mean signed paired gap of +0.1143 bits and its model A at 0.5376. This is a prediction fixed in advance that the data bore out only in part, and it is reported as such.

**Common score band AUPRC** is a sensitivity check, computed from the stored held out predictions with no refitting. Each factor's pooled predictions are restricted to pairs whose positive falls in a score band shared across the panel, and AUPRC and the model differences are recomputed on that subset. This tests whether a gain depends on the score range a factor happens to retain. It is a check on the primary comparisons, not a replacement for them, and it is read after them.

---

## 10. Expectation calibration

Published gains are small. Ruan and Stormo report a mean AUPRC increase of about 0.034 when shape is added to PWMs. A reliable gain of 0.03 is a normal result. A gain of 0.30 should prompt a hunt for leakage before anything is written up.

---

## 11. Interpretation grid

| | Deep adds more (C beats B) | Deep adds nothing extra |
| --- | --- | --- |
| **Classic shape helps (B beats A)** | Shape informative, better shape more so. Check D: if D is close to C, the gain is context rather than shape. | Shape informative. Prediction accuracy is not the bottleneck. |
| **Classic shape does not help** | Only wider context shape informative. Inspect D closely. | Predicted shape adds nothing measurable once motif strength and accessibility are controlled. |

All four cells are reportable conclusions. A failure of the expected ordering across factors is itself a finding.

---

## 12. Known limits, fixed in advance

1. Shape values are predictions for free DNA, not measurements, and not the conformation of protein bound DNA. DNAshape's own correlation with bound crystal structures is about 0.67 for MGW.
2. Shape is computed from sequence, so a gain shows shape is a useful description rather than independent information, and is consistent with shape readout rather than proof of it.
3. Four factors, one cell line. GM12878 is a cultured, EBV transformed lymphoblastoid line, not tissue.
4. Labels are imperfect. ChIP-seq averages over millions of cells, so weakly bound sites may fall into the negative set, and some peaks reflect indirect binding.
5. Only measured confounders are controlled. Partner proteins, nucleosomes and methylation still differ between groups.
6. Four shape features used, where Li et al. used an expanded set of 13 plus fluctuation values.

---

## 13. Revisions from the original outline

Recorded for transparency, all made before any results existed.

| Item | Outline | Now | Why |
| --- | --- | --- | --- |
| Classifier | L2 logistic regression | XGBoost defaults | Reference study's code uses XGBoost with no tuning |
| Bootstrap resamples | 2,000 | 10,000 | Corrected tails too unstable at 2,000 |
| Flank size | 10 to 15 bp | Fixed at 15 bp | Matches Mathelier et al. Range narrowed to a single value. |
| Parameters 6.1, 6.2, 6.3, 6.6, 6.7, 6.9, 6.11 | Unspecified | Values above | Set during the parameter pass |
| Panel | Four factors | MEF2, E2F4, MAX. CTCF excluded from modelling | Pool exhaustion, measured 2026-12-14, before any AUPRC existed |
| Correction divisor | 2 primary by 4 factors, 8 | 2 primary by 3 factors, 6 | Follows from the panel |

### 13.1 CTCF exclusion, decided 2026-12-14

CTCF is excluded from modelling and reported in Results as a scope statement. No model is fitted for it, so no AUPRC for CTCF exists or will exist. The decision was taken on matching diagnostics alone, before any model was trained for any factor.

**Retention, share of positives finding a partner under the fixed criteria:**

| Factor | Positives | Candidates | Retained | Retained, top score decile | Retained, bottom score decile |
| --- | --- | --- | --- | --- | --- |
| MEF2 | 2,367 | 22,938 | 90.3 percent | 57.8 percent | 92.4 percent |
| E2F4 | 35,899 | 114,951 | 96.3 percent | 76.1 percent | 97.2 percent |
| MAX | 7,855 | 9,894 | 64.7 percent | 26.6 percent | 93.3 percent |
| CTCF | 82,207 | 62,427 | 47.6 percent | 0.6 percent | 98.1 percent |

**Provenance of these figures.** MEF2, E2F4 and MAX were confirmed by the full pipeline on 2026-12-14 and reproduce the values above exactly: retention 90.3, 96.3 and 64.7 percent, top decile 57.8, 76.1 and 26.6 percent. CTCF's row comes from the diagnostic script that informed the exclusion, since no pipeline run exists for CTCF and none will.

CTCF has fewer candidates than positives, 62,427 against 82,207, so at least 19,780 positives cannot pair under any matching rule. Its strongest tenth is almost entirely unpairable at 0.6 percent retained.

**The cause is scarcity, not filter mismatch.** Of CTCF's 62,427 candidates, 62,421 have a GC compatible positive on the same chromosome and 61,083 also have one within the caliper. Almost every candidate is usable. There are not enough of them.

**Loosening the score threshold was tested and rejected on evidence.** Matching was rerun at the 1st percentile, the 0.5th, the 0th, and 1 and 2 bits below the weakest positive. CTCF retention moved from 47.6 to 47.8 percent while its pool grew from 62,427 to 288,560 candidates. Every factor plateaued. Lowering a threshold adds weak candidates, and the caliper forbids pairing a strong positive with a weak candidate, so the additions are unusable. The threshold stays at the 1st percentile.

**No per factor relaxation.** GC tolerance and the caliper are identical for every factor. Different criteria would make numbers incomparable across factors, which is worse than exclusion.

**Candidate funnel, all four factors, measured 2026-12-14:**

| Factor | Above threshold | Blocked by a listed site | Candidates | With a GC compatible positive | Also within caliper | Unbound fraction |
| --- | --- | --- | --- | --- | --- | --- |
| MEF2 | 25,337 | 2,399 | 22,938 | 22,339 | 15,567 | 0.905 |
| E2F4 | 161,245 | 46,294 | 114,951 | 114,179 | 92,822 | 0.713 |
| MAX | 21,178 | 11,284 | 9,894 | 9,817 | 8,938 | 0.467 |
| CTCF | 154,151 | 91,724 | 62,427 | 62,421 | 61,083 | 0.405 |

**The CTCF scope statement, as it may be written.** Under these matching criteria CTCF retained too few sites to analyse. CTCF and MAX both have a low unbound fraction, 0.405 and 0.467, clearly below E2F4 at 0.713 and MEF2 at 0.905, with CTCF lowest. This is consistent with predominant base readout. It is not evidence of it, for two reasons: CTCF has the most sites competing for its pool, and it may simply be more completely annotated. MAX nearly shares the low fraction while remaining analysable, which supports the annotation reading rather than the readout one.

**What the study claims overall.** Shape dependence tested in three factors spanning high to medium prior expectation, with a fourth excluded for a reason that is itself informative.

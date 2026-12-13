# How Many Abstracts Should Reviewers Read to Reach 95 Percent Recall?

[Download the reproducibility archive](Recall_Audit_Reproducibility.zip?raw=true) · [Read the technical supplement](Technical_Supplement.pdf) · [Check file hashes](SHA256SUMS.txt)

A team reviewing dementia research has read the first 1,050 of 10,507 ranked abstracts. Of those, 45 qualify for full reading. **Can the team stop with 9,457 abstracts still unread?**

Each qualifying paper is a *match*. **Recall** is the fraction of all matches the team has found. If two unread papers qualify, the team has found 45 out of 47 (95.74%). If three more qualify, it has found only 45 out of 48 (93.75%).

The team cannot tell from the shortlist alone. Random checks of the unread abstracts help it decide when to stop.

[Algorithm 2 in Python](scripts/retained.py) · [CLEF 2018 Full PPR analysis](studies/ppr/clef2018/) · [Results by ranking](studies/ppr/clef2018/summary.csv)

## Try the dementia example

Run the two checks below from the root of a clone or from `IEEE_Submission` inside the [complete archive](Recall_Audit_Reproducibility.zip?raw=true). Both run offline with CPython 3.12 and its standard library. The archive also contains the other studies, supplement source and full verification scripts.

```sh
python -IB scripts/retained.py
```

Look for the review ID `CD008782` and the ranking name `AL30` in the output.

```text
PASS. CD008782, AL30 at 10%: 5,973 checks, 7,023 judgments in total.
```

In this replay, 5,973 random checks found no further matches. Adding these checks to the first 1,050 decisions gives 7,023 abstracts screened and **3,484 left unread**. The archived decisions confirm that the team found all 45 matches.

## Check the 2018 Full PPR comparison

This **exploratory** comparison in Section IV-D and Supplement I, Table S25, asks whether Retained still saves work when the prior–posterior ratio (PPR) test also keeps earlier exclusions. Both rules start after the first 25% of each list. The recall goal is 95% and the risk limit is 5% per topic.

```sh
python -ISB studies/ppr/clef2018/check.py
```

| Ranking | Retained | Sparse Full PPR | Expected judgments saved across 30 topics | Topics favoring Retained |
|---|---:|---:|---:|---:|
| UWB | 64.72% | 69.31% | 10,022 | 29 of 30 |
| Sheffield | 94.28% | 96.15% | 4,084 | 26 of 30 |

Workload includes the ranked first pass. Savings use unrounded expectations. On Sheffield, Retained beat both Full PPR variants overall but required 0.82 percentage points more work than Target-59 in the planned comparison.

The check verifies 60 Retained results and compares the 120 Full PPR integer results with two numerical calculations. It rebuilds the [summary](studies/ppr/clef2018/summary.csv), [topic results](studies/ppr/clef2018/topics.csv) and [leave-one-out results](studies/ppr/clef2018/leave_one_out.csv). See the [analysis guide](studies/ppr/clef2018/README.md) to regenerate the integer counts from the archived ranks.

## How the rules work

Reviewers shuffle the unread abstracts once. After each decision, they test whether too many matches could still be missing. **Current** uses all decisions so far to run the latest test. **Retained** also remembers which match totals earlier tests ruled out.

[Algorithm 2](scripts/retained.py) stores one upper bound U. It starts at N, the number of unread abstracts. At each check, it removes impossible totals and lowers U while the likelihood test rules out the count at U. The team can stop once U falls below the smallest count that would put recall below target. Page 4 of [Supplement A](Technical_Supplement.pdf#page=4) explains why at most 2N + 1 likelihood comparisons are needed across the audit. The check counts these comparisons separately from abstracts read.

For a fixed list, verifiable decisions and a uniform shuffle, each rule limits the chance of stopping below 95% recall to 5% across all checks in one review. If a required decision cannot be verified, the audit withholds certification.

The example uses a 10% first pass. For a new review, the paper recommends reading the first 25% in rank order, rounding down, then using Retained. Neither rule needs a separate sample before screening.

## Compare with Target-59 in the complete archive

Extract `Recall_Audit_Reproducibility.zip` and open `IEEE_Submission`. Compare Retained with Target-59. That method samples at random until it finds 59 matches or exhausts the list. If it finds 59, it follows the ranking until it reaches all 59 sampled matches.

```sh
python -IB scripts/quarter.py
```

Each abstract screened counts as one judgment per review. The output shows the expected percentage of entries screened, including the first pass. A positive `saved_pp` means Retained saved work, measured in percentage points.

The CLEF 2017 and 2018 collections each contain 30 medical reviews. After a 25% first pass, Retained required fewer expected judgments overall than Target-59 on five of six rankings. On Sheffield 2018, it required 0.82 percentage points more.

## Verify the archive

Run these commands from `IEEE_Submission` before editing any files. Allow several minutes.

```sh
python -IBu scripts/verify_release.py --full
python -IBu scripts/validate_studies.py
```

The first checks both file manifests, the four main tables and the original analyses. The second runs 16 additional checks. For the separate CLEF 2018 and drug review calculations, follow **Replay the later reviews** in the extracted `README.md`.

## Scope of the evidence

The CLEF 2018 comparison with Target-59 and the analysis of final inclusion in 15 drug reviews followed local plans without public preregistration. The analysis of abstract screening in those same drug reviews was exploratory.

The study measured screening decisions. It did not measure reading time or clinical outcomes. The separate AI log analysis concerns recorded writes and cannot verify a provider invoice.

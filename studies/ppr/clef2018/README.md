# CLEF 2018 comparison with Full PPR

This exploratory analysis accompanies Section IV-D and Supplement I. The original local plan in `studies/confirmation/Protocol.md` did not include Full PPR. UWB and Sheffield rank the same 30 topics. Each ranking contains 218,496 topic–article pairs. The first pass screens the first quarter of each list, rounded down, for a total of 54,613 judgments.

Retained and Full PPR both keep earlier exclusions. After the first pass, the remaining abstracts appear in uniform random order without replacement. Each rule targets 95% recall at a 5% risk limit per topic. Work includes the first pass and excludes ranking and full-text feedback. The measured quantity is expected judgments over shuffles. We did not measure reviewer time.

## Check the archived results

Run from the repository root or the `IEEE_Submission` folder in the reproducibility archive. The commands also work from the root of the LaTeX project. Use Python 3.12 with assertions enabled. The check uses only the standard library. It writes scratch files in a temporary directory and leaves the archive untouched.

```sh
python3 -ISB studies/ppr/clef2018/check.py
```

This verifies seven original input and code hashes, recomputes the first-pass counts from the archived ranks, checks all 60 Retained results against the original study and compares 120 Full PPR counts with both numerical calculations. It also regenerates the three CSV tables from the integer results and compares them byte for byte.

## Recompute from archived ranks

On Linux, use Bash, GNU coreutils, Python 3.12, g++ with C++17 and OpenMP, and the GMP C and C++ development libraries. No network connection is required. Choose one command. Both run in a temporary folder and default to two OpenMP threads. Set `OMP_NUM_THREADS` to change the thread count.

Recompute Retained and both numerical Full PPR methods, then check against the saved integer counts.

```sh
bash studies/ppr/clef2018/reproduce.sh .
```

To regenerate the Full PPR integer counts as well, use the longer run.

```sh
bash studies/ppr/clef2018/reproduce.sh . --exact
```

## Read the results

- `summary.csv` reports pooled expected workloads, maximum topic risks in percent and the range after omitting one topic at a time. A positive gap means Retained required fewer judgments. Gap calculations use unrounded expectations.
- `topics.csv` reports per-topic expectations and shortfall probabilities. `leave_one_out.csv` removes both the work and the entry count for each omitted topic. These ranges measure sensitivity to the topic mix.
- `cases.txt` lists ranking, first-pass percentage, topic, first-pass size, unread count N, first-pass matches L and unread matches H. `retained_exact.txt` records Retained work and risk as fractions.
- `all_exact.txt` gives ranking, first-pass percentage, topic, prior parameter q, the number of possible placements C(N,H), and pairs of residual draw totals and shortfall counts for Latest, Upper and Full PPR, in that order. The prior is Beta(1/q, 1) with q = 1 for flat or 99 for sparse. Divide the last two integers by C(N,H) to obtain expected random draws and shortfall probability for Full PPR. Add the first-pass size to the draws to obtain total work.
- `all_approx.txt` and `forward.txt` record numerical calculations by candidate total and by draw. Both use the same rankings. `integer_checks.log` and `integer_cross.log` document the comparisons with the integer calculation. CSV entries are rounded for display.

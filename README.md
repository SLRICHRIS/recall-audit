# How Many Abstracts Should Reviewers Read to Reach 95 Percent Recall?

A reviewer screens part of a ranked list, shuffles the unread abstracts once and checks whether to stop after each decision. **Current** uses the latest check. **Retained** remembers the match totals ruled out at earlier checks.

## Files

- [Reproducibility archive](Recall_Audit_Reproducibility.zip) contains the Python implementations, derived data, protocols, table inputs, verification scripts and the supplement. Open the file and choose **Download raw file**.
- [Technical supplement](Technical_Supplement.pdf) contains the proofs, comparison methods and replication instructions for Supplements A–I.
- [SHA-256 checksums](SHA256SUMS.txt) cover both downloads.

## Run the offline checks

Extract the archive and open a terminal in the extracted folder. Use CPython 3.12 with assertions enabled. The following commands use the standard library and require no network connection.

```sh
cd IEEE_Submission
python -IBu scripts/verify_release.py --full
python -IBu scripts/validate_studies.py
```

The first command checks both internal file manifests, rebuilds the table entries and checks the original analyses. The second runs the additional studies. The README inside the archive gives commands for the later review collections, optional model refits and retrieval from public sources.

## Reading the results

For the dementia example, run `python -IB scripts/application_cases.py`. For the comparison after screening the first quarter, run `python -IB scripts/quarter.py`. The results are based on archived decisions. They measure screening workload in judgments. They do not measure reading time or clinical outcomes.

The study plans for the later collections have local time records. They were not publicly preregistered. The AI log analysis concerns recorded writes. It does not validate a provider invoice.

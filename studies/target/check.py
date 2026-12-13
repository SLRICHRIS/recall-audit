"""Exact CLEF replay of Target and the family of QBCB cutoffs with fixed sample size.

Run python -IB studies/target/check.py from the extracted IEEE_Submission folder.
Use --write in a development copy to regenerate the three CSV files.
"""
from __future__ import annotations

import argparse
import csv
from decimal import Decimal, localcontext
from fractions import Fraction as F
from functools import lru_cache
from io import StringIO
from itertools import combinations, permutations
import json
from math import comb
from pathlib import Path

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[1] / "evidence_package" / "experiments"
T70, T95, LIMIT = F(7, 10), F(19, 20), F(1, 20)
RANKERS = ("strathclyde_bm25", "sheffield_4", "strathclyde_al30", "waterloo_b")


def decimal(value, places=10):
    with localcontext() as context:
        context.prec = 48
        return format(Decimal(value.numerator) / value.denominator, f".{places}f")


def read(path):
    return json.loads((BASE / path).read_text(encoding="utf-8"), parse_float=F)


def cutoff(k):
    """Least nontrivial j with P(Binomial(k, 19/20) >= j) <= 1/20, or k+1."""
    mass = 0
    denominator = 20**k
    for j in range(k, -1, -1):
        mass += comb(k, j) * 19**j
        if 20 * mass > denominator:
            return j + 1
    raise ArithmeticError("No crossing")


def shortfall(R, k, j, target):
    """Count every screened positive, including any calibration positives after rank j."""
    if R < k:
        return F(0)
    # At most u positives allow recall strictly below target. Of these,
    # k-j calibration positives lie beyond the ranked stopping point.
    u = (target.numerator * R - 1) // target.denominator
    prefix = u - (k - j)
    if prefix < j:
        return F(0)
    return F(sum(comb(prefix, a) * comb(R - prefix, k - a)
                 for a in range(j, min(k, prefix) + 1)), comb(R, k))


@lru_cache(maxsize=None)
def position_law(R, k, j):
    """P(J=i), represented by integer masses and one common denominator."""
    assert 1 <= j <= k <= R
    denom = comb(R, k)
    weights = [(i, comb(i - 1, j - 1) * comb(R - i, k - j))
               for i in range(j, R - (k - j) + 1)]
    if sum(w for i, w in weights) != denom:
        raise ArithmeticError("Order statistic probabilities do not sum to one")
    for t in (T70, T95):
        failure = sum(w for i, w in weights
                      if (i + k - j) * t.denominator < t.numerator * R)
        assert F(failure, denom) == shortfall(R, k, j, t)
    return weights, denom


def evaluate(n, ranks, k, j):
    R = len(ranks)
    if R < k:
        return F(n), F(0), F(0)
    weights, den = position_law(R, k, j)
    total = 0
    for i, ways in weights:
        end = ranks[i - 1]
        negatives_after = n - end - (R - i)
        # Extra targets are already judged. Each later negative enters
        # calibration with probability k/(R+1), independent of target identity.
        total += ways * ((R + 1) * (end + k - j) + k * negatives_after)
    work = F(total, (R + 1) * den)
    assert k <= work <= n
    return work, shortfall(R, k, j, T70), shortfall(R, k, j, T95)


def save_or_compare(name, rows, write):
    buf = StringIO()
    csvout = csv.writer(buf, lineterminator="\n")
    csvout.writerows(rows)
    data = buf.getvalue().encode("utf-8")
    if write:
        (HERE / name).write_bytes(data)
    elif (HERE / name).read_bytes().replace(b"\r\n", b"\n") != data:
        raise ValueError(f"Recalculated results disagree with {name}")


def verify_orders():
    """Check the counting identity by summing every sample order for 2 to 5 indices."""
    count = 0
    for n in range(2, 6):
        for R in range(1, n + 1):
            for pos in combinations(range(1, n + 1), R):
                for k in range(1, R + 2):
                    for j in range(1, k + 1):
                        work = below70 = below95 = total = 0
                        for order in permutations(range(1, n + 1)):
                            used, targets = set(), []
                            for ind in order:
                                used.add(ind)
                                if ind in pos:
                                    targets.append(ind)
                                    if len(targets) == k:
                                        break
                            if len(targets) == k:
                                end = sorted(targets)[j - 1]
                                used.update(range(1, end + 1))
                            work += len(used)
                            recall = F(len(used.intersection(pos)), R)
                            below70 += recall < T70
                            below95 += recall < T95
                            total += 1
                        brute = tuple(F(y, total) for y in (work, below70, below95))
                        assert brute == evaluate(n, pos, k, j)
                        count += 1
    print("Exhaustive counting checks", count)


def check(write=False):
    verify_orders()
    inputs = read("clef_rankings/rank_inputs.json")
    inputs[RANKERS[0]] = read("document_review/topics.json")
    reported = read("clef_rankings/rank_topic_results.json")
    reported[RANKERS[0]] = read("document_review/topic_results.json")
    assert set(inputs) == set(RANKERS)
    cohort = {topic: (v["n"], len(v["positive_ranks"]))
              for topic, v in inputs[RANKERS[0]].items()}
    n_all = sum(n for n, R in cohort.values())
    assert len(cohort) == 30 and n_all == 117561 and sum(R for n, R in cohort.values()) == 1857
    max_r = max(R for n, R in cohort.values())
    assert max_r == 460 and T95**59 <= LIMIT < T95**58
    cuts = {k: cutoff(k) for k in range(1, max_r + 1)}
    nontrivial = [(k, j) for k, j in cuts.items() if j <= k]
    assert len(nontrivial) == 402 and nontrivial[0] == (59, 59)
    assert next((k, j) for k, j in nontrivial if j < k) == (93, 92)
    topic = [["ranking", "topic", "items", "positives", "target10_mean_judgments",
              "target10_p_below_70", "target10_p_below_95",
              "target59_mean_judgments", "target59_p_below_95"]]
    aggregate = [["ranking", "k", "j", "expected_judgments", "work_pct",
                  "max_p_below_70", "max_p_below_95", "topic_max_p_below_95",
                  "topics_p_below_95_gt_0.05", "topics_with_fewer_than_k_positives"]]
    sweep = [["ranking", "k", "j", "expected_judgments", "work_pct", "max_p_below_95"]]
    for name in RANKERS:
        data = inputs[name]
        assert {a: (v["n"], len(v["positive_ranks"])) for a, v in data.items()} == cohort
        familiar = {}
        for t, v in sorted(data.items()):
            n, ranks = v["n"], v["positive_ranks"]
            assert sorted(set(ranks)) == ranks and 1 <= ranks[0] <= ranks[-1] <= n
            w10, p70, p95 = evaluate(n, ranks, 10, 10)
            w59, _, p59 = evaluate(n, ranks, 59, 59)
            rec = reported[name][t]["qbcb"]
            assert abs(w59 - rec["mean_judgments"]) <= F(51, 10**10)
            assert abs(p59 - rec["false_stop_probability"]) <= F(51, 10**14)
            assert p70 <= LIMIT and p59 <= LIMIT
            topic.append([name, t, n, len(ranks), decimal(w10), decimal(p70, 14),
                          decimal(p95, 14), decimal(w59), decimal(p59, 14)])
            familiar[t] = (w10, w59)
        candidates = []
        for k, j in [(10, 10), *nontrivial]:
            values = {t: evaluate(v["n"], v["positive_ranks"], k, j)
                      for t, v in data.items()}
            expected = sum(v[0] for v in values.values())
            at70 = max(v[1] for v in values.values())
            at95, worst_topic = max((v[2], t) for t, v in values.items())
            over = sum(v[2] > LIMIT for v in values.values())
            work_pct = 100 * expected / n_all
            row = [name, k, j, decimal(expected), decimal(work_pct)]
            if k in (10, 59, 93):
                less = sum(R < k for n, R in cohort.values())
                aggregate.append(row + [decimal(at70, 18), decimal(at95, 14),
                                        worst_topic, over, less])
            if k >= 59:
                sweep.append(row + [decimal(at95, 14)])
                candidates.append((expected, k))
                assert at95 <= LIMIT
            if k in (10, 59):
                assert expected == sum(r[int(k == 59)] for r in familiar.values())
            if k == 10:
                assert over == 24
        best = min(candidates)
        assert best[1] == 59 and all(E > best[0] for E, k in candidates if k != 59)
        print(name, "best common QBCB sample size", best[1], "work %",
              decimal(100 * best[0] / n_all, 6))
    for filename, rows in (("topics.csv", topic), ("summary.csv", aggregate),
                           ("qbcb_sweep.csv", sweep)):
        save_or_compare(filename, rows, write)
        print(filename, len(rows) - 1, "data rows")
    print("PASS. All 120 matched Target-59 costs and risks agree with the archive.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="Write CSV files instead of verifying.")
    check(parser.parse_args().write)

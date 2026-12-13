"""Run Retained (Algorithm 2) after a completed first pass. Standard library only.

Algorithm 2 keeps one upper bound U on the number of matches in the original
unread list. See Supplement A for the proof and the 2N + 1 comparison bound.
Run this file to check the bound, stopping decisions and archived dementia example.
"""
from fractions import Fraction as F
from math import comb
from random import SystemRandom

TARGET, LIMIT = F(19, 20), F(1, 20)


def _scan(ids, order, resolve, rho, alpha, literal=False, *, on_compare=None):
    """Run Algorithm 2 on an already shuffled order. Start audits with retained_audit."""
    if literal:
        if on_compare is not None:
            raise ValueError("The comparison bound applies only to Algorithm 2.")
        return _literal_scan(ids, order, resolve, rho, alpha)

    L, N = len(ids), len(order)
    p, q = rho.numerator, rho.denominator
    u, v = alpha.numerator, alpha.denominator
    U = N
    for t in range(N + 1):
        x = len(ids) - L
        h = (L + x) * q // p + 1 - L
        U = min(U, x + N - t)
        while U >= h:
            a = ((L + U) * p - 1) // q - L  # a_U from (6)
            d = U - a
            # alpha * f_a >= f_U from (3), after exact factorial cancellation.
            reject = (u * comb(N - a, d) * comb(U - x, d) >=
                      v * comb(U, d) * comb(N - t - a + x, d))
            if on_compare is not None:
                on_compare(t, U, reject)
            if not reject:
                break
            U -= 1
        if U < h:
            return "certify", t, ids
        label = resolve(order[t])
        if type(label) is not bool:
            return "withhold", t, ids
        if label:
            ids.append(order[t])
    raise ArithmeticError("A complete review must leave no feasible unsafe count.")


def retained_audit(found, remaining, resolve, rho=TARGET, alpha=LIMIT, *, literal=False):
    """Return decision, number of resolved draws and all confirmed match IDs.

    Pass distinct, disjoint, hashable IDs of first-pass matches and unread items.
    The list and labels must be fixed. resolve(id) returns True for a match,
    False for a confirmed nonmatch, or None to withhold certification. Exceptions
    propagate. Do not restart an unsuccessful audit at the same risk limit.
    When the list has no matches, recall is undefined and none can be missed.
    Use literal=True only to cross-check small lists by enumerating counts.
    """
    if any(not isinstance(f, F) or not 0 < f < 1 for f in (rho, alpha)):
        raise ValueError("Use fractions.Fraction values strictly between zero and one.")
    ids, order = list(found), list(remaining)
    if len(set(ids + order)) != len(ids) + len(order):
        raise ValueError("Duplicate or overlapping IDs.")
    SystemRandom().shuffle(order)
    return _scan(ids, order, resolve, rho, alpha, literal)


def _literal_scan(ids, order, resolve, rho, alpha):
    """Slow reference for tests only. Enumerate all unsafe counts explicitly."""
    L, N = len(ids), len(order)
    p, q = rho.numerator, rho.denominator
    u, v = alpha.numerator, alpha.denominator
    rejected = set()
    for t in range(N + 1):
        x = len(ids) - L
        h = (L + x) * q // p + 1 - L
        unsafe = set(range(h, x + N - t + 1))
        for j in unsafe - rejected:
            a = ((L + j) * p - 1) // q - L
            if u * comb(N - t, a - x) * comb(N, j) >= (
                    v * comb(N - t, j - x) * comb(N, a)):
                rejected.add(j)
        if unsafe <= rejected:
            return "certify", t, ids
        label = resolve(order[t])
        if type(label) is not bool:
            return "withhold", t, ids
        if label:
            ids.append(order[t])
    raise ArithmeticError("A complete review must leave no feasible unsafe count.")


def _check():
    """Exhaust finite binary paths. No new empirical observations are generated."""
    from collections import Counter
    from itertools import product
    from pathlib import Path
    import json

    if not __debug__:
        raise RuntimeError("Enable assertions for the checks.")

    def checked_scan(ids, order, resolve, rho, alpha):
        """Count likelihood comparisons only, including the check at t = 0."""
        N = len(order)
        lowered = unchanged = 0
        last_rejected, last_failed_check = N + 1, -1

        def observe(t, U, reject):
            nonlocal lowered, unchanged, last_rejected, last_failed_check
            assert 1 <= U < last_rejected and last_failed_check < t <= N
            if reject:
                last_rejected = U
                lowered += 1
            else:
                last_failed_check = t
                unchanged += 1

        result = _scan(ids, order, resolve, rho, alpha, on_compare=observe)
        assert lowered <= N and unchanged <= result[1] + 1
        assert lowered + unchanged <= 2 * N + 1
        return result, lowered + unchanged

    # Independent likelihood from an ordered product of conditional probabilities.
    def reference(N, L, path, rho, alpha):
        likelihood = [F(1) for _ in range(N + 1)]
        excluded = set()
        x = 0
        for t in range(N + 1):
            unsafe = {j for j, f in enumerate(likelihood) if f and L + x < rho * (L + j)}
            for j in unsafe:
                a = max(k for k in range(j) if L + k < rho * (L + j))
                if alpha * likelihood[a] >= likelihood[j]:
                    excluded.add(j)
            if unsafe <= excluded:
                return t, x
            for j, f in enumerate(likelihood):
                if f:
                    available = j - x if path[t] else N - t - (j - x)
                    likelihood[j] = f * available / (N - t)
            x += path[t]

    count = 0
    for rho, alpha in [(TARGET, LIMIT), (F(2, 3), F(1, 4)), (F(9, 10), F(1, 3))]:
        for N in range(8):
            for L in (0, 1, 3, 18, 19, 38):
                failures = Counter()
                for path in product((False, True), repeat=N):
                    t, x = reference(N, L, path, rho, alpha)
                    hits = [i for i in range(t) if path[i]]
                    assert len(hits) == x
                    ids = list(range(-L, 0))
                    result, _ = checked_scan(ids.copy(), range(N), path.__getitem__,
                                             rho, alpha)
                    literal = _scan(ids.copy(), range(N), path.__getitem__,
                                    rho, alpha, literal=True)
                    assert result == literal == ("certify", t, ids + hits)
                    H = sum(path)
                    failures[H] += L + x < rho * (L + H)
                    count += 1
                assert all(failures[H] <= alpha * comb(N, H) for H in range(N + 1))
    print("PASS. Both implementations match exact sequential likelihoods on",
          count, "paths, including nondefault targets and limits.")
    for literal in (False, True):
        def audit(found, remaining, resolve):
            return retained_audit(found, remaining, resolve, literal=literal)
        assert audit([], [], None) == ("certify", 0, [])
        assert audit([], [0], lambda i: None) == ("withhold", 0, [])
        assert audit([], [0], lambda i: True) == ("certify", 1, [0])
        assert audit(range(19), [19], None) == ("certify", 0, list(range(19)))
        try:
            audit([0], [0], None)
        except ValueError:
            pass
        else:
            raise AssertionError("Overlapping IDs accepted.")
    print("PASS. Empty list, unavailable label, match, immediate stop and ID checks.")

    root = Path(__file__).resolve().parents[1]
    data = root / "evidence_package/experiments/clef_rankings/rank_inputs.json"
    review = json.loads(data.read_text(encoding="utf-8"))["strathclyde_al30"]["CD008782"]
    ranks = set(review["positive_ranks"])
    n = review["n"]
    prefix = n // 10
    assert (n, prefix, len(ranks), max(ranks)) == (10507, 1050, 45, 601)
    # All residual labels here are negative, so every order has the same boundary.
    remaining = range(prefix + 1, n + 1)
    ans = retained_audit(sorted(ranks), remaining, ranks.__contains__)
    assert ans == ("certify", 5973, sorted(ranks))
    replay, comparisons = checked_scan(sorted(ranks), remaining, ranks.__contains__,
                                       TARGET, LIMIT)
    assert replay == ans
    print("PASS. CD008782, AL30 at 10%: 5,973 checks, 7,023 judgments in total.")
    print(f"PASS. Algorithm 2 used at most 2N + 1 likelihood comparisons on all "
          f"{count} paths and CD008782 ({comparisons:,} of {2 * len(remaining) + 1:,}).")

    # Section V-E is a mathematical comparison, separate from the observed replay.
    # Compare exact ordered-sequence likelihoods for two adjacent possible totals.
    N, L = n - prefix, len(ranks)
    def ratio(j, t, x):
        partner = (19 * (L + j) - 1) // 20 - L
        def likelihood(k):
            return F(comb(N - t, k - x), comb(N, k))
        return likelihood(partner) / likelihood(j)
    # Section II-A, probability of missing all three in 1,000 checks.
    assert round(100*F(comb(N-1000, 3),comb(N,3))) == 72
    before3, before4 = (ratio(j, 5972, 0) for j in (3, 4))
    after4 = ratio(4, 5973, 1)
    assert before3 < 20 <= before4 and after4 == before4/4 < 20
    assert [round(1000 * z) for z in (before3, before4, after4)] == [19993, 20004, 5001]
    assert (L + 1)*20 >= (L + 3)*19 and (L + 1)*20 < (L + 4)*19
    assert ratio(4, 7261, 1) < 20 <= ratio(4, 7262, 1)
    print("PASS. Section V-E hypothetical first match and Section VII-B boundary.")


if __name__ == "__main__":
    _check()

"""Exact small-scale laboratory for binary optimality in the integer
linear programming formulation of three-term arithmetic-progression-free
sets (Pal, arXiv:2612.30629v1).

The paper studies, for ``k >= 3``, the problem ``L_n^(k)``: maximise
``sum_i x_i`` over nonnegative integers ``x_1..x_n`` subject to

    sum_{j=0}^{k-1} x_{i+jd} <= k-1     for every k-term progression
                                        i, i+d, ..., i+(k-1)d in [n].

Restricting to binary variables gives ``A_k(n)``, the largest size of a
k-term-progression-free subset of ``[n]``.  Writing ``Z(n)`` for the
optimum of ``L_n^(3)`` (binary restriction dropped), the paper proves
that for every ``n >= 9`` *every* optimal solution is binary, so
``Z(n) = A_3(n)``, and that the threshold 9 is sharp (at ``n = 8`` the
vector ``(2,0,0,0,0,0,0,2)`` is optimal but not binary).

Everything here is exact: backtracking with a proved interval bound for
the integer problems, a two-phase simplex over ``Fraction`` for the LP
relaxations (with primal and dual certificates checked exactly), and
integer/Fraction arithmetic everywhere else.  Floats appear only in the
seeded Monte Carlo table.

Scope note: this lab does not reprove the theorem for all ``n``.  It
certifies the small cases by complete enumeration, audits each lemma of
the proof numerically, measures how far the best *nonbinary* feasible
vector falls below the optimum, solves the LP relaxation exactly, and
explores the ``k = 4, 5`` analogues the paper does not treat, where
binary optimality turns out to fail again at larger ``n``.
"""

from collections import Counter
from fractions import Fraction
import random

__all__ = [
    "progressions",
    "is_feasible",
    "violations",
    "solve_exact",
    "table_k",
    "count_feasible",
    "feasible_total_distribution",
    "lemma2_survivors",
    "max_with_fixed",
    "proof_case_slack",
    "lemma4_gap",
    "solve_lp_exact",
    "lp_relaxation",
    "forced_coordinates",
    "reflection_orbits",
    "solve_weighted",
    "constraint_redundancy",
    "greedy_ap_free",
    "ternary_set",
    "random_greedy_sizes",
]


# ---------------------------------------------------------------------------
# Progressions and feasibility
# ---------------------------------------------------------------------------

def progressions(n, k=3):
    """All k-term arithmetic progressions in [n], as tuples of positions
    (1-based), ordered by first term then difference."""
    if n < 1 or k < 2:
        raise ValueError("need n >= 1 and k >= 2")
    out = []
    for i in range(1, n + 1):
        d = 1
        while i + (k - 1) * d <= n:
            out.append(tuple(i + j * d for j in range(k)))
            d += 1
    return out


def violations(x, k=3, rhs=None):
    """Progressions whose coordinate sum exceeds the right-hand side
    (default ``k - 1``).  ``x`` is a sequence indexed from position 1."""
    if rhs is None:
        rhs = k - 1
    return [t for t in progressions(len(x), k)
            if sum(x[p - 1] for p in t) > rhs]


def is_feasible(x, k=3, rhs=None):
    """True iff ``x`` is nonnegative integral and satisfies every
    progression constraint (with the given right-hand side)."""
    if any((not isinstance(v, int)) or v < 0 for v in x):
        return False
    return not violations(x, k=k, rhs=rhs)


# ---------------------------------------------------------------------------
# Exact integer solver (branch and bound)
# ---------------------------------------------------------------------------
#
# Coordinates are assigned left to right.  A progression constraint is
# checked exactly when its last term is assigned, which caps the value
# allowed at each position.  The pruning bound is the interval bound:
# the not-yet-assigned coordinates form a consecutive interval of length
# ``rem``; the progressions lying entirely inside it are, up to
# translation, those of ``L_rem^(k)``, and every other constraint only
# restricts them further.  Hence the additional total is at most the
# already-computed optimum for interval length ``rem`` (for the binary
# mode ``A_k(rem)``; for the nonbinary mode ``Z_k(rem)`` once a
# coordinate >= 2 has been placed, and the best nonbinary total on an
# interval of length ``rem`` before that).  Tables are therefore built
# in increasing ``n`` and each row supplies bounds for the next.

def _initial_bounds(k):
    """Bounds for interval lengths 0 and 1 (no progression fits, so a
    single coordinate can reach ``k - 1``; the binary cap is 1)."""
    return [0, k - 1], [0, 1], [0, k - 1]


def _solve(n, k, mode, bounds, fixed=None, collect=True, rhs=None,
           drop=None):
    """Branch-and-bound core.

    ``mode`` is ``"Z"`` (any nonnegative integers), ``"A"`` (binary) or
    ``"NB"`` (at least one coordinate >= 2).  ``bounds`` is the triple
    ``(Zb, Ab, NBb)`` of interval optima for lengths ``< n`` (longer
    entries are ignored).  ``fixed`` optionally pins coordinates
    ``{position: value}``.  ``rhs`` overrides the progression
    right-hand side (default ``k - 1``); ``drop`` optionally removes a
    single progression constraint.  When ``rhs``/``drop``/``fixed`` are
    used the interval bound is only valid if the caller passes bounds
    that dominate the modified problem; the public wrappers below pass
    the trivial bound in those cases.
    """
    if rhs is None:
        rhs = k - 1
    cap = 1 if mode == "A" else rhs
    ends = {}
    for t in progressions(n, k):
        if drop is not None and t == drop:
            continue
        ends.setdefault(t[-1], []).append(t[:-1])
    Zb, Ab, NBb = bounds
    fixed = fixed or {}
    best = [-1]
    sols = []
    nodes = [0]
    x = [0] * n

    def rec(i, total, has_nb):
        nodes[0] += 1
        rem = n - i + 1
        if 0 <= rem < len(Zb):
            if mode == "A":
                add = Ab[rem]
            elif mode == "NB" and not has_nb:
                add = NBb[rem]
            else:
                add = Zb[rem]
            if total + add < best[0]:
                return
        if i > n:
            if mode == "NB" and not has_nb:
                return
            if total > best[0]:
                best[0] = total
                sols.clear()
                sols.append(tuple(x))
            elif total == best[0] and collect:
                sols.append(tuple(x))
            return
        ub = cap
        for pre in ends.get(i, ()):  # progressions ending at i
            s = 0
            for p in pre:
                s += x[p - 1]
            if rhs - s < ub:
                ub = rhs - s
        if i in fixed:
            v = fixed[i]
            if v <= ub:
                x[i - 1] = v
                rec(i + 1, total + v, has_nb or v >= 2)
                x[i - 1] = 0
            return
        for v in range(ub, -1, -1):
            x[i - 1] = v
            rec(i + 1, total + v, has_nb or v >= 2)
        x[i - 1] = 0

    rec(1, 0, False)
    return best[0], sols, nodes[0]


_TABLE_CACHE = {}


def table_k(k, n_max):
    """Rows for interval lengths ``1..n_max`` for general ``k``.

    Each row is a dict with ``n``, ``Z`` (integer optimum), ``A``
    (binary optimum), ``NB`` (best total of a nonbinary feasible
    vector), the numbers of optimal / binary-optimal vectors, the
    optimal vectors themselves, and the search-node counts.  Results
    are cached per ``k`` and extended on demand.
    """
    cache = _TABLE_CACHE.setdefault(k, {"rows": [], "bounds": None})
    rows = cache["rows"]
    if cache["bounds"] is None:
        cache["bounds"] = _initial_bounds(k)
    Zb, Ab, NBb = cache["bounds"]
    while len(rows) < n_max:
        n = len(rows) + 1
        bounds = (Zb, Ab, NBb)
        z, zsols, znodes = _solve(n, k, "Z", bounds)
        a, asols, anodes = _solve(n, k, "A", bounds)
        nb, nbsols, nbnodes = _solve(n, k, "NB", bounds)
        for arr, val in ((Zb, z), (Ab, a), (NBb, nb)):
            while len(arr) <= n:
                arr.append(0)
            arr[n] = val
        rows.append({
            "n": n, "k": k, "Z": z, "A": a, "NB": nb,
            "optima": zsols, "binary_optima": asols,
            "nonbinary_best": nbsols,
            "nodes": znodes, "binary_nodes": anodes,
            "nonbinary_nodes": nbnodes,
        })
    return rows[:n_max]


def solve_exact(n, k=3, mode="Z"):
    """Exact optimum for one ``n`` (building the table up to ``n``).

    Returns ``(value, optimal_vectors, nodes)``.  ``mode`` is ``"Z"``,
    ``"A"`` or ``"NB"`` as in :func:`table_k`.
    """
    row = table_k(k, n)[n - 1]
    if mode == "Z":
        return row["Z"], row["optima"], row["nodes"]
    if mode == "A":
        return row["A"], row["binary_optima"], row["binary_nodes"]
    if mode == "NB":
        return row["NB"], row["nonbinary_best"], row["nonbinary_nodes"]
    raise ValueError("mode must be 'Z', 'A' or 'NB'")


def _trivial_bounds(n, k, rhs):
    """Bounds that dominate any variant problem: each remaining
    coordinate contributes at most ``rhs`` (at most 1 in binary mode)."""
    return ([rhs * r for r in range(n + 1)],
            [r for r in range(n + 1)],
            [rhs * r for r in range(n + 1)])


def max_with_fixed(n, fixed, k=3):
    """Best total over feasible vectors with pinned coordinates
    ``fixed = {position: value}``; returns ``(value, optima)`` with
    ``value = -1`` if the pins are infeasible."""
    value, sols, _ = _solve(n, k, "Z", _trivial_bounds(n, k, k - 1),
                            fixed=fixed)
    return value, sols


def constraint_redundancy(n, k=3):
    """For each progression constraint, the optimum of ``L_n^(k)`` with
    that single constraint removed.  A constraint is *essential* (for
    the value) if removing it strictly increases the optimum."""
    base, _, _ = solve_exact(n, k=k, mode="Z")
    out = []
    for t in progressions(n, k):
        value, _, _ = _solve(n, k, "Z", _trivial_bounds(n, k, k - 1),
                             drop=t, collect=False)
        out.append((t, value, value > base))
    return base, out


# ---------------------------------------------------------------------------
# Complete enumeration of feasible vectors (small n)
# ---------------------------------------------------------------------------

def _enumerate_feasible(n, k=3, rhs=None):
    if rhs is None:
        rhs = k - 1
    ends = {}
    for t in progressions(n, k):
        ends.setdefault(t[-1], []).append(t[:-1])
    x = [0] * n
    out = []

    def rec(i):
        if i > n:
            out.append(tuple(x))
            return
        ub = rhs
        for pre in ends.get(i, ()):
            ub = min(ub, rhs - sum(x[p - 1] for p in pre))
        for v in range(ub + 1):
            x[i - 1] = v
            rec(i + 1)
        x[i - 1] = 0

    rec(1)
    return out


def count_feasible(n, k=3):
    """Number of feasible vectors of ``L_n^(k)`` by complete
    enumeration (intended for ``n <= 20``)."""
    return len(_enumerate_feasible(n, k))


def feasible_total_distribution(n, k=3):
    """``Counter`` of totals over all feasible vectors."""
    return Counter(sum(x) for x in _enumerate_feasible(n, k))


# ---------------------------------------------------------------------------
# Lemma 2 of the paper: a coordinate equal to 2 kills almost everything
# ---------------------------------------------------------------------------

def lemma2_survivors(n, ell):
    """Positions that can still be nonzero when ``x_ell = 2`` in
    ``L_n^(3)``: ``ell`` itself plus every ``j`` sharing no three-term
    progression with ``ell`` (any progression through ``ell`` and ``j``
    forces ``x_j = 0``)."""
    killed = set()
    for t in progressions(n, 3):
        if ell in t:
            killed.update(t)
    killed.discard(ell)
    return [j for j in range(1, n + 1) if j not in killed]


def proof_case_slack(n):
    """Audit of the paper's induction step at dimension ``n >= 9``.

    Lemma 2 bounds a nonbinary optimum by ``2 + Z(q)`` with
    ``q <= floor((n+2)/4)`` (or by 4 when ``q <= 3``).  Returns a dict
    with ``q_max``, the resulting bound on any nonbinary total, the
    exact ``A_3(n)`` and the exact best nonbinary total, so the slack
    of the proof's bound against both can be read off.
    """
    rows = table_k(3, n)
    q_max = (n + 2) // 4
    if q_max <= 3:
        bound = 4
    else:
        bound = 2 + rows[q_max - 1]["Z"]
    row = rows[n - 1]
    return {"n": n, "q_max": q_max, "proof_bound": bound,
            "A": row["A"], "NB_exact": row["NB"],
            "slack_vs_A": row["A"] - bound,
            "slack_vs_exact": bound - row["NB"]}


def lemma4_gap(q):
    """Lemma 4 says ``A_3(3q) >= 2 A_3(q)`` (two translated copies).
    Returns ``(A_3(3q), 2 A_3(q), gap)``."""
    rows = table_k(3, 3 * q)
    a3q = rows[3 * q - 1]["A"]
    aq = rows[q - 1]["A"]
    return a3q, 2 * aq, a3q - 2 * aq


# ---------------------------------------------------------------------------
# Exact LP relaxation (two-phase simplex over Fraction)
# ---------------------------------------------------------------------------

def solve_lp_exact(c, A, b):
    """Maximise ``c^T x`` subject to ``A x <= b``, ``x >= 0`` exactly.

    ``b`` must be nonnegative.  Solved through the dual
    ``min b^T y`` s.t. ``A^T y >= c``, ``y >= 0`` with a two-phase
    tableau simplex over ``Fraction`` (Dantzig pricing, Bland
    tie-breaking on the leaving variable).  Returns
    ``(value, x, y)`` with ``x`` primal-optimal and ``y`` dual-optimal,
    both as lists of ``Fraction``; the caller can verify primal
    feasibility, dual feasibility and equality of the two objectives
    exactly, which certifies optimality independently of the simplex.
    """
    m = len(A)
    n = len(c)
    if any(v < 0 for v in b):
        raise ValueError("need b >= 0")
    # Dual tableau rows: sum_i A[i][j] y_i - s_j + a_j = c_j.
    N = m + 2 * n
    T = []
    for j in range(n):
        row = [Fraction(A[i][j]) for i in range(m)]
        row += [Fraction(-1) if t == j else Fraction(0) for t in range(n)]
        row += [Fraction(1) if t == j else Fraction(0) for t in range(n)]
        row.append(Fraction(c[j]))
        T.append(row)
    basis = [m + n + j for j in range(n)]

    def pivot(obj, e):
        leave = None
        best_ratio = None
        for i in range(n):
            if T[i][e] > 0:
                ratio = T[i][-1] / T[i][e]
                if (best_ratio is None or ratio < best_ratio
                        or (ratio == best_ratio
                            and basis[i] < basis[leave])):
                    best_ratio = ratio
                    leave = i
        if leave is None:
            raise ValueError("unbounded LP")
        piv = T[leave][e]
        T[leave] = [v / piv for v in T[leave]]
        for i in range(n):
            if i != leave and T[i][e] != 0:
                f = T[i][e]
                T[i] = [a - f * bb for a, bb in zip(T[i], T[leave])]
        if obj[e] != 0:
            f = obj[e]
            obj[:] = [a - f * bb for a, bb in zip(obj, T[leave])]
        basis[leave] = e

    def run(obj, allowed):
        # obj[j] = -(reduced profit); enter the most negative (Dantzig).
        while True:
            e = None
            most = Fraction(0)
            for j in range(N):
                if j in allowed and obj[j] < most:
                    most = obj[j]
                    e = j
            if e is None:
                return
            pivot(obj, e)

    # Phase I: maximise -sum of artificials.
    obj = [Fraction(0)] * (N + 1)
    for j in range(N):
        cj = Fraction(-1) if j >= m + n else Fraction(0)
        pi_a = sum(-T[i][j] for i in range(n))
        obj[j] = -(cj - pi_a)
    obj[-1] = sum(-T[i][-1] for i in range(n))
    run(obj, set(range(N)))
    if obj[-1] != 0:
        raise ValueError("infeasible LP")
    # Drive any remaining artificials out of the basis (their value is 0).
    for i in range(n):
        if basis[i] >= m + n:
            for j in range(m + n):
                if T[i][j] != 0:
                    piv = T[i][j]
                    T[i] = [v / piv for v in T[i]]
                    for t in range(n):
                        if t != i and T[t][j] != 0:
                            f = T[t][j]
                            T[t] = [a - f * bb
                                    for a, bb in zip(T[t], T[i])]
                    basis[i] = j
                    break
    # Phase II: maximise -b^T y.
    cvec = [Fraction(-b[i]) for i in range(m)] + [Fraction(0)] * (2 * n)
    # Columns of the artificials now hold B^{-1}; pi = c_B B^{-1}.
    pi = [sum(cvec[basis[i]] * T[i][m + n + t] for i in range(n))
          for t in range(n)]
    obj = [Fraction(0)] * (N + 1)
    for j in range(N):
        if j < m:
            col = [Fraction(A[j][t]) for t in range(n)]
        elif j < m + n:
            col = [Fraction(-1) if j - m == t else Fraction(0)
                   for t in range(n)]
        else:
            col = [Fraction(1) if j - m - n == t else Fraction(0)
                   for t in range(n)]
        obj[j] = -(cvec[j] - sum(pi[t] * col[t] for t in range(n)))
    obj[-1] = sum(cvec[basis[i]] * T[i][-1] for i in range(n))
    run(obj, set(range(m + n)))
    y = [Fraction(0)] * m
    for i, bv in enumerate(basis):
        if bv < m:
            y[bv] = T[i][-1]
    # Primal optimum x = -pi_final, read off the artificial columns.
    x = [-obj[m + n + t] for t in range(n)]
    return -obj[-1], x, y


def lp_relaxation(n, k=3, capped=False):
    """Exact LP relaxation of ``L_n^(k)``: maximise ``sum x_i`` over
    reals ``x >= 0`` with the progression constraints, optionally with
    the binary cap ``x_i <= 1`` added (the relaxation Gasarch et al.
    used).  Returns ``(value, x, dual)`` where ``dual`` is a list of
    ``(progression, weight)`` pairs with positive weight (plus
    ``(("cap", i), weight)`` entries when capped)."""
    progs = progressions(n, k)
    A = []
    b = []
    for t in progs:
        row = [0] * n
        for p in t:
            row[p - 1] = 1
        A.append(row)
        b.append(k - 1)
    labels = list(progs)
    if capped:
        for i in range(n):
            row = [0] * n
            row[i] = 1
            A.append(row)
            b.append(1)
            labels.append(("cap", i + 1))
    value, x, y = solve_lp_exact([1] * n, A, b)
    dual = [(labels[r], y[r]) for r in range(len(A)) if y[r] > 0]
    return value, x, dual


# ---------------------------------------------------------------------------
# Structure of the optimal face
# ---------------------------------------------------------------------------

def forced_coordinates(n, k=3):
    """Among all optimal vectors of ``L_n^(k)``: positions that are
    always 0, always >= 1, or take both kinds of value; plus the set of
    values each position takes."""
    _, optima, _ = solve_exact(n, k=k, mode="Z")
    values = [sorted({x[i] for x in optima}) for i in range(n)]
    always_zero = [i + 1 for i, vs in enumerate(values) if vs == [0]]
    always_pos = [i + 1 for i, vs in enumerate(values) if 0 not in vs]
    return {"values": values, "always_zero": always_zero,
            "always_positive": always_pos, "count": len(optima)}


def reflection_orbits(n, k=3):
    """Orbits of the optimal vectors under reflection
    ``i -> n + 1 - i``; returns ``(number_of_orbits,
    number_of_reflection_symmetric_optima)``."""
    _, optima, _ = solve_exact(n, k=k, mode="Z")
    seen = set()
    orbits = 0
    symmetric = 0
    for x in optima:
        if x in seen:
            continue
        r = tuple(reversed(x))
        orbits += 1
        if r == x:
            symmetric += 1
        seen.add(x)
        seen.add(r)
    return orbits, symmetric


# ---------------------------------------------------------------------------
# Weighted objectives (where binary optimality can break)
# ---------------------------------------------------------------------------

def solve_weighted(n, weights, k=3, binary=False, nonbinary_only=False):
    """Maximise ``sum w_i x_i`` over feasible vectors (binary ones if
    ``binary``; only nonbinary ones if ``nonbinary_only``), with exact
    ``Fraction`` weights.  Complete enumeration with a suffix bound;
    intended for ``n <= 18``.  Returns ``(value, optima)``."""
    w = [Fraction(v) for v in weights]
    if len(w) != n:
        raise ValueError("weights must have length n")
    cap = 1 if binary else k - 1
    ends = {}
    for t in progressions(n, k):
        ends.setdefault(t[-1], []).append(t[:-1])
    suffix = [Fraction(0)] * (n + 2)
    for i in range(n, 0, -1):
        suffix[i] = suffix[i + 1] + cap * w[i - 1]
    best = [None]
    sols = []
    x = [0] * n

    def rec(i, total, has_nb):
        if best[0] is not None and total + suffix[i] < best[0]:
            return
        if i > n:
            if nonbinary_only and not has_nb:
                return
            if best[0] is None or total > best[0]:
                best[0] = total
                sols.clear()
                sols.append(tuple(x))
            elif total == best[0]:
                sols.append(tuple(x))
            return
        ub = cap
        for pre in ends.get(i, ()):
            ub = min(ub, (k - 1) - sum(x[p - 1] for p in pre))
        for v in range(ub, -1, -1):
            x[i - 1] = v
            rec(i + 1, total + v * w[i - 1], has_nb or v >= 2)
        x[i - 1] = 0

    rec(1, Fraction(0), False)
    return best[0], sols


# ---------------------------------------------------------------------------
# Constructions and heuristics for A_3(n)
# ---------------------------------------------------------------------------

def greedy_ap_free(n):
    """Greedy three-term-progression-free subset of [n] (take each
    integer if it creates no progression with earlier picks)."""
    chosen = []
    chosen_set = set()
    for i in range(1, n + 1):
        if any((2 * b - i) in chosen_set for b in chosen):
            continue
        chosen.append(i)
        chosen_set.add(i)
    return chosen


def ternary_set(n):
    """Stanley's construction: integers in [n] whose base-3 expansion
    uses only digits 0 and 1 (progression-free)."""
    out = []
    for i in range(1, n + 1):
        m = i
        ok = True
        while m:
            if m % 3 == 2:
                ok = False
                break
            m //= 3
        if ok:
            out.append(i)
    return out


def random_greedy_sizes(n, trials=2000, seed=20261221):
    """Sizes of maximal progression-free subsets built by inserting
    positions in a uniformly random order (seeded Monte Carlo)."""
    rng = random.Random(seed)
    sizes = []
    for _ in range(trials):
        order = list(range(1, n + 1))
        rng.shuffle(order)
        chosen = set()
        for i in order:
            # i completes a progression with two chosen points iff it is
            # the midpoint of two, or extends a pair on either side.
            bad = False
            for a in chosen:
                if (2 * a - i) in chosen or (2 * i - a) in chosen:
                    bad = True
                    break
                if (a + i) % 2 == 0 and ((a + i) // 2) in chosen:
                    bad = True
                    break
            if not bad:
                chosen.add(i)
        sizes.append(len(chosen))
    return sizes

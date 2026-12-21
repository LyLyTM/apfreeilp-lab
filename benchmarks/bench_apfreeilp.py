"""Benchmark / results tables for apfreeilp-lab (15 tables).

Run:  python3 benchmarks/bench_apfreeilp.py
All numbers are exact (integers / Fractions) except Table 15, which is
seeded Monte Carlo and says so.
"""

import os
import sys
import time
from collections import Counter
from fractions import Fraction

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from apfreeilp_lab.core import (
    constraint_redundancy,
    feasible_total_distribution,
    forced_coordinates,
    greedy_ap_free,
    lemma2_survivors,
    lemma4_gap,
    lp_relaxation,
    max_with_fixed,
    proof_case_slack,
    random_greedy_sizes,
    reflection_orbits,
    solve_weighted,
    table_k,
    ternary_set,
)


def table1():
    print("== Table 1: Z(n), A_3(n), best nonbinary total, #optima (k=3) ==")
    rows = table_k(3, 32)
    for r in rows[2:]:
        print(f"n={r['n']:2d} Z={r['Z']:2d} A={r['A']:2d} NB={r['NB']:2d} "
              f"gap={r['Z'] - r['NB']} #opt={len(r['optima']):4d} "
              f"nodes={r['nodes']}")


def table2():
    print("\n== Table 2: nonbinary optima below the threshold ==")
    rows = table_k(3, 8)
    for r in rows[2:]:
        nb = [x for x in r["optima"] if any(v >= 2 for v in x)]
        print(f"n={r['n']} Z={r['Z']} A={r['A']} #opt={len(r['optima'])} "
              f"#nonbinary_opt={len(nb)} examples={nb[:3]}")


def table3():
    print("\n== Table 3: Lemma 2 survivors and max total with x_ell = 2 ==")
    for n in (9, 14, 20, 27):
        cells = []
        for ell in range(1, n + 1):
            q = len([j for j in lemma2_survivors(n, ell) if j != ell])
            value, _ = max_with_fixed(n, {ell: 2})
            cells.append(f"ell={ell}:q={q},max={value}")
        print(f"n={n} " + " ".join(cells))


def table4():
    print("\n== Table 4: slack of the proof's induction bound ==")
    for n in range(9, 33):
        info = proof_case_slack(n)
        print(f"n={n:2d} q_max={info['q_max']} proof_bound="
              f"{info['proof_bound']} A={info['A']} NB_exact="
              f"{info['NB_exact']} slack_vs_A={info['slack_vs_A']} "
              f"slack_vs_exact={info['slack_vs_exact']}")


def table5():
    print("\n== Table 5: Lemma 4, A_3(3q) vs 2 A_3(q) ==")
    for q in range(1, 11):
        a3q, twice, gap = lemma4_gap(q)
        print(f"q={q:2d} A_3(3q)={a3q:2d} 2A_3(q)={twice:2d} gap={gap}")


def table6():
    print("\n== Table 6: exact LP relaxation vs integer optimum (k=3) ==")
    rows = table_k(3, 32)
    for n in range(3, 33):
        value, x, _ = lp_relaxation(n)
        capped, _, _ = lp_relaxation(n, capped=True)
        a = rows[n - 1]["A"]
        print(f"n={n:2d} LP={value} capped={capped} A={a} "
              f"LP/A={Fraction(value, a)} x_range="
              f"[{min(x)},{max(x)}]")


def table7():
    print("\n== Table 7: LP dual certificates (support size, max weight) ==")
    for n in range(3, 33):
        value, _, dual = lp_relaxation(n)
        print(f"n={n:2d} LP={value} dual_support={len(dual):2d} "
              f"max_weight={max(w for _, w in dual)}")


def table8():
    print("\n== Table 8: k=4 analogue ==")
    for r in table_k(4, 28)[3:]:
        print(f"n={r['n']:2d} Z={r['Z']:2d} A={r['A']:2d} NB={r['NB']:2d} "
              f"#opt={len(r['optima']):4d} "
              f"#binary_opt={len(r['binary_optima']):4d}")


def table9():
    print("\n== Table 9: k=5 analogue ==")
    for r in table_k(5, 24)[4:]:
        print(f"n={r['n']:2d} Z={r['Z']:2d} A={r['A']:2d} NB={r['NB']:2d} "
              f"#opt={len(r['optima']):4d} "
              f"#binary_opt={len(r['binary_optima']):4d}")


def table10():
    print("\n== Table 10: LP relaxation for k=4,5 (plateau then (k-1)n/k) ==")
    for k, n_max in ((4, 24), (5, 24)):
        cells = []
        for n in range(k, n_max + 1):
            value, _, _ = lp_relaxation(n, k=k)
            capped, _, _ = lp_relaxation(n, k=k, capped=True)
            cells.append(f"n={n}:{value}/{capped}")
        print(f"k={k} " + " ".join(cells))


def table11():
    print("\n== Table 11: forced coordinates and reflection orbits ==")
    for n in range(9, 25):
        f = forced_coordinates(n)
        orbits, symmetric = reflection_orbits(n)
        print(f"n={n:2d} #opt={f['count']:4d} always_zero="
              f"{f['always_zero']} always_positive={f['always_positive']} "
              f"orbits={orbits} symmetric={symmetric}")


def table12():
    print("\n== Table 12: endpoint weights w_1 = w_n = t, others 1 ==")
    for n in (9, 12, 14):
        for t in (Fraction(1), Fraction(3, 2), Fraction(2),
                  Fraction(5, 2), Fraction(3), Fraction(4)):
            w = [Fraction(1)] * n
            w[0] = w[-1] = t
            value, sols = solve_weighted(n, w)
            binary, _ = solve_weighted(n, w, binary=True)
            nonbinary, _ = solve_weighted(n, w, nonbinary_only=True)
            print(f"n={n} t={t} value={value} binary={binary} "
                  f"nonbinary={nonbinary} #opt={len(sols)}")


def table13():
    print("\n== Table 13: reciprocal weights w_i = 1/i ==")
    for n in range(5, 19):
        w = [Fraction(1, i) for i in range(1, n + 1)]
        value, sols = solve_weighted(n, w)
        binary, _ = solve_weighted(n, w, binary=True)
        nonbinary, _ = solve_weighted(n, w, nonbinary_only=True)
        print(f"n={n:2d} value={value} ({float(value):.6f}) "
              f"binary={binary} nonbinary={nonbinary} opt={sols[0]}")


def table14():
    print("\n== Table 14: single-constraint redundancy ==")
    for n in (8, 9, 10, 12, 14):
        base, out = constraint_redundancy(n)
        essential = [t for t, v, e in out if e]
        print(f"n={n} Z={base} constraints={len(out)} "
              f"essential={len(essential)} "
              f"essential_diffs={dict(Counter(t[1] - t[0] for t in essential))} "
              f"values_after_removal={dict(Counter(v for _, v, _ in out))}")


def table15():
    print("\n== Table 15: feasible counts, constructions, random greedy ==")
    for n in range(3, 21):
        dist = feasible_total_distribution(n)
        print(f"n={n:2d} #feasible={sum(dist.values()):6d} "
              f"dist={dict(sorted(dist.items()))}")
    rows = table_k(3, 32)
    for n in range(9, 33):
        print(f"n={n:2d} A={rows[n - 1]['A']:2d} "
              f"greedy={len(greedy_ap_free(n)):2d} "
              f"ternary={len(ternary_set(n)):2d}")
    for n in (14, 20, 27, 32):
        sizes = random_greedy_sizes(n, trials=2000, seed=20261221)
        print(f"random greedy n={n}: mean={sum(sizes) / len(sizes):.3f} "
              f"min={min(sizes)} max={max(sizes)} "
              f"A={rows[n - 1]['A']} (Monte Carlo, seed 20261221)")


if __name__ == "__main__":
    start = time.time()
    for fn in (table1, table2, table3, table4, table5, table6, table7,
               table8, table9, table10, table11, table12, table13,
               table14, table15):
        fn()
    print(f"\nTotal time: {time.time() - start:.1f}s")

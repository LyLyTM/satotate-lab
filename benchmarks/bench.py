"""Ten exact tables for the vertical Sato-Tate census (stdlib only).

Run: python3 -m benchmarks.bench
"""

import math
from fractions import Fraction

from satotate.core import (
    ap, asymmetry_at, asymmetry_int, bin_counts, box_curves,
    complete_census, dedup_curves, family_dist, ks_distance,
    legendre_table, mean_t, moment, naive_curves, primes_upto, psi,
    singular_census, st_cdf, st_moment, total, twist,
)


def table1_moments():
    print("== 1. Complete residue census: moments vs Sato-Tate ==")
    print("p      n      E[t^2]    1/4       E[t^4]    1/8       E[t^6]    5/64      max|asym|")
    for p in [5, 7, 11, 13, 29, 53, 101]:
        d = complete_census(p)
        e2 = float(moment(d, 2) / (4 * p))
        e4 = float(moment(d, 4) / (16 * p * p))
        e6 = float(moment(d, 6) / (64 * p ** 3))
        asym = max(abs(v) for v in asymmetry_int(d).values())
        print(f"{p:<6} {total(d):<6} {e2:.6f}  0.250000  {e4:.6f}  0.125000  "
              f"{e6:.6f}  0.078125  {asym}")


def table2_bins():
    print("\n== 2. Bins of width 0.2 vs Sato-Tate (complete census) ==")
    edges = [Fraction(i, 5) - 1 for i in range(11)]
    st = [st_cdf(-1 + 0.2 * (i + 1)) - st_cdf(-1 + 0.2 * i) for i in range(10)]
    print("ST     ", " ".join(f"{v:.4f}" for v in st))
    for p in [13, 29, 53, 101, 211]:
        d = complete_census(p)
        counts = bin_counts(d, p, edges)
        n = total(d)
        print(f"p={p:<4} ", " ".join(f"{c / n:.4f}" for c in counts),
              f" KS={ks_distance(d, p):.4f} KS*sqrt(p)={ks_distance(d, p) * math.sqrt(p):.3f}")


def table3_zero_atom():
    print("\n== 3. The a_p = 0 atom (complete census) ==")
    print("p    #(a_p=0)  #(a_p=0)/(p-1)  P(a_p=0)  1/(pi sqrt p)  ratio")
    for p in primes_upto(113):
        if p < 5:
            continue
        d = complete_census(p)
        z = d.get(0, 0)
        prob = z / total(d)
        ref = 1.0 / (math.pi * math.sqrt(p))
        print(f"{p:<4} {z:<9} {z // (p - 1):<15} {prob:.5f}   {ref:.5f}        {prob / ref:.3f}")


def table4_box_bias():
    print("\n== 4. Height box: mean and tail asymmetry (p = 1 mod 4 only) ==")
    print("H    p    n      mean_t     A(0)      A(1/4)    A(1/2)")
    for H in [5, 10, 20, 50]:
        curves = box_curves(H)
        for p in [29, 37, 53, 101]:
            d = family_dist(curves, p)
            print(f"{H:<4} {p:<4} {total(d):<6} {mean_t(d, p):+.5f}  "
                  f"{float(asymmetry_at(d, p, 0)):+.5f}  "
                  f"{float(asymmetry_at(d, p, Fraction(1, 4))):+.5f}  "
                  f"{float(asymmetry_at(d, p, Fraction(1, 2))):+.5f}")


def table5_mod4():
    print("\n== 5. p = 3 mod 4: B-symmetric families cancel exactly ==")
    for H in [7, 10, 20]:
        curves = box_curves(H)
        bad = []
        checked = 0
        for p in primes_upto(200):
            if p < 5 or p % 4 != 3:
                continue
            checked += 1
            d = family_dist(curves, p)
            if moment(d, 1) != 0 or asymmetry_at(d, p, 0) != 0:
                bad.append(p)
        print(f"box H={H}: {checked} primes p=3 mod 4 <= 200, "
              f"nonzero mean/asymmetry: {bad}")
    # twist by d=-1 is (A,-B) and flips a_p exactly when chi(-1) = -1
    for p in [7, 11, 19, 29, 37]:
        chi = legendre_table(p)
        flips = all(
            ap(A, -B, p, chi) == chi[p - 1] * ap(A, B, p, chi)
            for A in range(p) for B in range(p)
            if (4 * A ** 3 + 27 * B * B) % p != 0
        )
        print(f"p={p}: chi(-1)={chi[p-1]:+d}, a_p(A,-B) = chi(-1) a_p(A,B) "
              f"on the whole census: {flips}")


def table6_shape():
    print("\n== 6. Asymmetry shape A(t)/A(0) vs Psi(t)/Psi(0) = (1-t^2)^(3/2) ==")
    for p, H in [(37, 10), (53, 10), (101, 10), (101, 20), (29, 10)]:
        d = family_dist(box_curves(H), p)
        a0 = asymmetry_at(d, p, 0)
        row = []
        for num in range(0, 9):
            u = Fraction(num, 8)
            ratio = float(asymmetry_at(d, p, u) / a0) if a0 else float("nan")
            row.append(f"{ratio:+.3f}")
        print(f"p={p} H={H} A(0)={float(a0):+.5f}  A(t)/A(0) t=0..1 step 1/8: "
              + " ".join(row))
    print("Psi shape                        : "
          + " ".join(f"{psi(i / 8) / psi(0):+.3f}" for i in range(9)))


def table7_orderings():
    print("\n== 7. Naive height vs box, with/without sixth-power-free dedup ==")
    for X in [1000, 10000, 100000]:
        curves = naive_curves(X)
        ded = dedup_curves(curves)
        print(f"naive X={X}: {len(curves)} pairs, {len(ded)} sixth-power-free")
        for p in [29, 37, 53, 101]:
            for name, cc in [("naive", curves), ("dedup", ded)]:
                d = family_dist(cc, p)
                print(f"  p={p:<4} {name:<6} n={total(d):<6} "
                      f"mean_t={mean_t(d, p):+.5f} A(0)={float(asymmetry_at(d, p, 0)):+.5f}")
    for H in [20, 50]:
        curves = box_curves(H)
        ded = dedup_curves(curves)
        for p in [37, 101]:
            for name, cc in [("box", curves), ("boxdedup", ded)]:
                d = family_dist(cc, p)
                print(f"box H={H} p={p} {name:<9} pairs={len(cc):<6} "
                      f"mean_t={mean_t(d, p):+.5f}")


def table8_cm_singular():
    print("\n== 8. CM lines A=0 / B=0 and singular parameters ==")
    for p in primes_upto(59):
        if p < 5:
            continue
        chi = legendre_table(p)
        a0 = [ap(0, B, p, chi) for B in range(1, p)]
        b0 = [ap(A, 0, p, chi) for A in range(1, p)]
        print(f"p={p:<3} p mod 12={p % 12:<3} A=0 all zero: {all(v == 0 for v in a0)!s:<5} "
              f"B=0 all zero: {all(v == 0 for v in b0)!s:<5} "
              f"|a_p| values A=0: {sorted(set(abs(v) for v in a0))} "
              f"B=0: {sorted(set(abs(v) for v in b0))}")
    for p in [29, 101]:
        s = singular_census(p)
        print(f"singular census p={p}: {dict(sorted(s.items()))} "
              f"(total {total(s)} = p)")


def table9_twist_orbits():
    print("\n== 9. Twist pairing inside the box: where the bias lives ==")
    # Pair each curve with its twist by a fixed nonsquare d.  In the
    # complete census both partners are present and cancel; in a box
    # the partner usually falls outside, leaving the asymmetry.
    for p, H in [(37, 10), (53, 10), (101, 20)]:
        chi = legendre_table(p)
        d_nonsq = next(d for d in range(2, p) if chi[d] == -1)
        curves = [(A, B) for A, B in box_curves(H)
                  if (4 * A ** 3 + 27 * B * B) % p != 0]
        inside = set(box_curves(H))
        paired = sum(1 for A, B in curves if twist(A, B, d_nonsq) in inside)
        d = family_dist(box_curves(H), p)
        print(f"p={p} H={H} nonsquare d={d_nonsq}: twist partner inside box "
              f"for {paired}/{len(curves)} curves "
              f"({paired / len(curves):.3f}), mean_t={mean_t(d, p):+.5f}")
    # a box whose side is a whole number of residue systems is exact
    for p in [29, 53, 101]:
        H = (p - 1) // 2
        d = family_dist(box_curves(H), p)
        print(f"p={p} H=(p-1)/2={H}: complete residues, mean={moment(d, 1)}, "
              f"A(0)={asymmetry_at(d, p, 0)}")


def table10_scaling():
    print("\n== 10. Bias scaling: fixed p, growing box; fixed box, growing p ==")
    for p in [37, 101]:
        row = []
        for H in [3, 5, 10, 20, 50, 100, 200]:
            d = family_dist(box_curves(H), p)
            row.append(f"H={H}:{mean_t(d, p):+.5f}")
        print(f"p={p} mean_t  " + "  ".join(row))
    for H in [10, 20, 50]:
        row = []
        for p in [13, 17, 29, 37, 53, 101, 149, 197, 293]:
            d = family_dist(box_curves(H), p)
            row.append(f"p={p}:{mean_t(d, p):+.5f}")
        print(f"H={H} mean_t  " + "  ".join(row))


if __name__ == "__main__":
    table1_moments()
    table2_bins()
    table3_zero_atom()
    table4_box_bias()
    table5_mod4()
    table6_shape()
    table7_orderings()
    table8_cm_singular()
    table9_twist_orbits()
    table10_scaling()

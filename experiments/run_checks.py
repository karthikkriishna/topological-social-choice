"""Check the steps of the topological proof of Arrow's theorem and write the results to results/.

    python experiments/run_checks.py          # about 10 seconds
"""

import itertools
from collections import Counter
from pathlib import Path

from topochoice.nerves import (
    compose,
    inclusion_D,
    inclusion_G,
    preference_complex,
    profile_complex,
    rule_map,
)
from topochoice.preferences import label, orders, pairs, sign
from topochoice.rules import describe_function, search

RES = Path(__file__).resolve().parents[1] / "results"
RES.mkdir(exist_ok=True)


def fmt(betti):
    """Drop trailing zeros: [1, 0, 1, 0, 0] -> '1, 0, 1'."""
    b = list(betti)
    while len(b) > 1 and b[-1] == 0:
        b.pop()
    return ", ".join(map(str, b))


def classify(rule, m, k):
    """Sort a well-defined IIA rule into one of the types the search turns up."""
    kinds = {pr: describe_function(F, k) for pr, F in rule.items()}
    names = set(kinds.values())
    if len(names) == 1:
        (n,) = names
        if n.startswith("dictator"):
            return "dictatorship"
        if n.startswith("reversed"):
            return "reversed dictatorship"
    if all(n.startswith("constant") for n in names):
        return "constant order"
    # one alternative pinned to the top (or bottom) whatever the votes
    for x in range(m):
        signs = []
        for pr in pairs(m):
            if x in pr:
                n = kinds[pr]
                if not n.startswith("constant"):
                    break
                s = 1 if n.endswith("+") else -1
                signs.append(s if pr[0] == x else -s)  # +1 means x beats the other one
        else:
            if all(s == 1 for s in signs) or all(s == -1 for s in signs):
                return "one alternative pinned top or bottom"
    return "other"


def main():
    lines = []

    # ---------------------------------------------------------------- homology
    hom = ["| complex | faces per dimension | Betti numbers | expected |", "|---|---|---|---|"]
    claims = {
        3: "≃ S¹ (Baryshnikov 1993)",
        4: "≃ S² (Baryshnikov 1993)",
        5: "≃ S³ (Baryshnikov 1993)",
    }
    for m in (3, 4, 5):
        C = preference_complex(m)
        hom.append(f"| N_P, {m} alternatives | {C.f_vector()} | {fmt(C.betti())} | {claims[m]} |")
    pclaims = {
        (3, 2): "H₁ = ℤ² (Baryshnikov 1993)",
        (3, 3): "H₁ = ℤ³, lower groups zero (Baryshnikov 1993)",
        (4, 2): "H₂ = ℤ², lower groups zero (Baryshnikov 1993)",
    }
    for m, k in ((3, 2), (3, 3), (4, 2)):
        C = profile_complex(m, k)
        hom.append(f"| N_(P^{k}), {m} alternatives, {k} voters | {C.f_vector()} | {fmt(C.betti())} | {pclaims[(m, k)]} |")
    (RES / "homology.md").write_text("\n".join(hom) + "\n")
    lines += ["## Homology", ""] + hom + [""]

    # ---------------------------------------------------------------- Arrow by exhaustive search
    arrow = ["| alternatives | voters | rules searched | Pareto imposed | rules that always give a valid ranking | what they are |",
             "|---|---|---|---|---|---|"]
    all32 = None
    for m, k, par in ((3, 2, False), (3, 2, True), (3, 3, True), (4, 2, True)):
        n, found = search(m, k, par)
        kinds = Counter(classify(r, m, k) for r in found)
        what = "; ".join(f"{v} × {name}" for name, v in sorted(kinds.items(), key=lambda kv: -kv[1]))
        arrow.append(f"| {m} | {k} | {n:,} | {'yes' if par else 'no'} | {len(found)} | {what} |")
        if (m, k, par) == (3, 2, False):
            all32 = found
    (RES / "arrow_search.md").write_text("\n".join(arrow) + "\n")
    lines += ["## Arrow's theorem by exhaustive search", ""] + arrow + [""]

    # majority rule with 3 voters: the Condorcet profile
    maj = {pr: {mu: (1 if sum(mu) > 0 else -1) for mu in itertools.product((1, -1), repeat=3)} for pr in pairs(3)}
    for prof in itertools.product(orders(3), repeat=3):
        out = {pr: maj[pr][tuple(sign(o, pr) for o in prof)] for pr in pairs(3)}
        if out[(0, 1)] == out[(1, 2)] == -out[(0, 2)]:
            cond = ", ".join(label(o) for o in prof)
            break
    lines += [f"Pairwise majority with 3 voters is IIA and Pareto but fails on the profile ({cond}).", ""]

    # ---------------------------------------------------------------- degrees
    NP3 = preference_complex(3)
    z3 = NP3.homology_generator(1)
    deg = ["| rule type (3 alternatives, 2 voters) | rules | deg f∘in_G1 | deg f∘in_G2 | deg f∘in_D | deg f∘in_D = sum? |",
           "|---|---|---|---|---|---|"]
    table = Counter()
    holds = True
    for x0 in orders(3):  # the base point should not matter
        for r in all32:
            f = rule_map(r)
            for vm in (compose(f, inclusion_G(0, x0, 2)), compose(f, inclusion_G(1, x0, 2)), compose(f, inclusion_D(2))):
                assert NP3.is_simplicial(vm)
            d1 = NP3.degree(compose(f, inclusion_G(0, x0, 2)), 1, generator=z3)
            d2 = NP3.degree(compose(f, inclusion_G(1, x0, 2)), 1, generator=z3)
            dD = NP3.degree(compose(f, inclusion_D(2)), 1, generator=z3)
            holds &= dD == d1 + d2
            if x0 == (0, 1, 2):
                table[(classify(r, 3, 2), d1, d2, dD)] += 1
    for (name, d1, d2, dD), v in sorted(table.items(), key=lambda kv: (kv[0][0], -kv[0][1])):
        deg.append(f"| {name} | {v} | {d1} | {d2} | {dD} | {'yes' if dD == d1 + d2 else 'NO'} |")
    deg.append("")
    deg.append(f"Base point x0 = 123 in the table; the identity deg(f∘in_D) = Σ deg(f∘in_Gi) was checked for all six base points: {'holds' if holds else 'FAILS'}.")
    deg.append("")
    rev = ["| alternatives m | homology of N_P | degree of 'reverse every preference' |", "|---|---|---|"]
    for m in (3, 4, 5):
        C = preference_complex(m)
        assert C.is_simplicial(lambda rel: (rel[1], rel[0]))
        d = C.degree(lambda rel: (rel[1], rel[0]), m - 2)
        rev.append(f"| {m} | H_{m - 2} = ℤ | {d:+d} |")
    deg += ["Degree of the map that reverses every preference (like the antipodal map of a sphere):", ""] + rev + [""]

    # partial-identity maps: what f∘in_Gi can be for a Pareto rule
    pid = ["| alternatives m | partial-identity maps | simplicial | degrees found |", "|---|---|---|---|"]
    for m in (3, 4, 5):
        C = preference_complex(m)
        x0 = tuple(range(m))
        prs = pairs(m)
        g = C.homology_generator(m - 2)
        n_simp, degs = 0, Counter()
        for S in itertools.product((False, True), repeat=len(prs)):
            pinned = {pr for pr, s in zip(prs, S) if s}

            def vmap(rel, pinned=pinned):
                a, b = rel
                pr = (min(a, b), max(a, b))
                if pr in pinned:  # output fixed at x0's ranking of this pair
                    return pr if sign(x0, pr) == 1 else (pr[1], pr[0])
                return rel

            if not C.is_simplicial(vmap):
                continue
            d = C.degree(vmap, m - 2, generator=g)
            n_simp += 1
            degs[d] += 1
        pid.append(f"| {m} | {2 ** len(prs)} | {n_simp} | " + ", ".join(f"degree {d}: {c}" for d, c in sorted(degs.items())) + " |")
    deg += [
        "Under Pareto, f∘in_Gi either follows voter i on a pair or is pinned to x0's ranking of it. All such maps:",
        "",
    ] + pid
    (RES / "degrees.md").write_text("\n".join(deg) + "\n")
    lines += ["## Degrees", ""] + deg

    (RES / "all_results.md").write_text("# Results\n\n" + "\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()

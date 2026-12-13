"""Aggregation rules that satisfy independence of irrelevant alternatives (IIA).

Under IIA the social ranking of a and b depends only on how each voter ranks a
and b. So an IIA rule is nothing more than one function per pair,

    F_ab : {+1, -1}^k -> {+1, -1},

applied pair by pair. With m alternatives there are m(m-1)/2 pairs and 2^(2^k)
functions per pair, so for 3 alternatives and 2 voters only 16^3 = 4096 rules.
A rule is *well defined* if for every profile the pairwise outputs fit
together into a strict order (no Condorcet cycle). We search all of them.
"""

from __future__ import annotations

import itertools

import numpy as np

from .preferences import orders, pairs, sign


def sign_vectors(k: int):
    return list(itertools.product((1, -1), repeat=k))


def pair_functions(k: int, pareto: bool):
    """All functions {+1,-1}^k -> {+1,-1} as dicts; with pareto=True only those with F(+..+)=+ and F(-..-)=-."""
    svs = sign_vectors(k)
    out = []
    for vals in itertools.product((1, -1), repeat=len(svs)):
        F = dict(zip(svs, vals))
        if pareto and (F[(1,) * k] != 1 or F[(-1,) * k] != -1):
            continue
        out.append(F)
    return out


def describe_function(F, k: int) -> str:
    """Name a pairwise function: 'dictator v', 'reversed v', 'constant +', or 'other'."""
    svs = list(F)
    if all(F[s] == 1 for s in svs):
        return "constant +"
    if all(F[s] == -1 for s in svs):
        return "constant -"
    for v in range(k):
        if all(F[s] == s[v] for s in svs):
            return f"dictator {v + 1}"
        if all(F[s] == -s[v] for s in svs):
            return f"reversed {v + 1}"
    if k % 2 == 1 and all(F[s] == (1 if sum(s) > 0 else -1) for s in svs):
        return "majority"
    return "other"


def describe_rule(rule, k: int) -> str:
    names = {describe_function(F, k) for F in rule.values()}
    if len(names) == 1:
        (n,) = names
        if n.startswith("dictator"):
            return f"dictatorship of voter {n.split()[1]}"
        if n.startswith("reversed"):
            return f"reversed dictatorship of voter {n.split()[1]}"
        if n == "majority":
            return "pairwise majority"
    if all(n.startswith("constant") for n in names):
        return "constant (ignores the voters)"
    return "mixed: " + ", ".join(sorted(names))


def search(m: int, k: int, pareto: bool):
    """Return (number of rules examined, list of well-defined rules).

    Backtracking over pairs: a partial rule is dropped as soon as some profile
    produces a cycle on a triple whose three pairs are already assigned.
    """
    prs = pairs(m)
    profiles = list(itertools.product(orders(m), repeat=k))
    svs = sign_vectors(k)
    sv_index = {s: i for i, s in enumerate(svs)}
    # mu_index[profile, pair] = which sign vector the profile shows on that pair
    mu_index = np.array([[sv_index[tuple(sign(o, pr) for o in prof)] for pr in prs] for prof in profiles])
    funcs = pair_functions(k, pareto)
    tables = np.array([[F[s] for s in svs] for F in funcs])  # (n_funcs, 2^k)
    outputs = [tables[:, mu_index[:, j]] for j in range(len(prs))]  # per pair: (n_funcs, n_profiles)
    pidx = {pr: j for j, pr in enumerate(prs)}
    triples_done_at = {j: [] for j in range(len(prs))}
    for a, b, c in itertools.combinations(range(m), 3):
        js = (pidx[(a, b)], pidx[(b, c)], pidx[(a, c)])
        triples_done_at[max(js)].append(js)

    found = []

    def extend(j, chosen):
        if j == len(prs):
            found.append({prs[t]: funcs[c] for t, c in enumerate(chosen)})
            return
        for c in range(len(funcs)):
            trial = chosen + [c]
            ok = True
            for jab, jbc, jac in triples_done_at[j]:
                sab, sbc, sac = outputs[jab][trial[jab]], outputs[jbc][trial[jbc]], outputs[jac][trial[jac]]
                if np.any((sab == sbc) & (sbc == -sac)):
                    ok = False
                    break
            if ok:
                extend(j + 1, trial)

    extend(0, [])
    return len(funcs) ** len(prs), found


def apply(rule, profile, m: int):
    """Social ranking signs for one profile."""
    return {pr: rule[pr][tuple(sign(o, pr) for o in profile)] for pr in pairs(m)}

"""The two simplicial complexes in Baryshnikov's topological proof of Arrow's theorem.

Preference complex N_P (the nerve of the sets U_ab below)
    One vertex for each ordered pair (a, b), standing for the set
    U_ab = {orders with a preferred to b}. A set of vertices spans a simplex when
    the corresponding sets intersect, i.e. when some single order contains all
    those pairwise relations. So the facets are the relation sets of the m! orders.
    Equivalently: faces are the acyclic directed graphs on the m alternatives.

Profile complex N_{P^k}
    k voters. One vertex for each unordered pair {a, b} together with a sign
    vector mu in {+1, -1}^k recording how each voter ranks a against b. Facets
    come from the (m!)^k profiles.
"""

from __future__ import annotations

import itertools

from .homology import SimplicialComplex
from .preferences import orders, pairs, relations, sign


def preference_complex(m: int) -> SimplicialComplex:
    return SimplicialComplex([relations(o) for o in orders(m)], name=f"N_P, m={m}")


def profile_vertex_set(profile, m):
    """Vertices of N_{P^k} used by one profile (a tuple of k orders)."""
    return {(pr, tuple(sign(o, pr) for o in profile)) for pr in pairs(m)}


def profile_complex(m: int, k: int) -> SimplicialComplex:
    facets = [profile_vertex_set(prof, m) for prof in itertools.product(orders(m), repeat=k)]
    return SimplicialComplex(facets, name=f"N_P^{k}, m={m}")


# ---------------------------------------------------------------- the maps used in the Arrow argument
# A vertex of N_P is an ordered pair (a, b): "a preferred to b".


def _as_pair_and_sign(rel):
    a, b = rel
    return ((a, b), 1) if a < b else ((b, a), -1)


def _from_pair_and_sign(pr, s):
    a, b = pr
    return (a, b) if s == 1 else (b, a)


def inclusion_G(i: int, x0, k: int):
    """in_{G_i}: voter i varies, every other voter is fixed at the order x0."""

    def vmap(rel):
        pr, s = _as_pair_and_sign(rel)
        x0s = sign(x0, pr)
        return (pr, tuple(s if v == i else x0s for v in range(k)))

    return vmap


def inclusion_D(k: int):
    """in_D: all k voters hold the same order (the diagonal)."""

    def vmap(rel):
        pr, s = _as_pair_and_sign(rel)
        return (pr, (s,) * k)

    return vmap


def rule_map(rule):
    """The simplicial map N_{P^k} -> N_P of an IIA rule.

    IIA is exactly what makes this well defined: society's view of a pair is a
    function of the voters' views of that pair, i.e. of the vertex alone.

    ``rule`` maps each unordered pair to a dict {sign vector: output sign}.
    """

    def vmap(vertex):
        pr, mu = vertex
        return _from_pair_and_sign(pr, rule[pr][mu])

    return vmap


def compose(f, g):
    return lambda v: f(g(v))

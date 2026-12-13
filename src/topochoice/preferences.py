"""Strict preference orders on m alternatives, labelled 0, ..., m-1.

An order is a tuple listing the alternatives from best to worst, so (0, 2, 1)
means 0 > 2 > 1. Printed labels count from 1: "132".
"""

from __future__ import annotations

import itertools


def orders(m: int) -> list[tuple[int, ...]]:
    """All m! strict orders on m alternatives."""
    return list(itertools.permutations(range(m)))


def pairs(m: int) -> list[tuple[int, int]]:
    """Unordered pairs {a, b}, written with a < b."""
    return list(itertools.combinations(range(m), 2))


def relations(order) -> frozenset[tuple[int, int]]:
    """The ordered pairs (a, b) with a preferred to b. A vertex of the nerve N_P is one such pair."""
    return frozenset((order[i], order[j]) for i in range(len(order)) for j in range(i + 1, len(order)))


def sign(order, pair) -> int:
    """+1 if the order puts the lower-numbered alternative of the pair first, else -1."""
    a, b = pair
    return 1 if order.index(a) < order.index(b) else -1


def label(order) -> str:
    """Paper-style label: (0, 2, 1) -> '132'."""
    return "".join(str(x + 1) for x in order)


def pair_label(rel) -> str:
    """Paper-style vertex label: (0, 1) -> '12', meaning 1 is preferred to 2."""
    return f"{rel[0] + 1}{rel[1] + 1}"


def is_transitive(signs: dict[tuple[int, int], int], m: int) -> bool:
    """Is a complete set of pairwise signs a strict order?

    A tournament is transitive exactly when it has no directed 3-cycle, so it is
    enough to check triples a < b < c: the cycles are a>b, b>c, c>a and its reverse,
    i.e. s(a,b) = s(b,c) = -s(a,c).
    """
    for a, b, c in itertools.combinations(range(m), 3):
        if signs[(a, b)] == signs[(b, c)] == -signs[(a, c)]:
            return False
    return True


def order_from_signs(signs: dict[tuple[int, int], int], m: int) -> tuple[int, ...]:
    """Recover the order from a transitive set of pairwise signs (best first)."""
    wins = {x: 0 for x in range(m)}
    for (a, b), s in signs.items():
        wins[a if s == 1 else b] += 1
    return tuple(sorted(range(m), key=lambda x: -wins[x]))

import itertools

import pytest

from topochoice.homology import SimplicialComplex
from topochoice.nerves import (
    compose,
    inclusion_D,
    inclusion_G,
    preference_complex,
    profile_complex,
    rule_map,
)
from topochoice.preferences import is_transitive, orders, pairs, relations, sign
from topochoice.rules import apply, describe_rule, search

# ---------------------------------------------------------------- the homology code on known spaces


def test_hollow_triangle_is_a_circle():
    assert SimplicialComplex([(1, 2), (2, 3), (1, 3)]).betti() == [1, 1]


def test_filled_triangle_is_contractible():
    assert SimplicialComplex([(1, 2, 3)]).betti() == [1, 0, 0]


def test_boundary_of_tetrahedron_is_a_sphere():
    faces = list(itertools.combinations(range(4), 3))
    assert SimplicialComplex(faces).betti() == [1, 0, 1]


def test_two_points():
    assert SimplicialComplex([(1,), (2,)]).betti() == [2]


# ---------------------------------------------------------------- the complexes in the proof


def test_preference_complex_for_three_alternatives_is_a_circle():
    C = preference_complex(3)
    assert C.f_vector() == [6, 12, 6]  # an octahedron with two opposite faces removed
    assert C.betti() == [1, 1, 0]  # a circle


def test_preference_complex_for_four_alternatives_is_a_sphere():
    assert preference_complex(4).betti()[:3] == [1, 0, 1]


def test_faces_are_acyclic_digraphs():
    # number of labelled acyclic digraphs on 4 vertices is 543, including the empty one
    assert sum(preference_complex(4).f_vector()) == 542


def test_two_voter_profile_complex():
    assert profile_complex(3, 2).betti()[1] == 2  # H_1 = Z^2: one generator per voter


# ---------------------------------------------------------------- rules


def test_relations_and_signs():
    o = (2, 0, 1)  # 3 > 1 > 2
    assert relations(o) == {(2, 0), (2, 1), (0, 1)}
    assert sign(o, (0, 1)) == 1 and sign(o, (0, 2)) == -1


def test_condorcet_cycle_is_not_transitive():
    assert not is_transitive({(0, 1): 1, (1, 2): 1, (0, 2): -1}, 3)
    assert is_transitive({(0, 1): 1, (1, 2): 1, (0, 2): 1}, 3)


def test_arrow_three_alternatives_two_voters():
    n, found = search(3, 2, pareto=True)
    assert n == 64
    assert sorted(describe_rule(r, 2) for r in found) == ["dictatorship of voter 1", "dictatorship of voter 2"]


def test_all_iia_rules_three_alternatives_two_voters():
    n, found = search(3, 2, pareto=False)
    assert (n, len(found)) == (4096, 94)
    for r in found:  # every rule found really does always give a strict order
        for prof in itertools.product(orders(3), repeat=2):
            assert is_transitive(apply(r, prof, 3), 3)


def test_majority_rule_has_a_condorcet_profile():
    maj = {pr: {mu: (1 if sum(mu) > 0 else -1) for mu in itertools.product((1, -1), repeat=3)} for pr in pairs(3)}
    prof = ((0, 1, 2), (1, 2, 0), (2, 0, 1))  # 123, 231, 312
    assert not is_transitive(apply(maj, prof, 3), 3)


# ---------------------------------------------------------------- degrees


@pytest.mark.parametrize("m,expected", [(3, 1), (4, -1)])
def test_degree_of_reversal(m, expected):
    C = preference_complex(m)
    rev = lambda rel: (rel[1], rel[0])  # noqa: E731
    assert C.is_simplicial(rev)
    assert C.degree(rev, m - 2) == expected


def test_identity_has_degree_one():
    C = preference_complex(4)
    assert C.degree(lambda r: r, 2) == 1


def test_non_simplicial_map_is_detected():
    # pin the pair {1,2} to 1 > 2 and leave the rest alone: the order 2>3>1 becomes the cycle 1>2>3>1
    C = preference_complex(3)
    pin = lambda rel: (0, 1) if set(rel) == {0, 1} else rel  # noqa: E731
    assert not C.is_simplicial(pin)


def test_degree_sum_for_dictatorship():
    C = preference_complex(3)
    _, found = search(3, 2, pareto=True)
    x0 = (0, 1, 2)
    for r in found:
        f = rule_map(r)
        d = [C.degree(compose(f, inclusion_G(i, x0, 2)), 1) for i in range(2)]
        assert sorted(d) == [0, 1]
        assert C.degree(compose(f, inclusion_D(2)), 1) == sum(d) == 1

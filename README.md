# Arrow's theorem, topologically, checked by computer

[![tests](https://github.com/karthikkriishna/topological-social-choice/actions/workflows/tests.yml/badge.svg)](https://github.com/karthikkriishna/topological-social-choice/actions/workflows/tests.yml)

Arrow's impossibility theorem says no voting rule can turn individual rankings into a social ranking while being
fair in three mild senses. Baryshnikov (1993) gave a topological proof. Turn the set of all rankings into a
space: it has a hole in it, and the hole is the Condorcet cycle. A fair rule would induce a map on that hole that
cannot exist unless one voter is a dictator. Chichilnisky had earlier used the same idea for preferences that
vary continuously.

Almost every step of Baryshnikov's proof is a statement about finite objects (simplicial complexes, their
homology, maps between them), so it can be computed. This repo builds the complexes, computes their homology and
the degrees of the maps in the proof, and checks each step by computer. It also checks Arrow's theorem directly,
by searching every rule in the small cases.

![the preference complex for 3 alternatives](figures/preference_complex.png)

## What I found

1. **The spaces have the right shape.** The space of rankings is a circle for 3 alternatives, a 2-sphere for 4
   and a 3-sphere for 5. The space of profiles has Betti number k in dimension m−2, one per voter, in every case computed, matching Baryshnikov's H_{m−2} = ℤᵏ.
2. **Arrow's theorem holds in every case small enough to search completely.** For 3 alternatives and 2 voters
   there are 4,096 rules satisfying independence of irrelevant alternatives (IIA). 94 of them always produce a
   valid ranking, and adding the Pareto condition leaves only the 2 dictatorships. The same holds for 3 voters
   (262,144 rules) and for 4 alternatives.
3. **The key step of the proof holds for all 94 rules.** The degree on the diagonal equals the sum of the degrees
   for each voter.
4. **Pareto is needed twice.** Degree alone can't tell a dictator from a voter society always contradicts: for 3
   alternatives both have degree 1. Reversing every preference has degree +1, −1 and +1 for 3, 4 and 5
   alternatives. What the proof needs is that, under Pareto, the identity is the only possible map with degree 1.
   I checked this for 3, 4 and 5 alternatives.
5. **The 94 rules have a simple classification:** 2 dictatorships, 2 reversed dictatorships, 6 constant rankings,
   and 84 rules that pin one alternative to the top or bottom and let any function decide the other two.

## Background

Each voter ranks a set of alternatives, and a rule combines the rankings into a social ranking. Arrow asked
for three properties:

- **Pareto:** if everyone prefers *a* to *b*, so does society;
- **IIA:** how society ranks *a* against *b* depends only on how each voter ranks *a* against *b*;
- **non-dictatorship:** no single voter always gets their way.

With three or more alternatives, no rule has all three. Pairwise majority is the usual counterexample to
"just vote on each pair": with three voters ranking 1>2>3, 2>3>1 and 3>1>2, the majority prefers 1 to 2,
2 to 3 and 3 to 1, a **Condorcet cycle**, which is not a ranking at all.

## The preference complex

Baryshnikov turns the set of rankings into a space. Take one vertex for each statement "*a* is preferred to *b*",
and fill in a simplex whenever a set of such statements can all hold in one ranking. (This is the nerve of the
sets U_ab = {rankings with *a* above *b*}.) For 3 alternatives this gives 6 vertices, 12 edges and 6 triangles,
one triangle per ranking. That is an octahedron with two opposite faces missing, which is an annulus (figure
above). The missing faces are the two Condorcet cycles. They are the two boundary circles of the annulus, and they
are the hole.

A set of pairwise statements fits in one ranking exactly when, drawn as arrows, it has no directed cycle, so the
faces of this complex are the acyclic directed graphs on the alternatives. Björner and Welker (1999) showed that
complex is homotopy equivalent to an (m−2)-sphere for m alternatives, which is Baryshnikov's statement too.

| complex | faces per dimension | Betti numbers | expected |
|---|---|---|---|
| N_P, 3 alternatives | 6, 12, 6 | 1, 1 | ≃ S¹ |
| N_P, 4 alternatives | 12, 60, 152, 186, 108, 24 | 1, 0, 1 | ≃ S² |
| N_P, 5 alternatives | 20, 180, 940, …, 120 | 1, 0, 0, 1 | ≃ S³ |
| profiles, 3 alternatives, 2 voters | 12, 48, 36 | 1, **2**, 1 | H₁ = ℤ² |
| profiles, 3 alternatives, 3 voters | 24, 192, 216 | 1, **3**, 50 | H₁ = ℤ³ |
| profiles, 4 alternatives, 2 voters | 24, 240, 1168, 2316, 1944, 576 | 1, 0, **2**, 0, 1 | H₂ = ℤ² |

Homology is computed with coefficients mod a large prime ([`homology.py`](src/topochoice/homology.py), about 200
lines). The profile complex is built the same way, with one ranking per voter. It also has homology above
dimension m−2 (the 1 and 50 at the end of its rows), which the proof doesn't use.

## Arrow's theorem by exhaustive search

Under IIA, a rule is just one function per pair of alternatives, from the voters' views on that pair to
society's. For 3 alternatives and 2 voters that is 16 functions per pair and 16³ = 4,096 rules, few enough to
try them all and keep those that never produce a Condorcet cycle.

| alternatives | voters | rules searched | Pareto imposed | always give a valid ranking | what they are |
|---|---|---|---|---|---|
| 3 | 2 | 4,096 | no | 94 | 84 × one alternative pinned top or bottom; 6 × constant ranking; 2 × dictatorship; 2 × reversed dictatorship |
| 3 | 2 | 64 | yes | 2 | 2 × dictatorship |
| 3 | 3 | 262,144 | yes | 3 | 3 × dictatorship |
| 4 | 2 | 4,096 | yes | 2 | 2 × dictatorship |

A rule that pins one alternative to the top (or bottom) whatever anyone says can decide the remaining pair however
it likes, since one pair on its own can never form a cycle. Tang and Lin (2009) proved the 3-alternative, 2-voter
case with a SAT solver and then extended it to the general theorem by induction. The search here is the
brute-force version of their base case.

## The degree argument

Baryshnikov's proof works like this. IIA makes the rule f a simplicial map from the profile complex to the
preference complex: society's view of a pair depends only on the vertex. Restrict it two ways:

- to one voter at a time, with everyone else fixed at some ranking x₀ (call this f∘in_Gᵢ);
- to the diagonal, where all voters agree (f∘in_D).

Each restriction is a map from the preference complex to itself, so it has a degree. Then:

- Pareto makes the diagonal map the identity, so it has degree 1;
- the degrees add up: deg(f∘in_D) = Σᵢ deg(f∘in_Gᵢ);
- each deg(f∘in_Gᵢ) is 0 or 1.

So exactly one voter has degree 1, and that voter is the dictator. I computed these degrees for all 94 valid
rules:

| rule type (3 alternatives, 2 voters) | rules | deg f∘in_G1 | deg f∘in_G2 | deg f∘in_D |
|---|---|---|---|---|
| dictatorship | 2 | 1, 0 | 0, 1 | 1 |
| reversed dictatorship | 2 | 1, 0 | 0, 1 | 1 |
| constant ranking | 6 | 0 | 0 | 0 |
| one alternative pinned | 84 | 0 | 0 | 0 |

The sum identity holds for every rule and every choice of x₀.

### Why Pareto is needed twice

The reversed dictatorships have degree 1 too, so degree alone can't tell a dictator from a voter that society
always contradicts. Reversing every preference behaves like the antipodal map of a sphere, whose degree depends on
the dimension:

| alternatives | degree of "reverse every preference" |
|---|---|
| 3 | +1 |
| 4 | −1 |
| 5 | +1 |

The third step of the proof holds because of Pareto. Under Pareto, f∘in_Gᵢ can only follow voter i on a pair or
be pinned to x₀'s ranking of it; it never reverses anything. Among all such "partial identity" maps that are
simplicial (4, 8 and 16 of them for 3, 4 and 5 alternatives), the identity is the only one with degree 1, and the
rest have degree 0. Full tables: [`results/degrees.md`](results/degrees.md).

## The continuous case

Chichilnisky studies linear preferences on ℝⁿ, so a preference is a direction: a point on the sphere Sⁿ⁻¹. Her
1980 result says no rule for two voters can be continuous, anonymous (swapping the voters changes nothing) and
unanimous (if they agree, society agrees). The same degree argument proves it. Unanimity gives degree 1 on the
diagonal, anonymity forces both voters to have the same degree d, and 2d = 1 has no integer solution.

The obvious rule is to average the two directions. It is anonymous and unanimous, and it breaks exactly where
the voters point in opposite directions:

![averaging rule](figures/averaging_rule.png)

Chichilnisky (1982) proved a sharper version: with Pareto and a "weak positive association" condition in place of
anonymity, any continuous rule is homotopic to a dictatorship.

## Next steps

The search stops at 3 voters because the number of rules grows doubly exponentially in the number of voters.
Next, I'd like to push it further with a SAT solver, as Tang and Lin did. I'd also like to work out the homotopy
type of the profile complexes, whose extra homology (the 50 above) the proof never uses.

## Running it

```bash
pip install -e ".[dev]"
pytest                            # 18 tests, under a second
python experiments/run_checks.py  # every table above, written to results/ (a few seconds)
python experiments/figures.py     # the figures
```

```
src/topochoice/
  preferences.py   rankings and pairwise relations
  homology.py      simplicial complexes, Betti numbers, degrees of simplicial maps
  nerves.py        the complexes N_P and N_(P^k), and the maps in_Gi, in_D, f
  rules.py         IIA rules and the exhaustive search
experiments/       run_checks.py (all tables), figures.py
results/           the tables, as generated
```

## References

- K. J. Arrow (1951). *Social Choice and Individual Values*. Wiley.
- Y. M. Baryshnikov (1993). Unifying impossibility theorems: a topological approach. *Advances in Applied Mathematics* 14, 404–415.
- A. Björner, V. Welker (1999). Complexes of directed graphs. *SIAM Journal on Discrete Mathematics* 12(4), 413–424.
- W. H. Chia (2015). *The Topological Approach to Social Choice*. University of Chicago Mathematics REU. (An expository account of both proofs.)
- G. Chichilnisky (1980). Social choice and the topology of spaces of preferences. *Advances in Mathematics* 37(2), 165–176.
- G. Chichilnisky (1982). The topological equivalence of the Pareto condition and the existence of a dictator. *Journal of Mathematical Economics* 9, 223–233.
- P. Tang, F. Lin (2009). Computer-aided proofs of Arrow's and other impossibility theorems. *Artificial Intelligence* 173, 1041–1053.

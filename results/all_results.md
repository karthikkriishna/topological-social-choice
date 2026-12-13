# Results

## Homology

| complex | faces per dimension | Betti numbers | expected |
|---|---|---|---|
| N_P, 3 alternatives | [6, 12, 6] | 1, 1 | ≃ S¹ (Baryshnikov 1993) |
| N_P, 4 alternatives | [12, 60, 152, 186, 108, 24] | 1, 0, 1 | ≃ S² (Baryshnikov 1993) |
| N_P, 5 alternatives | [20, 180, 940, 3050, 6180, 7960, 6540, 3330, 960, 120] | 1, 0, 0, 1 | ≃ S³ (Baryshnikov 1993) |
| N_(P^2), 3 alternatives, 2 voters | [12, 48, 36] | 1, 2, 1 | H₁ = ℤ² (Baryshnikov 1993) |
| N_(P^3), 3 alternatives, 3 voters | [24, 192, 216] | 1, 3, 50 | H₁ = ℤ³, lower groups zero (Baryshnikov 1993) |
| N_(P^2), 4 alternatives, 2 voters | [24, 240, 1168, 2316, 1944, 576] | 1, 0, 2, 0, 1 | H₂ = ℤ², lower groups zero (Baryshnikov 1993) |

## Arrow's theorem by exhaustive search

| alternatives | voters | rules searched | Pareto imposed | rules that always give a valid ranking | what they are |
|---|---|---|---|---|---|
| 3 | 2 | 4,096 | no | 94 | 84 × one alternative pinned top or bottom; 6 × constant order; 2 × dictatorship; 2 × reversed dictatorship |
| 3 | 2 | 64 | yes | 2 | 2 × dictatorship |
| 3 | 3 | 262,144 | yes | 3 | 3 × dictatorship |
| 4 | 2 | 4,096 | yes | 2 | 2 × dictatorship |

Pairwise majority with 3 voters is IIA and Pareto but fails on the profile (123, 231, 312).

## Degrees

| rule type (3 alternatives, 2 voters) | rules | deg f∘in_G1 | deg f∘in_G2 | deg f∘in_D | deg f∘in_D = sum? |
|---|---|---|---|---|---|
| constant order | 6 | 0 | 0 | 0 | yes |
| dictatorship | 1 | 1 | 0 | 1 | yes |
| dictatorship | 1 | 0 | 1 | 1 | yes |
| one alternative pinned top or bottom | 84 | 0 | 0 | 0 | yes |
| reversed dictatorship | 1 | 1 | 0 | 1 | yes |
| reversed dictatorship | 1 | 0 | 1 | 1 | yes |

Base point x0 = 123 in the table; the identity deg(f∘in_D) = Σ deg(f∘in_Gi) was checked for all six base points: holds.

Degree of the map that reverses every preference (like the antipodal map of a sphere):

| alternatives m | homology of N_P | degree of 'reverse every preference' |
|---|---|---|
| 3 | H_1 = ℤ | +1 |
| 4 | H_2 = ℤ | -1 |
| 5 | H_3 = ℤ | +1 |

Under Pareto, f∘in_Gi either follows voter i on a pair or is pinned to x0's ranking of it. All such maps:

| alternatives m | partial-identity maps | simplicial | degrees found |
|---|---|---|---|
| 3 | 8 | 4 | degree 0: 3, degree 1: 1 |
| 4 | 64 | 8 | degree 0: 7, degree 1: 1 |
| 5 | 1024 | 16 | degree 0: 15, degree 1: 1 |

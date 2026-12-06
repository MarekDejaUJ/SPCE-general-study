# Registered simulation of synthetic permutation tests as a general method: protocol v1.2

Labels of the theory: L1, design route (a randomized design makes the plus-one p-value exact); L2, model route (exact when the residual vector is invariant in distribution under the design group and independent of the assignment); L3, an asymptotic version of the model route; P1, the bias of the matched comparison (pre-period fit error and the part of the post-period mean that the pre-period path leaves undetermined, so units outside the convex hull of the others remain biased); P2, the differenced residual has mean zero in the two-way model without factors and with independent shocks; P3, exactness under selection on variables the comparison does not read; T1 and T2, asymptotic level of the matched and differenced comparisons under P1 and P2.

Frozen 6 December 2026, before any production replication, together with the checksums of the harness,
the package commit and the package environment.

Protocol v1.1 (token f5abf181dfb96162) is complete and is reported exactly as registered, with its
deviations (`DEVIATIONS.md`). Protocol v1.2 adds two comparisons whose weights are fitted on
centred outcomes. The two comparisons were chosen after Block A of v1.1 showed both registered
comparisons biased under selection on a stable level with heterogeneous trends, and after unregistered
diagnostics on the development stream (11 to 16
cells, 30 to 100 replications each; listed in `DEVIATIONS.md`). Every v1.2 result comes from the production replications
registered here.

## 1. Aims

1. Measure the level, power, bias and coverage of the two new comparisons and of their combined rules
   in the cells of v1.1, beside the matched comparison, the registered differenced comparison of v1.1
   and difference in differences with randomization inference (DiD-RI).
2. Read Block A against the classification of section 3, which extends the v1.1 classification with
   proposition P3 (section 3.1).
3. Select, by the criterion fixed in section 9, the rule recommended for observational studies.

No direction of any result is assumed. Every measure carries its Monte Carlo standard error (MCSE).

## 2. Procedure under study

SyntheticPermutationTests.jl development version 0.3.0 (branch `general`, commit
129db82def798093060cab670d8bde4a487a1516), Julia 1.12.6, BLAS single-threaded. Settings as in v1.1:
T_pre of the cell, four post-intervention periods, B = 999 reference label vectors shared by all
comparisons, alpha = 0.05, lead years 3, one relabelling stratum (block designs: the blocks; cluster
designs: cluster means and cluster relabelling), all units analysed, pre-intervention check on, solver
iteration limit 20,000, KKT tolerance 1e-8, cap of the calibrated combined rules 0.10; new setting
`demean = true`.

Comparisons:
- matched comparison: weights fitted on outcomes of years 1..T_pre; residual on the post-period
  outcomes (unchanged from v1.1);
- differenced comparison: weights fitted on outcomes of years 1..T_pre-3 centred by each unit's mean
  over those years; penalty chosen by a one-period-ahead holdout at T_pre-1 after a fit on years
  1..T_pre-2 centred over those years; residual on Y_t minus the unit's mean over the last three
  pre-years (lead baseline);
- early-baseline comparison: the same weights; residual on Y_t minus the unit's mean over years
  1..T_pre-3 (fit-window baseline). Neither the weights, the penalty nor the baseline read year T_pre.

Decision rules, each a test of no effect at level 0.05:
- matched, differenced, early-baseline: p-value at most 0.05;
- combined rule: matched and differenced p-values at most 0.05; combined early rule: matched and
  early-baseline p-values at most 0.05 (guarantee of both: level at most 0.05 when either of its two
  comparisons is valid);
- calibrated combined rule and calibrated combined early rule, as in v1.1 for the respective pair;
- reference: DiD-RI as in v1.1.

The registered differenced comparison of v1.1 (weights on outcomes without centring) is reported from
the v1.1 production files for the same panels (section 7).

A replication in which a weight problem misses its certificate counts as not evaluable and as
non-rejection; rates among evaluable replications are reported beside.

## 3. Data-generating mechanisms

As in v1.1, section 3 (model, families, assignments, effects), unchanged.

### 3.1 Proposition P3 (selection on variables the comparison does not read)

Let D^k be the data that comparison k reads under the sharp null: the outcomes entering its weights,
its penalty and its residuals. If the assignment is a top-n1 rule on scores S_i = s(V_i) + noise_i with
(V_i, noise_i) independent and identically distributed across units and independent of D^k, then given
D^k the treated set is uniform over the sets of n1 units, and the plus-one p-value of comparison k is
exact (L1 applied conditionally on D^k). In the Gaussian model of Block A (rho = 0):
- level selection (V_i = a_i): centring removes a_i from every quantity the differenced and the
  early-baseline comparisons read, so both are exact;
- shock_in (V_i = u_i,T_pre): the early-baseline comparison never reads year T_pre and, with rho = 0,
  u_i,T_pre is independent of every other year, so the early-baseline comparison is exact;
- level_shock (V_i = a_i + u_i,T_pre / 0.5): the early-baseline comparison is exact by both arguments.
When the scores are dependent across units (the cluster component of a_i in Block B) but independent of
D^k, and D^k is exchangeable across units, the residual vector is invariant in distribution under
permutations and independent of the assignment, and the p-value is exact by L2: level selection in the
Gaussian family of Block B, for both new comparisons, whatever rho. P3 does not cover the non-Gaussian
families of Block B, where a_i enters the outcome non-additively, nor shock selection with rho = 0.5,
where u_i,T_pre correlates with the post-period and baseline years.

### 3.2 Classification of the new comparisons (Block A)

| Label | differenced (centred, lead baseline) | early-baseline |
|---|---|---|
| complete | valid (L1) | valid (L1) |
| level | exact (P3) | exact (P3) |
| shock_in | fails (selected shock in the subtracted window) | exact (P3) |
| shock_out | weights only: the selected year-1 shock shapes the weights and leaves a small bias through the donors' trend loadings | fails mildly (the selected shock enters the baseline with weight 1/3) |
| trend | fails | fails (longer gap between baseline and post-period) |
| level_shock | fails (shock in the subtracted window) | exact (P3) |

Classification of the matched comparison: as in v1.1. Block B: no classification beyond the v1.1 table;
read as robustness.

## 4. Grids

Panels, cell identifiers and replication numbers equal those of v1.1, so every v1.2 replication
analyses the panel that v1.1 analysed with the same number. Two stages:

- **Stage 1 (computed under the current grants):**
  - theory (30 cells), K = 1,000, as in v1.1;
  - null1 (108 cells): families 4 x [(n1 = 10, T_pre = 6), (n1 = 10, T_pre = 12), (n1 = 30,
    T_pre = 6)] x 9 assignments, K = 1,000;
  - effect1 (116 cells): the effect cells of v1.1 with n1 in {10, 30}, K = 500;
  - planning (4 cells), as in v1.1.
- **Stage 2 (computed when a further grant is available, settings fixed here):**
  - null2 (72 cells): families 4 x 9 assignments x [(n1 = 30, T_pre = 12), K = 1,000; (n1 = 100,
    T_pre = 6), K = 500];
  - effect2 (58 cells): the effect cells of v1.1 with n1 = 100, K = 250.

Stage 1 results are reported when stage 1 is complete; stage 2 adds cells and changes no stage 1
number. The smoke grid (44 cells, development stream) tests the harness only.

## 5. Planning function

As in v1.1, section 5, with the rejection rates of the early-baseline comparison and of the combined and
calibrated combined early rules added.

## 6. Measures

As in v1.1, section 6, for every rule of section 2, with bias, RMSE and coverage of the early-baseline
estimate and of the union interval of the combined early rule, the rate of failed pre-intervention
checks for each pair (matched with differenced; matched with early-baseline), and the cap stops of both
calibrated rules.

## 7. Seeds and reproducibility

Panel seed `SPCEgen1.0|stream=f5abf181dfb96162|cell=<id>|rep=<00001>` (the v1.1 token, so the panels
equal the v1.1 panels); SPCE relabelling `<panel seed>|an=spce`; reference `<panel seed>|an=did`;
planning `<panel seed>|an=plan`.

Reproduction check: for every (cell, replication) present in both studies, the truth, the matched
p-value, the matched pre-intervention check and the DiD-RI p-value of v1.2 equal those of v1.1 exactly,
and the matched estimate and interval limits agree to a relative 1e-8 (floating-point differences
between processors). Any difference is reported as a deviation.

## 8. Computing

Production on the Lem (WCSS) and Ares (ACK Cyfronet AGH) clusters of the PLGrid infrastructure with the
same Julia version, package commit and Manifest; one single-thread Julia process per core, array jobs
over the cells. A pre-flight job measured the time ratio between the clusters; if the projected use
exceeds the allocation, K of the effect1 cells drops to 250 and no cell is dropped.

## 9. Rules fixed in advance

- No setting changes after the first production replication; failed replications stay in the
  denominators; no cell is dropped; departures go to `DEVIATIONS.md` with date, reason and effect.
- Block A results are read against section 3.2 before Block B results are read.
- Recommended rule for observational studies: among the matched, differenced and early-baseline
  comparisons, the combined, combined early, calibrated and calibrated early rules and DiD-RI, the rule
  valid (upper 95% limit at most 0.075) in the largest number of selection cells of null1 (assignments
  level, shock_in, shock_out, trend, unobserved, level_shock; 72 cells); ties broken by the mean power
  over the effect1 cells with complete assignment and constant effects 0.25 and 0.50. The recommended
  rule is reported with every cell in which it fails.
- A calibrated rule is reported as suitable for a design only if it is valid in every cell of that
  design.

## 10. Application (separate protocol)

As in v1.1, section 10.

## 11. Limitations stated in advance

As in v1.1, section 11. In addition: the new comparisons were chosen after Block A of v1.1 and after
development-stream diagnostics, so v1.2 tests a choice informed by v1.1; P3 is exact for the Gaussian
model only; the early-baseline comparison leaves the last three pre-years out of its weights and its
baseline, which widens its intervals and lowers its power relative to the differenced comparison.

# Registered simulation of synthetic permutation tests as a general method: protocol v1.1

Frozen on 5 December 2026, before any production replication, together with the checksums of the
harness, the package commit and the package environment. The comparison with external methods is a
separate later study.

Labels of the theory: L1, design route (a randomized design makes the plus-one p-value exact); L2, model route (exact when the residual vector is invariant in distribution under the design group and independent of the assignment); L3, an asymptotic version of the model route; P1, the bias of the matched comparison (pre-period fit error and the part of the post-period mean that the pre-period path leaves undetermined, so units outside the convex hull of the others remain biased); P2, the differenced residual has mean zero in the two-way model without factors and with independent shocks; P3, exactness under selection on variables the comparison does not read; T1 and T2, asymptotic level of the matched and differenced comparisons under P1 and P2.


## 1. Aims

1. **Theory verification (Block A).** Measure the level of each decision rule where the premises of
   the theory hold, where one fails and where both fail, in a model matching the theory.
2. **Robustness (Block B).** Measure level, power, bias and coverage under serial dependence,
   clustered unit effects, a factor that appears at the onset, four outcome families, effects that are
   heterogeneous or dynamic, and complete, block and cluster designs.
3. **Planning.** Measure how well the planning function predicts power from one panel.
4. Report the same measures for an internal reference, difference in differences with randomization
   inference over the design's own label set.

No direction of any result is assumed. Every measure carries its Monte Carlo standard error (MCSE).

## 2. Procedure under study

SyntheticPermutationTests.jl development version 0.2.0 (commit
2db9e48ef50a7d3a788200349ef6530de4e0db0c), Julia 1.12.6, BLAS single-threaded, package environment
fixed in Manifest.toml. Settings for every analysis: T_pre of the cell, four post-intervention periods, B = 999 reference
label vectors shared by both comparisons (alpha (B + 1) = 50), alpha = 0.05, lead years 3, one
relabelling stratum (block designs: the blocks; cluster designs: cluster means and cluster relabelling),
all units analysed, pre-intervention check on, solver iteration limit 20,000, KKT tolerance 1e-8, cap
of the calibrated combined rule 0.10.

Decision rules, each a test of no effect at level 0.05:
- matched comparison: p-value at most 0.05;
- differenced comparison: p-value at most 0.05;
- combined rule: both p-values at most 0.05 (guarantee: level at most 0.05 when either comparison is
  valid);
- calibrated combined rule: calibrated p-value at most 0.05 and the larger p-value at most 0.10
  (guarantees: level at most 0.05 under the design; at most 0.10 when either comparison is valid). The
  rule has no interval of its own; the reported interval is the union interval;
- reference: difference between treated and control means of (mean of post-period outcomes minus mean
  of all pre-period outcomes), two-sided randomization p-value over 999 label vectors drawn from the
  design's label set (within blocks; whole clusters, equal cluster sizes, so unit means equal cluster
  means).

A replication in which a weight problem misses its certificate counts as not evaluable and as
non-rejection; rates among evaluable replications are reported beside.

## 3. Data-generating mechanisms

Units i = 1..N with N = 6 n1, clusters of 5 consecutive units; years t = 1..T_pre + 4. Latent outcome
m_it = a_i + l_i1 f1_t + l_i2 f2_t + l_i3 f3_t + u_it; l_i1 ~ N(0, 0.49), f1_t standard normal;
l_i2 standard normal, f2_t = 0.15 (t - T_pre); l_i3 standard normal; u_it AR(1) with coefficient rho and
stationary standard deviation 0.5.

| | Block A (theory) | Block B (robustness) |
|---|---|---|
| unit effect a_i | standard normal, independent | 0.5 c_cluster + sqrt(0.75) nu_i |
| rho | 0 | 0.5 |
| f3 | 0 in all years | 0 before, 0.5 after the onset |
| families | gaussian | gaussian, skewed, counts, shares |

Families (potential outcomes share the same uniforms): gaussian m; skewed exp(m) G with G ~ Gamma(2, 0.5),
analysed as log; counts zero with probability 0.15, else negative binomial with mean exp(1 + m) and size
2, analysed as log(1 + y); shares Beta with mean logistic(m) and precision 30, analysed as logit
(clamped at 1e-4).

Assignments of n1 treated units (Gumbel top-n1 on the score with strength 1 for selection):

| Label | Score or design | Block A: matched / differenced | Block B |
|---|---|---|---|
| complete | uniform over sets of n1 | valid / valid (design) | design |
| block | n1/2 in each half split at the median of a_i + N(0, 1) | not in A | design |
| cluster | n1/5 clusters uniformly | not in A | design |
| level | a_i | hull-dependent (P1) / premise holds (P2) | robustness |
| shock_in | u_i,T_pre (inside the subtracted window) | premise holds (P1(b)) / fails | robustness |
| shock_out | u_i1 | premise holds / premise holds | rho = 0.5: early shock decays into later years (mild failure of P2) |
| trend | l_i2 | hull-dependent / fails (trend continues) | robustness |
| unobserved | l_i3 | not in A (no emerging factor) | both fail |
| level_shock | a_i + u_i,T_pre / 0.5 | hull-dependent / fails: both can fail | robustness |

Effects on the latent scale for treated units in post-intervention periods: constant delta;
heterogeneous delta (1 + 0.5 z_i), z_i the standardized a_i; dynamic 0.4 q delta in post year q. The
estimand of a replication is the sample average, over treated units and post years, of the
analysis-scale difference between the two potential outcomes. Constant latent effects in the counts,
shares and skewed families are heterogeneous on the analysis scale and are labelled as departures from
the constant-effect premise of the intervals.

## 4. Grids

- **theory** (Block A, 30 cells): n1 in {10, 30} x T_pre in {6, 12} x 6 assignments (complete, level,
  shock_in, shock_out, trend, level_shock), plus n1 = 100 x T_pre = 6 x the same 6; no effect; K = 1,000.
- **null** (Block B, 180 cells): families 4 x n1 in {10, 30} x T_pre in {6, 12} x 9 assignments, plus
  families 4 x n1 = 100 x T_pre = 6 x 9 assignments; no effect; K = 1,000.
- **effect** (Block B, 174 cells, T_pre = 6): gaussian and counts x n1 in {10, 30, 100} x [assignments
  complete, level, shock_in, trend x (constant 0.10, 0.25, 0.50; heterogeneous and dynamic at 0.25)] and
  [block, cluster, level_shock x constant 0.10, 0.25, 0.50]; K = 500 (n1 = 10, 30), 250 (n1 = 100).
- **planning** (4 cells): gaussian and counts x n1 in {10, 30}, T_pre = 6, complete assignment, no effect;
  K = 100 panels; on each panel the planning function (section 5) with 100 draws and effects +-0.10,
  +-0.25, +-0.50.
- **smoke** (44 cells, development stream only).

## 5. Planning function (specification)

`spce_power(Y; n1, deltas, draws, cfg)`: from one untreated panel, prepare the label-free weights once;
in each draw assign n1 units completely at random (or by a user function), add delta to their
post-period outcomes, and apply the four rules; the rejection share over draws estimates power at
delta, and the smallest delta with share at least 0.80 is the detectable effect of each rule. The
premise is that the planning panel stands for the analysed panel without effects. Validation: the mean
and spread of the planned power over the 100 planning panels of a cell against the realized power in the
effect cells with the same family, n1 and constant delta under complete assignment.

## 6. Measures

- Rejection rate of each rule (theory and null grids: level; effect grid: power), with MCSE, overall and
  among evaluable replications.
- Verdicts per rule and cell: valid when the upper 95% limit of the rate is at most 0.075; calibrated
  when the interval lies in [0.025, 0.075]; conservative when it lies below 0.025; anti-conservative
  when it lies above 0.075; indeterminate otherwise.
- Bias and RMSE of the matched, differenced and reference estimates against the estimand (evaluable
  replications, with the evaluable rate); coverage and median width of the matched, differenced and union
  intervals.
- Rate of failed pre-intervention checks (both comparisons rejecting).
- Calibrated combined rule: mean data-dependent threshold and share of rejections stopped by the cap.
- Run time per replication.

## 7. Seeds and reproducibility

Panel seed `SPCEgen1.0|stream=<token>|cell=<id>|rep=<00001>`; SPCE relabelling `<panel seed>|an=spce`;
reference `<panel seed>|an=did`; planning `<panel seed>|an=plan` (draws `|draw=<0001>`). seed64 = first
8 bytes of SHA-256, Xoshiro. Token = first 16 hexadecimal digits of the SHA-256 of this protocol at the
freeze. Rows in chunk files
of 10 replications written atomically; resubmission skips finished chunks.

## 8. Computing

Production on the Lem cluster (WCSS) of the PLGrid infrastructure, one single-thread Julia process per
core, array jobs over the cells, about 1,000 core-hours allocated. If the measured use after the theory
and null grids projects beyond 950 core-hours, K of the effect cells with n1 = 100 drops to 150 and no
cell is dropped.

## 9. Rules fixed in advance

- No setting changes after the first production replication; failed replications stay in the
  denominators; no cell is dropped; departures go to a deviations file with date, reason and effect.
- The calibrated combined rule is reported as suitable for a design only if it is valid in every cell
  of that design; under selection its results are reported against its guarantee of 0.10, and the
  combined rule remains the rule recommended for observational studies.
- Block A results are read against the classification of section 3 before Block B results are read.

## 10. Application (separate protocol)

One public panel outside scientometrics with a documented assignment (randomized or by a stated rule),
10 to 200 treated units and at least 6 pre-periods, analysed under its own short protocol frozen before
its outcomes are read. The panel is chosen after the simulation freeze.

## 11. Limitations stated in advance

- Stylized mechanisms; conclusions hold for the simulated conditions; one selection strength; one ratio
  of controls to treated units (5); equal cluster sizes; staggered adoption outside the study; external
  methods outside the study; the asymptotic results of the theory (L3, T1, T2) are targets whose
  conditions the simulation probes but does not prove.

# Application of synthetic permutation tests to the 2014 Medicaid expansion: protocol v1.0

Frozen on 6 December 2026, before any outcome value of the panel was read. Only the columns `stfips`,
`year` and `yexp2` were read, to count units and years. The SHA-256 of this protocol, of the two scripts, of
the Julia environment and of the data file were fixed at the freeze. The seed
token is the first 16 hexadecimal digits of the SHA-256 of this protocol.

## 1. Question

Did the expansion of Medicaid under the Affordable Care Act in January 2014 change the share of
low-income childless adults with health insurance in the expanding states, over 2014 to 2019?

## 2. Data

- File `ehec_data.dta` (14,665 bytes, SHA-256 449ba2e38df82c935c7ce78883c9a8768a90fb2e016990841fd96cd5e1523419),
  from https://raw.githubusercontent.com/Mixtape-Sessions/Advanced-DID/main/Exercises/Data/ehec_data.dta,
  a state-level panel derived from the American Community Survey and used as the worked example of the
  HonestDiD package. Variables: `stfips` (state), `year` (2008 to 2019), `dins` (insurance rate among
  low-income childless adults), `yexp2` (year of Medicaid expansion, missing if no expansion by 2019),
  `W` (survey weight total, not used).
- 46 states, 12 years each, balanced.
- The source repository states no licence, so the study repository holds the download script and the
  checksum, and the data file is downloaded by `scripts/prepare_data.R`, which stops when the checksum
  differs.

## 3. Units, treatment and outcome

- Treated: the 22 states with `yexp2` = 2014. Controls: the 16 states with `yexp2` missing. The 8 states
  expanding in 2015 to 2019 are excluded (their treatment starts inside the post-period).
- Outcome: `dins` times 100 (percentage points). A state with a missing outcome in any year is excluded,
  and the exclusion is reported.
- Pre-intervention years 2008 to 2013 (T_pre = 6); post-intervention years 2014 to 2019.
- States are analysed unweighted; the estimand is the average effect over the treated states and
  post-intervention years, in percentage points.

## 4. Procedure

Scripts: `scripts/prepare_data.R` (download, checksum, the panel of section 3 written to
`results/panel.csv`), then `scripts/analysis.jl` (all numbers). SyntheticPermutationTests.jl 0.3.0
(tag v0.3.0 of the public repository, recorded in `Manifest.toml`), Julia 1.12.6. `SPCEConfig(T_pre = 6, B = 9999,
alpha = 0.05, leads = 3, demean = true, common_labels = true, falsification = true, maxit = 20000,
kkt_tol = 1e-8, cap = 0.10)`, all other settings at their defaults. Seed string
`SPCEgenapp1.0|stream=<token>|an=main`.

Reported for every rule: estimate (matched, differenced, early-baseline), p-value, 95% interval, the
pre-intervention check of each comparison; rules: matched, differenced, early-baseline, combined
(the rule recommended by protocol v1.2), combined early, calibrated combined. Yearly estimates for
2014 to 2019 (descriptive): the same analysis with the post-intervention period restricted to one year,
seed string with the suffix `|year=<year>`. Reference: difference in differences of means (post mean
minus pre mean per state, treated minus control) with a randomization p-value over 9,999 label vectors
drawn from the seed string with the suffix `|an=did`.

## 5. Decision

The test of no effect is the combined rule at level 0.05, read with its pre-intervention check (the
check fails when both comparisons reject at the pseudo-onset). The other rules are descriptive.

## 6. Limitations stated in advance

Assignment is the states' decision, so exactness under random assignment does not apply; the reading
rests on the premises of the comparisons. Interference between states, changes in the survey and the
choice of the expanding states are outside the design. The analysis illustrates the procedure; the
effect of Medicaid expansion on insurance is documented by earlier studies.

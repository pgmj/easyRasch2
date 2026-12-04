# Local dependence and the measurement of change

Started 2026-11-30. Status: **step 1 (exact calculations) done. Step 2 (trial
simulation) designed, not run, needs MJ's yes. No code in `R/`.** Record changes
and design choices here as work proceeds, with dates.

## Question

A 10-item scale has several strongly locally dependent item pairs, and it is
used to compare change between two arms of an RCT. Does the dependence bias the
treatment effect, in logits or in standardized units, compared with the same
scale without dependence and with a 5-item scale without dependence? MJ's
starting intuition: an improvement on q1 goes with an improvement on q2, so
change looks larger on the sum score, but perhaps that evens out.

Background that frames the answer:

- Items move together under local independence too. That is the trait. LD is
  only the co-movement beyond theta, so what matters is the mechanism.
- Marais & Andrich (2008a), as summarized in Marais (2009, p. 19,
  `articles/Marais - 2009 - Response Dependence and the Measurement of
  Change.pdf`): response dependence increases the variance of person
  estimates and reliability, trait dependence decreases them.
- Dependence **between occasions** (the same item at baseline and follow-up)
  is a separate source, already modelled in `dev/carryover_dependence.R` and
  `dev/rci_exact_null.qmd` (Marais 2009 carry-over). This study is about
  dependence **between items within an occasion**. A real trial has both.

## Step 1: exact calculations (done 2026-11-30)

Script `step1_exact.R`, output `results/step1_exact.rds` (+ dated copy, git
ignored), `results/step1_exact_tables.md`, `results/step1_exact.log`. Runs in
about 3 minutes on one core (container).

**Design.** 10 PCM items, categories 0 to 3, locations evenly spaced from
-1.5 to 1.5, thresholds at location + (-1, 0, 1). Theta ~ N(0, 1) in the
control arm, N(0.5, 1) in the treatment arm. Pairs (1,2), (3,4), (5,6), (7,8),
(9,10), of which the first k = 1, 3 or 5 are dependent. Mechanisms:

| Mechanism | Generator |
|---|---|
| response | item j drawn at theta + d z, z = (2 x_i - m)/m (as in `paper_writing/rasch_q3fwer/R/byscore_generator.R`) |
| corner | first threshold of item j shifted +d if x_i = 0, -d if x_i > 0. Dependence only in the 0 vs 1 step |
| testlet | both items at theta + u, u ~ N(0, sigma_u) |

Strength: each pair calibrated separately so that the residual correlation
given the **true** theta, averaged over the population, is .15 or .30. This is
an exact quantity comparable across mechanisms, not the observed Q3. Corner
could not reach .30 on pairs 1 and 2 (the easy items, where 0 is rare), so
corner at .30 is missing. Corner at .15 needed d = 3.84 on pair 1, an extreme
threshold shift.

**Method.** Sum-score distribution given theta is exact (convolution on a
0.01 grid), integrated over the normal person distribution. The only
simulation: one data set of 100 000 control-arm respondents per scenario, to
fit the PCM by CML (psychotools) as an analyst would, ignoring LD. WLE per sum
score from the fitted thresholds. Same for a super-item version (pairs summed
into 0-6 items). "True reliability" = squared correlation of theta-hat with
the generating theta. "Reported reliability" = PSI-type, 1 - mean SE^2 /
var(theta-hat), as software reports it.

### Results

Standardized effect on the sum score (d), the logit effect the fitted PCM
reports for a true effect of 0.5, the logit stretch (slope of E[theta-hat |
theta] on theta), and reliability. Reference rows: 10 items without LD d = .460,
logit effect .500, true and reported reliability .840 and .833. 5 items without LD
(odd items) d = .427, reliability .724 / .694.

| Mechanism | rho | k | d | logit effect | stretch | true rel | reported rel | reported rel, super-items | logit effect, super-items |
|---|---|---|---|---|---|---|---|---|---|
| response | .15 | 5 | .458 | .540 | 1.08 | .833 | .850 | .824 | .465 |
| response | .30 | 3 | .456 | .535 | 1.08 | .830 | .850 | .823 | .467 |
| response | .30 | 5 | .455 | .569 | 1.14 | .824 | .860 | .812 | .430 |
| corner | .15 | 5 | .456 | .530 | 1.08 | .816 | .847 | .823 | .467 |
| testlet | .15 | 5 | .447 | .435 | 0.87 | .790 | .813 | .780 | .374 |
| testlet | .30 | 3 | .442 | .420 | 0.83 | .769 | .804 | .776 | .374 |
| testlet | .30 | 5 | .428 | .367 | 0.73 | .724 | .785 | .708 | .276 |

Full table, including k = 1, in `results/step1_exact_tables.md`.

Logit effect by baseline theta (true effect 0.5 everywhere):

| Mechanism | rho | k | -2 | -1 | 0 | 1 | 2 |
|---|---|---|---|---|---|---|---|
| none | | | .503 | .500 | .500 | .502 | .499 |
| corner | .15 | 3 | .608 | .539 | .502 | .500 | .498 |
| corner | .15 | 5 | .621 | .559 | .522 | .502 | .496 |
| response | .30 | 3 | .561 | .556 | .536 | .517 | .504 |
| response | .30 | 5 | .569 | .573 | .572 | .575 | .537 |
| testlet | .30 | 3 | .386 | .383 | .416 | .460 | .480 |
| testlet | .30 | 5 | .379 | .364 | .362 | .369 | .390 |

Testlet with the intervention also moving the nuisance factor by 0.5 logits
(about 0.6 to 0.9 SD of that factor):

| rho | k | d, theta + nuisance | d, nuisance only |
|---|---|---|---|
| .15 | 1 | .522 | .071 |
| .30 | 1 | .519 | .070 |
| .30 | 3 | .688 | .257 |
| .30 | 5 | .861 | .428 |

⚠️ At k = 5 every item is in a testlet, so moving every nuisance factor by the
same amount is the same as moving theta. Only k = 1 (and arguably k = 3) is a
real "intervention acts on one subdomain" case. Step 2 should move one
subdomain only.

### Findings

1. **The standardized effect barely moves under response or corner
   dependence.** d = .455 to .458 against .460 without LD, even with five
   strong pairs. The 10-item scale with LD stays clearly better than 5 items
   without LD (.427). Required n per arm for 80% power: 75 to 76 against 75.
2. **Testlet dependence costs information.** At five strong pairs, d = .428,
   the same as 5 items without LD (.427, n per arm 86 vs 87). MJ's "evens out
   against a 5-item scale" intuition holds for this mechanism and not for the
   others. The shared nuisance variance acts as correlated noise, while response
   dependence copies a signal that itself depends on theta.
3. **The logit effect is biased, in opposite directions.**
   - Response and corner dependence stretch the scale: up to +14% (0.569 for a
     true 0.5).
   - Testlet dependence compresses it: down to -27% (0.367).
   - Standardizing removes most of this, but any comparison in logits does not:
     against another study, against a minimal important change in logits, or
     between instruments.
4. **Corner dependence stretches the scale only where it lives.** The logit
   effect is 0.62 at theta = -2 and 0.50 from theta = 0 up. In a trial, the
   treatment effect would then appear larger for participants who start in the
   region where the dependent categories are used. That is a baseline-by-treatment
   interaction produced by the scale. Response dependence in the three
   easiest pairs (k = 3) does the same, more mildly. Where the stretch appears
   depends on the location of the dependent items.
5. **Reported reliability overstates true reliability under every
   mechanism,** by up to .036 (response) and .061 (testlet). Super-item
   scoring brings the reported value back to about the true value, slightly
   below it.
6. **Super-items do not change the sum score, so they do not change the
   standardized effect on it** (d on the super-item WLE equals d on the
   original WLE to three decimals). They change the logit metric, which then
   moves below 0.5 for every mechanism. ⚠️ This corrects what I told MJ in chat on
   2026-11-30, that a super-item "restores the intended weighting" when an
   intervention acts on a subdomain. It does not. Each item still contributes
   its raw points. Only removing or down-weighting an item changes the
   weighting.
7. **An intervention that moves a nuisance factor inflates the effect.** One
   testlet pair whose nuisance factor moves by 0.5 logits adds about 15% to d
   (.519 against .455), and moves d by .07 when theta does not change at all.
   Standardizing does not remove this.

### Limits of step 1

- One item set, one person distribution (centred on the items), evenly
  spaced items, a single effect size, post-test comparison only (no baseline
  adjustment, no change scores, no repeated-measures model).
- Population quantities. Says nothing about how often the bias shows up in a
  trial of realistic size, or about Q3 flagging.
- The fitted PCM is from one simulated sample of 100 000 per scenario, so
  the fourth decimal carries Monte Carlo noise.
- Corner at .30 is missing, and the corner shift needed at pair 1 is
  implausibly large.
- Nothing has been reviewed. Run `/code-review` on `step1_exact.R` before any
  of this goes into a write-up.

## Step 2: trial simulation (designed, not run, needs a yes)

Two arms, baseline and follow-up, realistic n (100 to 300 per arm), and the
analysis people actually run (ANCOVA on follow-up adjusting for baseline,
on sum score and on WLE).

- Mechanisms: response, corner, testlet with theta only, testlet with one
  subdomain moving. Add carry-over dependence between occasions
  (`dev/carryover_dependence.R`) as a crossed factor, since trials have both.
- Scorings: sum score, WLE, super-item WLE, drop one item per flagged pair,
  5 items without LD.
- Outcomes: bias in the logit effect, standardized effect, power, Type I error
  under no effect (expected to hold, verify), and a test of the
  baseline-by-treatment interaction to measure how often finding 4 produces a
  spurious interaction.
- Off-target person distribution as a factor (clinical samples are often
  centred away from the items), since finding 4 depends on location.
- Full run as a host script (max 10 cores), not in the container. Add the
  output folders to `.gitignore` before the run.

## Possible package output

The LD counterpart of `RMdifImpact()`, see the memory note on LD magnitude vs
impact: after `RMlocdepQ3()` / `RMlocdepGamma()` flags pairs, report what each
remedy (keep, super-item, drop one item) does to reliability, to the logit
metric, and to person estimates. Not designed yet. Decide after step 2 whether
it is a function, a vignette section, or a rasch_book chapter only.

## Related

- `dev/ld_shape/PLAN.md`: diagnosing where LD lives (person range vs category
  table). Finding 4 above is the practical reason that diagnostic matters.
- `paper_writing/rasch_q3fwer/`: generators and the pre-study.

## Log

- 2026-11-30: question raised in a rasch_q3fwer chat. Step 1 written and run.
  The first run calibrated one strength parameter on pair 1 and reused it for
  all pairs. That made corner pairs 2 to 5 far stronger than intended (true
  residual correlation .25 to .60 for a target of .15). Fixed by calibrating
  per pair before the results above were produced.

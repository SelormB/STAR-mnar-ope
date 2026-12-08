# STAR: Sensitivity Analysis for Off-Policy Evaluation When Mobile Health Rewards Are Missing Not at Random

**Author:** Selorm Buaka, PhD Student, Applied Statistics and Research Methods, University of Northern Colorado ([ORCID 0009-0005-3991-4859](https://orcid.org/0009-0005-3991-4859))

**Compute:** Purdue Anvil (ACCESS) and CU Boulder Alpine (RMACC), CPU nodes · **Language:** R 4.4 (`data.table`, `ranger`, `rpart`, `FNN`, `ggplot2`) · **Seed:** 100

**Final report:** [`STAR_final_report.pdf`](STAR_final_report.pdf) (LaTeX source: [`paper/main.tex`](paper/main.tex))

---

## Contents

1. [Summary](#summary)
2. [Why this study](#why-this-study)
3. [Research questions](#research-questions)
4. [Main findings](#main-findings)
5. [Data](#data)
6. [Methods](#methods)
7. [Results: simulation study](#results-simulation-study)
8. [Results: HeartSteps](#results-heartsteps)
9. [Results: computation](#results-computation)
10. [Interpretation](#interpretation)
11. [Limitations](#limitations)
12. [Reproducing the study](#reproducing-the-study)
13. [Repository layout](#repository-layout)
14. [How to cite](#how-to-cite)
15. [References](#references)
16. [Data use](#data-use)

---

## Summary

Micro-randomized trials (MRTs) randomize a mobile health prompt, such as a suggestion to go for a walk, with a known probability at every decision point. That makes them the natural data source for judging a new decision rule offline, a task known in reinforcement learning as **off-policy evaluation (OPE)**. With wearable outcomes, though, rewards go missing when people stop wearing the device. In HeartSteps V1 the 30-minute step count after a decision is missing for 9.4% of decisions, in spells: after a missing reward the next one is missing 66.8% of the time, against 3.7% after an observed one. If people take the tracker off on inactive days, the rewards are **missing not at random (MNAR)**, and the observed data cannot reveal how large the resulting bias is.

**STAR** is a sensitivity-analysis framework for OPE in this setting:

- **One sensitivity parameter.** An exponential tilt δ(A) = δ₀ + δ_A·A sets the assumed departure from missing at random; δ_A lets the departure differ on decisions where a prompt was sent. No shadow variable and no reward distribution are needed.
- **STAR-EM:** a joint model of the reward and its missingness, with an optional hidden activity state, fitted by a semiparametric EM algorithm, then multiple imputation and per-decision importance sampling (PDIS).
- **STAR-DR:** a tilted doubly robust estimator (tilted pseudo-rewards plus fitted-Q evaluation).
- **Evaluation:** a plasmode simulation built from HeartSteps (7,300 simulated trials, eight scenarios, eleven estimators) and an application to HeartSteps V1 with a tipping-point analysis and worst-case bounds.

**Both STAR estimators removed most of the MNAR bias when δ was set correctly, while standard methods were off by up to 250 steps per day when missingness depended on the prompt. STAR-DR was the only correction that stayed near unbiased when missingness ran through a hidden activity state, and it was about eight times cheaper. In HeartSteps, no policy contrast differed from zero under MAR or anywhere on the tilt grid.**

![Simulation: bias of every estimator by scenario](paper/fig_sim_bias.png)

---

## Why this study

- **Wearable rewards go missing in spells.** Non-wear is a common source of missing outcomes in MRTs (Zhang et al., 2025), and missingness in HeartSteps is strongly persistent (`results/heartsteps/tables/table1_data_description.csv`).
- **MAR methods can mislead.** If non-wear is linked to the steps a person would have taken, analyses that assume MAR overstate activity and may favour the wrong policy.
- **Existing methods take a different route.** OPE methods for MNAR rewards identify the missing rewards through a shadow variable (Wang et al., 2025; Wei et al., 2026), an assumption that also cannot be checked; MRT-specific missing-data methods assume MAR (Yu & Qian, 2024; Zhang et al., 2025).
- **The honest output is a curve.** Because the data cannot settle how far from MAR the missingness is, the right answer is how a conclusion changes as the assumed departure grows (Scharfstein et al., 1999).

---

## Research questions

1. How can OPE be carried out when rewards are missing intermittently, in spells and possibly not at random, without a shadow variable or an assumed reward distribution?
2. How do a joint model fitted by EM (STAR-EM) and a tilted doubly robust estimator (STAR-DR) compare in bias, coverage, robustness and computing cost?
3. How much do standard methods (complete case, MAR weighting, imputation, MAR doubly robust) mislead under MNAR, including when missingness depends on the prompt or on a hidden activity state?
4. In HeartSteps, can four notification policies be told apart, and how much MNAR would it take to change any conclusion?

---

## Main findings

1. **Ignoring MNAR misleads.** Under reward-dependent MNAR, MAR-DR was off by −58 steps per day and random-forest imputation by −91. When missingness also depended on the prompt, every estimator without the action term δ_A was biased by +130 to +250 and coverage fell to 0.65–0.84.
2. **Both STAR estimators work when δ is right.** With the correct tilt, STAR-EM and STAR-DR were within 30 steps of the truth in scenarios 1–6; STAR-EM's coverage stayed between 0.93 and 0.96.
3. **Hidden activity states favour STAR-DR.** STAR-DR was close to unbiased (+6 at N = 37, +9 at N = 150) and had the smallest SE of any correction at N = 150; STAR-EM kept a bias of about −50 that did not shrink with more participants.
4. **The hidden-state (K = 2) extension did not help.** It had the same bias as K = 1 and reached the 20-iteration cap in 99–100% of fits under a nonzero tilt: the hidden state and the tilt explain the same pattern, so the likelihood has a ridge (an honest negative result).
5. **HeartSteps policies cannot be told apart.** No contrast differed from zero under MAR or anywhere on δ₀ ∈ [−1.5, 1.5], so there is no tipping point; worst-case bounds span about 2,000 steps per day.
6. **EM is the practical fitting route.** For the closed-form EM-cells model, EM reached the same maximum as direct BFGS in 4–6 iterations (0.02–0.06 s) against 157–178 iterations (1.5–2.1 s).

---

## Data

HeartSteps V1 (Klasnja et al., 2019), public at <https://github.com/klasnja/HeartStepsV1> (CC BY 4.0). The setup script downloads `suggestions.csv`; no data are stored here.

| Quantity | Value |
|---|---|
| Participants | 37 |
| Participant-days (episodes) | 1,588 |
| Decisions | 7,884 |
| Available for a suggestion | 80.3% of decisions |
| Suggestion sent when available | 59.3% (design: 60%) |
| Rewards missing | 9.4% |
| P(missing \| previous missing) | 66.8% |
| P(missing \| previous observed) | 3.7% |
| Zero steps among observed rewards | 30.7% |
| Observed steps: median / mean / skewness | 93 / 277 / 3.8 |

| Group | Decisions | Mean steps | Median steps |
|---|---|---|---|
| Suggestion sent | 3,405 | 248 | 78 |
| Available, not sent | 2,341 | 235 | 68 |
| Unavailable | 1,399 | 416 | 200 |

![HeartSteps reward distribution](results/heartsteps/figures/fig1_reward_distribution.png)

---

## Methods

### Setup

At decision t we observe the history H_t, the action A_t (prompt sent or not) and, when recorded, the reward R_t (steps over the next 30 minutes); M_t = 1 marks a missing reward. The behaviour policy is known: in HeartSteps, P(A = 1) = 0.6 when available and 0 otherwise. The value of a target policy is the expected total steps per day, estimated by PDIS (Precup et al., 2000):

V̂(π_e) = (1/D) Σ_days Σ_t ρ_{1:t} R_t,  ρ_{1:t} = Π_{s≤t} π_e(A_s | H_s) / π_b(A_s | H_s)

Four target policies are compared: **always** (prompt whenever available), **never**, **tailored** (middle three decisions, chance of rain under 50%) and **capped** (at most two prompts a day). The main estimands are the contrasts always − never, tailored − always and capped − always.

### The sensitivity assumption

With q(R) the standardized log step count,

f(R_t | H_t, A_t, M_t = 1) ∝ f(R_t | H_t, A_t, M_t = 0) · exp{δ(A_t) q(R_t)},  δ(A) = δ₀ + δ_A A

δ = 0 is MAR; δ₀ < 0 means missing rewards tend to be lower than observed ones with the same history. The tilt leaves the observed-reward distribution unrestricted, so δ cannot be learned from the data: it is varied over a grid, and for each conclusion the **tipping point** is the smallest |δ₀| at which its 95% interval first includes zero.

### STAR-EM

- **Hidden activity state** S_t ∈ {1, …, K}: a Markov chain whose transitions may depend on a recent prompt and a new day (K = 1: no hidden state).
- **Reward model:** probability forest over ten bins (zero plus nine quantile bins); real observed step counts are drawn within bins, so no reward distribution is assumed.
- **Missingness model:** gradient-boosted trees with the tilt as a fixed offset, logit P(M_t = 1 | S_t = k, H_t, A_t, R_t) = g_k(H_t, A_t) + δ(A_t) q(R_t).
- **EM** (Dempster et al., 1977): the E-step is a scaled forward–backward pass giving state probabilities, expected transitions and the probability that each missing reward fell in each bin; the M-step updates transitions in closed form and refits the forest and trees on expected complete data (a generalized EM step).
- **Imputation:** five imputations, each refitting EM on resampled participants, drawing hidden-state paths by forward filtering–backward sampling; each completed data set is analysed by PDIS.

### STAR-DR

Cross-fitted forests estimate the chance a reward is observed p(H, A), the mean observed reward μ₁, and the tilted moments e = E[exp{δ q(R)} | M = 0] and ν = E[R exp{δ q(R)} | M = 0]. Under the tilt the missing-reward mean is ν/e, and each decision gets a tilted doubly robust pseudo-reward, which then enters a doubly robust policy-value estimator with fitted-Q evaluation (Le et al., 2019; Jiang & Li, 2016) and the known importance ratios.

### Inference and bounds

Every nuisance model is cross-fitted by participant (Chernozhukov et al., 2018). Intervals come from a wild cluster bootstrap with Webb weights, which behaves well with few clusters (Webb, 2023). Every estimate is shown beside worst-case bounds that set each missing reward to 0 or to a high plausible value (Horowitz & Manski, 2000).

### Simulation design

A plasmode design following ADEMP (Morris et al., 2019): participants are resampled with their real context histories, actions redrawn from the known behaviour policy, and each reward drawn from the 20 most similar real decisions, so the true policy values are known (from 5,000 resampled participants per policy) without assuming a reward distribution. Missingness (30%, about three times the real rate) comes from one of three generators: a **learned sequential model** (probability forest fitted to the real missing indicators, plus the tilt), **transplanted real patterns**, or **hidden activity states**.

| # | Scenario | Generator | True δ₀ | True δ_A | Participants | Replications |
|---|---|---|---|---|---|---|
| 1 | MAR with spells | Learned | 0 | 0 | 37 | 1,000 |
| 2 | MNAR | Learned | −1 | 0 | 37 | 1,000 |
| 3 | MNAR, action-dependent | Learned | −0.5 | −1 | 37 | 1,000 |
| 4 | MNAR, wrong tilt shape | Learned (threshold) | −1 | 0 | 37 | 1,000 |
| 5 | MAR, real patterns | Transplanted | 0 | 0 | 37 | 1,000 |
| 6 | MNAR, real patterns | Transplanted | −1 | 0 | 37 | 1,000 |
| 7 | Hidden activity states | Hidden state | none | none | 37 | 1,000 |
| 8 | Hidden activity states | Hidden state | none | none | 150 | 300 |

**Eleven estimators:** complete-data oracle; complete-case weighted PDIS; MAR inverse-probability weighting; random-forest single imputation; k-nearest-neighbour multiple imputation (MAR and tilted); a histogram selection model fitted by EM (EM-cells, MAR and tilted); MAR-DR; STAR-DR; and STAR-EM (K = 1 and K = 2 in scenarios 7–8).

---

## Results: simulation study

Full tables: `results/simulation/tables/table5_sim_performance.csv` (every estimator, tilt and policy), `table6_sim_bounds.csv`, `table8_EM_convergence_sim.csv`.

### Bias and coverage, always − never contrast (steps per day)

Each cell is bias (coverage of the 95% interval). Complete-data SE about 170 at N = 37 and 91 at N = 150; Monte Carlo SE of the bias 4–9.

| # | Scenario | Oracle | Complete case | RF imputation | MAR-DR | STAR-EM | STAR-DR |
|---|---|---|---|---|---|---|---|
| 1 | MAR with spells | +7 (0.93) | +23 (0.88) | −37 (0.92) | +7 (0.91) | −5 (0.96) | +7 (0.91) |
| 2 | MNAR | +6 (0.93) | −23 (0.92) | −91 (0.90) | **−58 (0.94)** | −14 (0.95) | +13 (0.94) |
| 3 | MNAR, action-dependent | +9 (0.91) | **+179 (0.67)** | **+131 (0.81)** | **+185 (0.72)** | −26 (0.95) | +2 (0.91) |
| 4 | MNAR, wrong tilt shape | +3 (0.93) | +5 (0.89) | −65 (0.92) | −20 (0.93) | +5 (0.94) | +30 (0.92) |
| 5 | MAR, real patterns | +10 (0.93) | +5 (0.90) | −7 (0.94) | +9 (0.92) | +1 (0.94) | +9 (0.92) |
| 6 | MNAR, real patterns | 0 (0.92) | −1 (0.90) | −22 (0.94) | 0 (0.93) | −2 (0.93) | +9 (0.93) |
| 7 | Hidden states, N = 37 | +9 (0.93) | **−71 (0.92)** | **−156 (0.87)** | **−51 (0.92)** | **−53 (0.96)** | +6 (0.93) |
| 8 | Hidden states, N = 150 | +8 (0.94) | **−73 (0.91)** | **−145 (0.66)** | **−48 (0.95)** | **−47 (0.95)** | +9 (0.96) |

STAR estimators at the true tilt (δ₀ = −1 sensitivity tilt and K = 1 in scenarios 7–8, where no tilt is true).

![Coverage of 95% wild cluster bootstrap intervals](paper/fig4_sim_coverage.png)

### Precision, always − never: empirical SE / RMSE / mean interval width

| # | Scenario | Oracle | MAR-DR | STAR-EM | STAR-DR |
|---|---|---|---|---|---|
| 1 | MAR with spells | 172 / 172 / 636 | 230 / 230 / 727 | 170 / 170 / 700 | 230 / 230 / 727 |
| 2 | MNAR | 174 / 174 / 641 | 246 / 252 / 845 | 168 / 168 / 675 | 175 / 176 / 637 |
| 3 | MNAR, action-dependent | 179 / 179 / 634 | 258 / 318 / 798 | 169 / 171 / 671 | 189 / 189 / 635 |
| 4 | MNAR, wrong tilt shape | 167 / 167 / 636 | 221 / 221 / 749 | 153 / 153 / 628 | 160 / 163 / 574 |
| 5 | MAR, real patterns | 166 / 167 / 637 | 145 / 146 / 542 | 166 / 166 / 659 | 145 / 146 / 542 |
| 6 | MNAR, real patterns | 169 / 169 / 642 | 154 / 154 / 555 | 167 / 167 / 640 | 136 / 136 / 501 |
| 7 | Hidden states, N = 37 | 178 / 179 / 683 | 236 / 241 / 823 | 167 / 175 / 670 | 155 / 155 / 584 |
| 8 | Hidden states, N = 150 | 91 / 92 / 359 | 113 / 122 / 442 | 85 / 97 / 348 | 73 / 73 / 306 |

### STAR-EM convergence in the hidden-state scenarios

Share of fits meeting the stopping rule within 20 iterations (mean iterations):

| Scenario | Tilt δ | K = 1 | K = 2 |
|---|---|---|---|
| 7 (N = 37) | 0 | 100% (5.1) | 99.4% (8.7) |
| 7 (N = 37) | −1 | 90.7% (18.0) | 1.3% (20.0) |
| 8 (N = 150) | 0 | 100% (5.0) | 100% (8.1) |
| 8 (N = 150) | −1 | 98.7% (18.1) | 0% (20.0) |

- **The right δ removes most bias;** STAR-EM handled a tilt of the wrong shape better (+5 against +30).
- **Leaving out δ_A is the costliest mistake:** STAR-EM (+145) and STAR-DR (+222) were also badly biased in scenario 3 when they omitted the action term.
- **Worst-case bounds** contained the truth in at least 99.7% of replications but averaged 7,200–8,300 steps per day wide under learned and hidden-state missingness: a reference, not an answer.

---

## Results: HeartSteps

Full tables: `results/heartsteps/tables/`.

### Policy contrasts under MAR (δ = 0), steps per day: estimate [95% interval]

| Method | Always − never | Tailored − always | Capped − always |
|---|---|---|---|
| Complete case | +72 [−171, 333] | −137 [−285, 23] | −44 [−212, 143] |
| MAR-IPW | −119 [−557, 292] | −125 [−379, 145] | −28 [−268, 230] |
| RF imputation | −156 [−540, 208] | −57 [−242, 139] | +33 [−190, 259] |
| kNN multiple imputation | −157 [−549, 229] | −59 [−273, 157] | +39 [−196, 279] |
| EM-cells | −133 [−527, 263] | −72 [−291, 151] | +30 [−196, 253] |
| STAR-EM (K = 1) | −161 [−597, 241] | −57 [−276, 174] | +35 [−189, 259] |
| MAR-DR | +140 [−220, 470] | −161 [−392, 66] | −139 [−331, 63] |
| Worst-case bounds | [−1,325, 940] | [−1,126, 1,108] | [−1,009, 999] |

### Policy values under MAR, steps per day: estimate [95% interval]

| Policy | Complete case | MAR-DR | STAR-EM (K = 1) | Worst-case bounds |
|---|---|---|---|---|
| Always | 1,435 [1,220, 1,657] | 1,449 [1,209, 1,682] | 1,343 [1,119, 1,561] | [1,259, 2,315] |
| Never | 1,362 [1,086, 1,656] | 1,309 [953, 1,679] | 1,503 [1,084, 1,961] | [1,375, 2,585] |
| Tailored | 1,298 [1,027, 1,560] | 1,288 [1,014, 1,566] | 1,286 [991, 1,590] | [1,189, 2,367] |
| Capped | 1,391 [1,155, 1,626] | 1,311 [1,082, 1,527] | 1,377 [1,105, 1,652] | [1,306, 2,258] |

### What δ means in steps

STAR-EM's imputed mean for a missing 30-minute window:

| δ₀ | −1.5 | −1 | −0.5 | 0 (MAR) | +1 |
|---|---|---|---|---|---|
| Imputed mean steps | 13 | 36 | 91 | 190 | 452 |

- **Every interval includes zero,** at MAR and across δ₀ from −1.5 to 1.5 (δ_A = 0 and −0.5), so there is no tipping point (`table3_tipping_points.csv`).
- **Under MAR, methods even disagree on the sign** of always − never (MAR-DR +140 against −119 to −161 for the imputation methods); the gap comes from the never policy, whose value rests only on no-prompt decisions weighted by 1/0.4. The intervals overlap heavily: 37 people are too few.
- **Across the grid,** STAR-DR's always − never moved from +51 to +357 and STAR-EM's stayed between −116 and −218.
- **Choice of K:** held-out log-likelihood chose K = 1 (−17,149, against −17,580 for K = 2 and −17,550 for K = 3), so no hidden states improve prediction in the real data.
- **δ is not identified:** the EM-cells log-likelihood was −17,541.003 at every δ on the grid; the profile likelihood is flat.

![STAR-DR contrasts across the tilt, with worst-case bounds](paper/fig_heartsteps_tipping.png)

---

## Results: computation

Simulation, per call (`results/simulation/tables/table7_compute_cost_sim.csv`):

| Component | Mean seconds | Peak memory (MB) |
|---|---|---|
| STAR-DR (fitted-Q + pseudo-reward, per tilt) | 16.8 | 398 |
| STAR-EM, K = 1 (EM fit + 5 bootstrap EM refits, per tilt) | 136.3 | 2,522 |
| STAR-EM, K = 2 (EM fit + 5 bootstrap EM refits, per tilt) | 874.2 | 3,941 |
| Shared nuisance forests | 7.5 | 372 |

On HeartSteps, one tilt took 838 seconds for STAR-EM (with five bootstrap EM refits) and 114 seconds for STAR-DR. For the closed-form EM-cells model, EM matched direct BFGS at the same maximum (`table3d_EM_vs_direct_MLE.csv`):

| δ | Method | Iterations | Seconds | Log-likelihood |
|---|---|---|---|---|
| 0 | EM | 4 | 0.06 | −17,541.003 |
| 0 | BFGS | 157 | 1.53 | −17,541.003 |
| −1 | EM | 6 | 0.02 | −17,541.003 |
| −1 | BFGS | 178 | 2.05 | −17,541.003 |

The simulation ran as 430 Slurm array tasks across Anvil and Alpine; every replication's seed derives from `set.seed(100)` and its task number, so results do not depend on which cluster ran a task.

---

## Interpretation

- **When rewards may be MNAR, report a curve, not a number.** The data determine everything except δ; the analysis reports how the conclusion depends on it.
- **Use STAR-DR as the default.** It was near unbiased in every scenario with the right tilt, the only method robust to hidden activity states, and about eight times cheaper than STAR-EM.
- **Report STAR-EM as a check.** Its coverage stayed close to 95% throughout and it was less sensitive to a tilt of the wrong shape; when the two agree, the conclusion does not depend on the modelling route.
- **Always vary δ_A.** Prompt-dependent missingness was the costliest mistake in the simulation.
- **Show worst-case bounds.** They reveal how much of any conclusion rests on the sensitivity assumption.
- **In HeartSteps, precision, more than bias, limited the conclusions.**

---

## Limitations

- **One trial, one outcome, 37 participants,** so the HeartSteps intervals are wide and the application is mainly an illustration.
- **The simulation used 30% missingness,** about three times the real rate, and the learned generator produced shorter spells than the real data.
- **The linear-in-q tilt is one MNAR form;** scenario 4 tests one alternative.
- **STAR-DR's double robustness is argued, not formally proved.**
- **The K = 2 hidden-state EM** did not converge under a nonzero tilt and cannot be recommended without more work.
- **The framework needs a known behaviour policy,** so it applies to randomized designs such as MRTs.

---

## Reproducing the study

The pipeline ran on two clusters. Each Slurm array task writes one `sim_XXX.rds`; resubmitting a script skips finished tasks.

1. **Clone:**
   ```
   git clone https://github.com/SelormBuaka/STAR-mnar-ope.git
   ```
2. **Software:** R 4.4 with `data.table`, `ranger`, `rpart`, `FNN` and `ggplot2` (installed by the setup scripts).
3. **Run the stages in order** (set your allocation in each script's `#SBATCH -A` line):

| Step | Command (Anvil) | What it does |
|---|---|---|
| 1 | `bash slurm/anvil/00_setup.sh` | install R packages, download HeartSteps V1 (login node) |
| 2 | `sbatch slurm/anvil/01_prep.sh` | data, true policy values, generator checks → `prep.rds`, `tasks.csv` |
| 3 | `sbatch slurm/anvil/02_real.sh` | HeartSteps analysis over the full tilt grid |
| 4 | `sbatch slurm/anvil/03_pilot.sh` | timing pilot |
| 5 | `sbatch slurm/anvil/04_sim_small.sh` | scenarios 1–7 (tasks 1–280, 25 replications each) |
| 6 | `sbatch slurm/anvil/05_sim_big.sh` | scenario 8, N = 150 (tasks 281–430, 2 replications each) |
| 7 | `sbatch slurm/anvil/06_combine.sh` | all simulation tables and figures |

**Alpine** (used for scenario 8 and two unfinished scenario-7 tasks when the Anvil allocation ran low):

```
acompile --ntasks=2 --time=01:00:00
bash slurm/alpine/00_alpine_setup.sh      # then copy prep.rds and suggestions.csv to /scratch/alpine/$USER/starem
exit
module load slurm/alpine
sbatch slurm/alpine/07_alpine_hidden.sh
# copy the Anvil sim_*.rds files into the same folder, then:
sbatch slurm/alpine/08_alpine_combine.sh
```

Run notes: scenario-7 tasks (25 replications with STAR-EM at K = 1 and K = 2) took 5–7 hours each on Anvil; timed-out tasks were resubmitted with a longer `--time`. A scenario-8 task (2 replications, N = 150) took about 57 minutes on Alpine. The final combine read all 430 task files: 1,000 replications for scenarios 1–7 and 300 for scenario 8.

---

## Repository layout

| Path | Contents |
|---|---|
| `R/starem_anvil.R` | **all methods;** runs in four modes set by `STAR_MODE` (prep, real, sim, combine) |
| `slurm/anvil/` | Slurm scripts for Anvil (Purdue RCAC), the main run |
| `slurm/alpine/` | Slurm scripts for Alpine (CU Boulder, via RMACC) |
| `results/simulation/tables/` | simulation performance, bounds, convergence, compute cost (CSV) |
| `results/simulation/figures/` | bias and coverage figures |
| `results/heartsteps/tables/` | data description, estimates for every tilt, tipping points, bounds, EM diagnostics (CSV) |
| `results/heartsteps/figures/` | reward distribution, tipping-point curves |
| `paper/` | LaTeX source, figures and compiled PDF |
| `STAR_final_report.pdf` | the final report |

---

## How to cite

Citation metadata are in [`CITATION.cff`](CITATION.cff) (GitHub shows a "Cite this repository" button).

> Buaka, S. (2026). *STAR: A sensitivity-analysis framework for off-policy evaluation when mobile health rewards are missing not at random* [Computer software]. https://github.com/SelormBuaka/STAR-mnar-ope

---

## References

1. Boruvka, A., Almirall, D., Witkiewitz, K., & Murphy, S. A. (2018). Assessing time-varying causal effect moderation in mobile health. *Journal of the American Statistical Association*, 113(523), 1112–1121.
2. Chernozhukov, V., Chetverikov, D., Demirer, M., Duflo, E., Hansen, C., Newey, W., & Robins, J. (2018). Double/debiased machine learning for treatment and structural parameters. *The Econometrics Journal*, 21(1), C1–C68.
3. Dempster, A. P., Laird, N. M., & Rubin, D. B. (1977). Maximum likelihood from incomplete data via the EM algorithm. *Journal of the Royal Statistical Society: Series B*, 39(1), 1–38.
4. Follmann, D., & Wu, M. (1995). An approximate generalized linear model with random effects for informative missing data. *Biometrics*, 51(1), 151–168.
5. Gassiat, É., Cleynen, A., & Robin, S. (2016). Inference in finite state space non parametric hidden Markov models and applications. *Statistics and Computing*, 26(1–2), 61–71.
6. Horowitz, J. L., & Manski, C. F. (2000). Nonparametric analysis of randomized experiments with missing covariate and outcome data. *Journal of the American Statistical Association*, 95(449), 77–84.
7. Jiang, N., & Li, L. (2016). Doubly robust off-policy value evaluation for reinforcement learning. *Proceedings of the 33rd International Conference on Machine Learning* (PMLR 48, pp. 652–661).
8. Klasnja, P., Smith, S., Seewald, N. J., Lee, A., Hall, K., Luers, B., Hekler, E. B., & Murphy, S. A. (2019). Efficacy of contextually tailored suggestions for physical activity: A micro-randomized optimization trial of HeartSteps. *Annals of Behavioral Medicine*, 53(6), 573–582.
9. Le, H., Voloshin, C., & Yue, Y. (2019). Batch policy learning under constraints. *Proceedings of the 36th International Conference on Machine Learning* (PMLR 97, pp. 3703–3712).
10. Morris, T. P., White, I. R., & Crowther, M. J. (2019). Using simulation studies to evaluate statistical methods. *Statistics in Medicine*, 38(11), 2074–2102.
11. Nahum-Shani, I., Smith, S. N., Spring, B. J., Collins, L. M., Witkiewitz, K., Tewari, A., & Murphy, S. A. (2018). Just-in-time adaptive interventions (JITAIs) in mobile health: Key components and design principles for ongoing health behavior support. *Annals of Behavioral Medicine*, 52(6), 446–462.
12. Precup, D., Sutton, R. S., & Singh, S. (2000). Eligibility traces for off-policy policy evaluation. *Proceedings of the 17th International Conference on Machine Learning* (pp. 759–766).
13. Rubin, D. B. (1976). Inference and missing data. *Biometrika*, 63(3), 581–592.
14. Scharfstein, D. O., Rotnitzky, A., & Robins, J. M. (1999). Adjusting for nonignorable drop-out using semiparametric nonresponse models. *Journal of the American Statistical Association*, 94(448), 1096–1120.
15. Wang, H., Xu, Y., Lu, W., & Song, R. (2025). Off-policy evaluation under nonignorable missing data. *Proceedings of the 42nd International Conference on Machine Learning* (PMLR 267).
16. Webb, M. D. (2023). Reworking wild bootstrap-based inference for clustered errors. *Canadian Journal of Economics*, 56(3), 839–858.
17. Wei, Z., Qu, A., & Miao, R. (2026). Off-policy evaluation for missingness-aware policies in MDPs with rewards missing not at random. *Proceedings of the 43rd International Conference on Machine Learning* (PMLR 306).
18. Yu, J., & Qian, T. (2024). Doubly robust estimation of causal excursion effects in micro-randomized trials with missing longitudinal outcomes. arXiv:2411.10620.
19. Zhang, S., Dziak, J. J., Benson, L., Yap, J. R. T., Jones, D. R., Lam, C. Y., Potter, L. N., Wetter, D. W., & Nahum-Shani, I. (2025). Missing data in microrandomized trials: Challenges and opportunities. *Behavior Research Methods*, 57(12), Article 344.

Software: R packages `data.table`, `ranger`, `rpart`, `FNN` and `ggplot2`.

---

## Data use

HeartSteps V1 is distributed by its creators under CC BY 4.0 and is downloaded by the setup script from the original repository; it is not redistributed here. This repository contains only code, aggregate result tables and figures.

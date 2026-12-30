# Quantum State Identification under Noise

[Read the paper](identical_states/identical_states.pdf) · [LaTeX manuscript](identical_states/main.tex) · [Standalone sources](output/pdf/identity-paper-source.zip) · [Experiments and data](output/identity-experiments.zip)

A quantum state specifies the expectation value of every observable. The [introduction](identical_states/identical_states.pdf#page=1) asks when knowledge of a restricted set of expectations suffices to determine all the others. The [Bloch ball example](identical_states/identical_states.pdf#page=4) shows why exact identification can coexist with weak sensitivity.

## Reading the article

The main article runs through page 21. [Section I.A](identical_states/identical_states.pdf#page=2) lists the six theoretical contributions. Section II relates trace distance to the probabilities accessible to the apparatus. The [proof in Appendix B.9](identical_states/identical_states.pdf#page=32) characterizes linear sensitivity and gives bounds on the number of copies for known, strictly positive target outcome probabilities. Section III derives the response of a Bell pair. Sections IV and V address the choice of measurements at fixed and growing system size. The processor studies begin on page 14.

| Pages | Source |
| --- | --- |
| 1–2 | [Abstract, introduction and contributions](identical_states/report_guide.tex) |
| 3–8 | [State identity, geometry, spin correlations and detector noise](identical_states/report_states.tex) |
| 9–13 | [Optimal allocation, connectivity and scaling](identical_states/report_strategy.tex) |
| 14–17 | [IBM Torino measurements and calibration](identical_states/report_processor.tex) |
| 17–21 | [Physical layout and circuit simulations](identical_states/report_chips.tex) |
| 21 | [Discussion and Kingston experiment](identical_states/report_conclusion.tex) |
| 22–63 | [Mathematical notation](identical_states/report_definitions.tex), [state space geometry](identical_states/state_geometry.tex) and [experimental methods](identical_states/report_methods.tex) |
| 64–67 | [Kingston placements, signed phase response, four-qubit controls and hardware protocol](identical_states/kingston.tex) |

The [state on page 10](identical_states/identical_states.pdf#page=10) illustrates a correlation invisible in any smaller group of spins. The [calculation on page 18](identical_states/identical_states.pdf#page=18) shows how readout errors weaken its signal. The [simulation on pages 19–20](identical_states/identical_states.pdf#page=19) rotates the four-spin version of this state to distribute the change over 81 correlations.

The [50-trial illustration](identical_states/figures/graph_counting.png) uses assumed disagreement probabilities. The [calculation](identical_states/experiments/plot_counting.py) needs no processor access. The Torino measurements and the simulations are described separately.

## Two faults at the same distance

Pages 6–7 compare two tests of a Bell source. Under the illustrative response probabilities 0.04 and 0.94, the minimum numbers of trials are 41 for a specified 15% replacement and 3,569 to detect every departure at trace distance at least 0.15 using only XX and ZZ parity. Both figures allow 5% false alarms and require at least 90% detection. The exact general guarantee allows independent random choices of axis and a randomized decision at the threshold. These are mathematical counts for a common known parity channel.

[Derivations](identical_states/bell_information.tex) · [Qiskit and numerical checks](identical_states/experiments/bell_resolution.py) · [Exact counts](identical_states/data/bell_resolution.csv) · [Conditional radii](identical_states/data/bell_radius.csv) · [Figure](identical_states/figures/graph_resolution.png)

The three-setting extension in Appendix B.8 keeps both bits of each local reading and assumes known, invertible classical noise with all transition probabilities positive. The calculation on page 16 makes a separate assumption that the Torino response intervals apply to every input through ideal parity alone. Two preparation commands cannot verify that assumption. No new processor jobs were submitted.

## What is optimal?

- [The limit of identification](identical_states/identification_limits.tex) is the largest change that gives exactly the same observable probabilities as a correct source under the allowed calibrations. Above that limit one can optimize how quickly missed detections become rare.
- [The cost of a reference](identical_states/calibration_cost.tex) gives a balanced local design for stable, unknown additive offsets. [The graph result](identical_states/noisy_rate.tex) gives a linear program for the small-gap rate. On a uniformly noisy bipartite graph a maximum matching suffices for that rate.
- [The fixed-error analysis](identical_states/graph_model.tex) asks for the minimum budget at fixed false alarm and miss probabilities as the register grows. An edge can improve one objective while remaining unused by the optimizer of the other.

## IBM evidence

We reanalyzed [published IBM Torino counts](https://github.com/ramkrip/qubitbellchsh/tree/9a9f0f62118006b32767882374d22331c58180e8). At a 15% Bell mixing fraction, 5% false alarms and 90% detection, the fitted model gives the following exact minimum candidate budgets, even allowing adaptive selection of XX or ZZ parity measurements within the chosen pair.

| Sites | XX only | ZZ only | Minimum |
| --- | ---: | ---: | ---: |
| 12, 18 | 47 | 48 | 47 |
| 80, 92 | 52 | 50 | 50 |
| 87, 88 | 139 | 253 | 139 |

![Processor repeats for the fitted parity tests](identical_states/figures/graph_repeats.png)

The endpoint preparations were recorded 20 days apart. These are conditional mathematical budgets. The measurements do not establish a stable detector or reveal the actual input density matrices. The held-out analysis uses retrospective replay. A separate simulation of the entire circuit used 459,776 shots. No new live jobs were submitted.

[Finite test and hardware analysis](identical_states/report_methods.tex) · [Derived processor counts](identical_states/data/torino_parities.csv) · [Calibration and decisions](identical_states/data/torino_tests.csv) · [New Qiskit runner](identical_states/experiments/ibm_identity.py) · [Saved simulation results](identical_states/data/torino_aer/rates.json) · [Finite four-qubit bounds](identical_states/data/noise_menu.csv)

![Different partner choices on copies of a four-qubit state](identical_states/figures/graph_choices.png)

## Fixed-error copy bounds

For a uniformly mixed target, ideal measurements, constant error probabilities and trace distance gap δ up to 0.15, the draft derives the following asymptotic orders. Each cost in the table is divided by δ squared. Here n is the number of qubits and the fixed-pair row assumes even n.

| Allowed measurements within one copy | Copy cost factor |
| --- | --- |
| Separate sites, including general local detectors | 28^(n/2) |
| Fixed disjoint pairs with separate readings also allowed | 376^(n/4) |
| One layer of pairs on a complete graph | 4^n |
| One layer on any family with bounded maximum degree | At least 4^n times an exponential penalty |

The proof proposes an optimization over the legal matchings of any chip. A second result gives the exponential base for each uniform pair gain on the complete graph. The design criterion favors separate readings when the gain is at most √29/9. This is a threshold in a depolarization model. It is not a direct threshold on a reported backend error.

[Motivation and prior approaches](identical_states/report_states.tex) · [Strategy](identical_states/report_strategy.tex) · [Model](identical_states/graph_model.tex) · [Rates](identical_states/graph_rates.tex) · [Upper and lower bounds](identical_states/graph_proof.tex) · [Connectivity proof](identical_states/graph_topology.tex) · [Literature and open questions](identical_states/literature.md)

## Simulated general state changes

On the middle Torino path the four-qubit spread change was detected in 33.65% of simulated trials with separate sites, 88.60% with fixed pairs, and 88.90% when changing partners was allowed. All use 32,768 copies and a score that combines distinct runs. Fixed partners accounted for nearly all the observed improvement on this short path. The 0.30 point difference between pairing plans is smaller than the sampling uncertainty. These four-qubit trials use a simulator.

![Simulated detection of a spread change on Sherbrooke and Torino](identical_states/figures/graph_aer.png)

[Studies](identical_states/report_chips.tex) · [Statistical score](identical_states/graph_estimator.tex) · [Connectivity graphs](identical_states/connectivity.tex) · [Original overlap measurements](identical_states/earlier.tex) · [Circuit results](identical_states/data/graph_aer_trials.csv) · [Design costs](identical_states/data/graph_paths.csv) · [Complete graphs](identical_states/data/graph_dense.csv)

The mathematical argument awaits independent review. Empirical checks test the implementation, finite examples and numerical certificates. They cannot certify a new asymptotic result or establish priority.

## Reproducing the noisy identification study

The main analyses run offline using the pinned environment in requirements.txt. The original environment used Python 3.14.4, Qiskit 2.6.3, Qiskit Aer 0.18.4 and Qiskit IBM Runtime 0.53.0. Start in the project or extracted archive root.

```bash
python3.14 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
.venv/bin/python identical_states/experiments/validate_noise.py
```

The validator reads the included records without regenerating them. To regenerate the derived tables and figures use the commands below. They overwrite the respective outputs in identical_states/data and identical_states/figures.

```bash
.venv/bin/python identical_states/experiments/plot_counting.py
.venv/bin/python identical_states/experiments/noisy_identity.py
.venv/bin/python identical_states/experiments/bell_resolution.py
.venv/bin/python identical_states/experiments/reference_budget.py
.venv/bin/python identical_states/experiments/noisy_design.py
.venv/bin/python identical_states/experiments/plot_noise.py
.venv/bin/python identical_states/experiments/validate_noise.py
```

### Processor data and calibration

The two source CSVs belong to the [Pal et al. public hardware dataset](https://github.com/ramkrip/qubitbellchsh/tree/9a9f0f62118006b32767882374d22331c58180e8). Their [paper on preparation nonstationarity](https://arxiv.org/abs/2601.08290) discusses why stability matters. We used only the overlaps of physical pairs in bell_counts_torino.csv and psi_minus_bell_counts_torino_new.csv and only XX and ZZ. The derived table torino_parities.csv contains the total shots and sum of the 01 and 10 counts in each of 60 processor records. The labels 0 and 1 denote the Phi+ and Psi− commands. An optional provenance check is available if you have the [pinned original archive](https://codeload.github.com/ramkrip/qubitbellchsh/zip/9a9f0f62118006b32767882374d22331c58180e8).

```bash
.venv/bin/python identical_states/experiments/noisy_identity.py --check-archive /path/to/original.zip
```

- torino_intervals.csv includes twelve exact binomial calibration intervals from repeats 0–2. The last two repeats are used separately for validation. Each family uses tail probability 0.05/24. The dates of the two labels differ by 20 days. The model assumes stable conditional responses.
- torino_tests.csv records rejection thresholds, boundary randomization, exact budgets and the comparison with a hypothetical or physical stronger detector. A chosen value of 1 indicates the selected fixed axis per pair. The lower and upper counts agree at the tested gap. Calibration shots are excluded. Null and mixture replay averages use disjoint draws within a hypothetical trial. They are conditional on existing records and do not represent new QPU trials.
- torino_curves.csv gives worst-case detection for each axis at budgets 1 through 300. torino_reference.csv separately examines a fresh reference, using repeat 3 for the reference bank and repeat 4 for the candidate. The finite reference power bound permits a conservative combination of nuisance endpoints. No trajectory or stationarity assumption can be verified from resampling alone.

### Graph and detector optimization

- noise_paths.csv and noise_weights.csv give the optimized smallest information, a dual upper bound and matching weights for 60 ideal or heterogeneous path instances. The alternative design minimizes the fixed-error criterion W. A matching lists zero-based positions in the path.
- noise_menu.csv gives the best worst-case relative entropy for 510 specified alternatives, and separate necessary and sufficient budgets at 5% false alarms and 90% detection. It uses the included graph_aer_fits.csv, with all 16 outcomes at every one of the 171 settings. The numerical upper bound uses the dual distribution in noise_alternatives.csv. Word indices are base four in I,X,Y,Z order. Signs distinguish the two changes per word.
- noise_schedule.csv gives fractions for the exponent and separate integer shots for the finite affinity guarantee. Each setting lists blocks in physical path order. The number following each block is 0, 1 or 2 for the axis or Bell rotation. The finite rule rejects when any log likelihood ratio of an alternative versus the target reaches log(1020). These bounds condition on the fitted model and do not cover every trace-distance alternative.

### Independent two-stage simulation

The saved folder identical_states/data/torino_aer contains a complete independent local simulation with the February 2025 FakeTorino model, including preparation gates. It includes compiled circuits, ordered shot strings, budgets, decisions and simultaneous intervals. Regenerate in a new directory with the command below. It can take several minutes.

```bash
.venv/bin/python identical_states/experiments/ibm_identity.py --output tmp/torino-replication --trials 512
```

### Kingston simulations and hardware protocol

The Kingston study uses the 15 April 2026 snapshot in Qiskit IBM Runtime 0.53.0. All of its results were obtained offline. The archived Torino command test and the Sherbrooke and Torino layout results keep their original calibrations. The new scripts write only files with the `kingston_` prefix.

Run the following from the project root after installing the pinned requirements. The first Python command checks the saved results. The other two regenerate the Kingston data and figures.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
.venv/bin/python identical_states/experiments/validate_kingston.py
.venv/bin/python identical_states/experiments/kingston.py
.venv/bin/python identical_states/experiments/plot_kingston.py
```

- [Placements](identical_states/data/kingston_layouts.csv) list pairs, short paths and ten-site paths. The [map](identical_states/figures/kingston_map.png) highlights the six disjoint short placements. Ten-site paths are ranked separately and can overlap. [Design calculations](identical_states/data/kingston_paths.csv) use their prefixes and the same planning approximation as the original study.
- [Phase means](identical_states/data/kingston_phase_means.csv) are exact Aer predictions for 195 circuits. We included 0.8 radians in addition to the initial 11-angle grid to match the team's proposed phase settings. [Fitted coefficients](identical_states/data/kingston_harmonics.csv) use signed angles. [Signal uncertainties](identical_states/data/kingston_phase.csv) follow from independent sign measurements, with the same zero-phase reference reused across contrasts. These are predicted uncertainties at two budgets.
- [Four-site results](identical_states/data/kingston_trials.csv) use the full detector model and the estimator in Appendix K. Read `pair_rate` for Table N.1, including the separate schedule. This column refers to products of distinct trials. The `rate` column uses the independent halves. Each schedule has 3,999 calibration experiments and 2,000 tests per case. The 16 additional orientations are in [kingston_rotations.csv](identical_states/data/kingston_rotations.csv). Streams use the original seed and indices 1000 through 1014.
- The high path contains an SX error entry of 1.0 on site 131. Two follow-up simulations examine sensitivity to this entry. The first removes only the SX noise channel at that site and refits the response and threshold. The second excludes sites with unit SX error before selecting an alternate path. Neither is a measurement of the physical gate.

### Prospective IBM Runtime jobs

The [team experiments](team/README.md) support a proposed replication on `ibm_kingston`. Review live calibration and the compiled circuits before selecting sites. The archived Torino pairs and shot counts do not transfer. The phase script's default schedule uses 458,752 shots on one pair. Retain the raw signed counts to test the odd part of XX as described in Appendix N.2. The even contrast alone cannot determine the linear response.

The [block check](team/block_check.py) compares joint and separate responses. The [command test](team/command_test.py) draws fresh labels, uses separate calibration and validation records, and groups equal shot counts. Its local practice mode still uses the historical Torino simulator. A change of preparation command does not establish the trace distance of the physical output. Hardware runs require explicit submission, consume QPU time and may incur charges. Save job IDs and times and compare reference batches across the run. No Kingston hardware results are included in this edition.

## Reproduce the connectivity study

Use Python 3.14.4 with the pinned versions in requirements.txt. The local environment uses Qiskit 2.6.3, Aer 0.18.4 and IBM Runtime 0.53.0. No QPU access or credentials are used. On a fresh Linux machine create the environment with these commands.

```bash
python3.14 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
```

Run from the root directory. The graph validator leaves all data unchanged. Generation commands replace the corresponding study data and plots.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
.venv/bin/python identical_states/experiments/graph_design.py
.venv/bin/python identical_states/experiments/graph_aer.py
.venv/bin/python identical_states/experiments/validate_graph.py
.venv/bin/python identical_states/experiments/plot_graph.py
```

The graph programs use the included chip_nodes.csv, chip_edges.csv and chip_paths.csv, all from the 26 February 2025 snapshots. They also import shared project modules from identical_states/experiments. Keep that directory intact. The Qiskit program reconstructs block responses and verifies 171 settings on each of six four-site regions using a separate, joint four-qubit density-matrix run.

### Reading the outputs

All study CSVs are in identical_states/data. The term “fixed” in the plan column means that each wire always has the same allowed partner. All three plans are fully scheduled in advance.

- graph_paths.csv and graph_weights.csv record all 60 regional optimizations and their matching fractions. Edge numbers in the weights are zero-based positions along the listed physical path. An empty matching uses separate axes. The proxy uses readout and gate error scalars only for planning. It does not model the complete hardware response.
- graph_dense.csv records 110 symmetric complete-graph designs through 128 sites. These are computations of the variance criterion reduced by permutation symmetry. The probabilities column is ordered from zero pairs up to a perfect matching. The certificate column is the ratio of a feasible design cost to its numerical dual lower bound. The simple column evaluates a separate 50–50 mixture of perfect matchings and matchings leaving two sites single, for comparison.
- graph_aer_fits.csv stores the outcome-by-Pauli response matrix flattened by rows. Outcomes are in binary order with the first listed site most significant. Pauli columns are lexicographic in I, X, Y, Z order, with the identity first. The rotation index k picks X, Y, Z at a single site or one of three local Clifford cycles on a Bell pair. graph_aer_checks.csv compares these product fits with full four-wire simulations.
- graph_aer_trials.csv has 216 summaries for 54 designs at two copy budgets. Every design has 3,999 null experiments used to generate cutoffs plus 2,000 independent trials per case. The pair_rate column is the primary distinct-pair score. The rate column uses two independent halves of the same observations. Each is a fraction. The null lines estimate false alarms. Different plans use independent records. W on this table is the Frobenius norm of the inverse fitted information per copy and need not equal the planning proxy.
- graph_rotations.csv has 16 additional orientations on every snapshot path and plan at 32,768 copies. Each row summarizes 125 trials. The 16 orientations are shared across designs. All states are fixed throughout each experiment.
- The seed is 241219 with keys 820 for score simulations, 821 for the 16 independent rotations and 516 for the rotation used in the joint circuit check. The scripts model an input supplied to the analyzer. The calibration uses exact simulator probabilities, and the copy counts exclude calibration overhead.

The theorem covers a single layer on a graph under site and pair depolarization. Arbitrary known targets have an upper bound. Matching lower bounds have additional hypotheses on their spectra and the gap. The Aer data include more general measurement imperfections. They evaluate specific alternatives with model-calibrated thresholds and do not validate the theorem by themselves.

## Build the manuscript

Use TeX Live with latexmk, BibTeX, newtxtext, Source Sans Pro, TikZ, Qcircuit and the packages in [main.tex](identical_states/main.tex).

```bash
cd identical_states
latexmk -pdf -halt-on-error -jobname=identical_states main.tex
```

The paper includes the rendered plots. If you change the simulation settings, review the numerical examples and tables in the text before rebuilding.

## Archived version 9

The [previous report](identical_states/archive/paper-v9.pdf) and [LaTeX sources](identical_states/archive/paper-v9-source.zip) preserve the 81-page version with the longer worked examples and glossary. The article uses the same experimental records and simulation results.

## Archived version 8

The [earlier teaching report](identical_states/archive/paper-v8.pdf), [sources](identical_states/archive/paper-v8-source.zip) and [experiment package](identical_states/archive/paper-v8-experiments.zip) preserve the version before the extended analysis of coherent faults, two parity checks and additional product bases.

## Archived version 7

The [previous paper](identical_states/archive/paper-v7.pdf), [LaTeX sources](identical_states/archive/paper-v7-source.zip) and [experiment package](identical_states/archive/paper-v7-experiments.zip) preserve the manuscript immediately before the beginner's report. The underlying studies are unchanged.

## Archived version 6

The previous [manuscript](identical_states/archive/paper-v6.pdf), [source files](identical_states/archive/paper-v6-source.zip) and [code with data](identical_states/archive/paper-v6-experiments.zip) preserve the version on a subsequent one-bit calculation. The current paper focuses on distinguishability, uncertain calibration and optimal measurements.

## Previous connectivity manuscript

The [version 5 paper](identical_states/archive/paper-v5.pdf), [LaTeX source](identical_states/archive/paper-v5-source.zip) and [experiments](identical_states/archive/paper-v5-experiments.zip) preserve the draft before the energy example and the one-bit corollary. Its numerical results are unchanged.

## Companion study on local axes

The previous [25-page paper](identical_states/archive/paper-v4.pdf), its [complete source](identical_states/archive/paper-v4-source.zip) and [original experiment package](identical_states/archive/paper-v4-experiments.zip) are preserved. The sections below describe version 4 and then the earlier archives. The current manuscript uses the same motivation and extends the analysis to changing partner graphs.

A source can change enough to alter the probability of a later event by 15 percentage points while every measured correlation changes by very little. How should a laboratory use a fixed list of local measurements to detect that possibility?

The new study follows one change as it spreads from a single correlation to 243 on five qubits. The earlier rule checks individual signs. Its detection probability falls from 74.18% to 5.19% at the same distance and budget. A stronger comparison keeps every bit of the same records and uses all distinct pairs of runs. Across 20 independent threshold calibrations, pooling across compatible bases raised detection from 89.61% to 95.165%, a gain of 5.555 percentage points (approximate 95% interval 5.14 to 5.97). The corresponding false alarm rates were 5.055% and 4.925%. These estimates use ideal detectors and 245,520 copies per experiment.

![Five full-record tests on the same simulated experiments](identical_states/figures/pooled_comparison.png)

### What the theoretical result covers

The draft derives matching asymptotic copy bounds of order 28 to the power n/2 divided by the squared trace-distance gap for fixed local Pauli bases, ideal detectors and the uniformly mixed target at gaps up to 0.15. The test handles arbitrary known targets with a sufficient budget. Matching lower bounds have extra conditions on the spectrum, noise and distance. The analysis allows all processing of the measured bits. Fresh random schedules, adaptive settings and measurements acting jointly on several copies have different limits. The proof is a research proposal awaiting independent review. The [literature notes](identical_states/literature.md) separate established methods from proposed results.

| Question | Paper source |
| --- | --- |
| What should equality testing protect against? | [Problem and contributions](identical_states/problem.tex) |
| Why can comparison, verification or tomography miss the point of a test? | [Earlier approaches and circuits](identical_states/measurement_choices.tex) |
| How can a change hide, and which observations should be combined? | [Counterexample and test](identical_states/pooling.tex) |
| What can any fixed list of measurements achieve? | [Bounds and allocation](identical_states/guarantees.tex) and [proofs](identical_states/pooling_proofs.tex) |
| Does the gain persist across calibrations, chip regions and target states? | [Four studies](identical_states/studies.tex) and [uncertain calibration](identical_states/limits.tex) |
| What do the real chip graphs and original measurements look like? | [Connectivity](identical_states/connectivity.tex) and [original experiment](identical_states/earlier.tex) |

### What changes on a chip

On the Torino middle path the first four candidate sites benefit from reading a neighboring qubit. Detection of the spread change rises from 35.65% to 72.65% under the five-qubit snapshot model. On several paths the two policies choose the same detectors. The axis gains on a given site are similar enough that the rounded equal allocations come within 0.043% of the optimal continuous variance criterion across the IBM models. The separate stress test deliberately increases the differences between axes. These are local simulations.

![Simulated five-qubit detection on six paths](identical_states/figures/pooled_layout.png)

[Simulation](identical_states/experiments/pooling.py) · [Repeated calibration](identical_states/experiments/recalibrate_pooling.py) · [Checks](identical_states/experiments/validate_pooling.py) · [Plots](identical_states/experiments/plot_pooling.py) · [Main results](identical_states/data/pooled_trials.csv) · [Recalibration](identical_states/data/pooled_recalibration.csv) · [Layouts](identical_states/data/pooled_layouts.csv)

## Reproduce the fixed-schedule study

The working environment uses Python 3.14.4, Qiskit 2.6.3, Qiskit Aer 0.18.4 and IBM Runtime 0.53.0. The scripts run locally with no IBM account. They use archived fake backend models from 26 February 2025. The candidate enters at the analyzer. Calibration is exact within the simulated model. Drift, crosstalk, leakage, added idle times and errors from preparing the candidate are outside this experiment.

On a fresh Linux checkout, install the pinned environment from the root folder. The workspace already has a working `.venv`.

```bash
python3.14 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
```

To check the included results, run the validation script directly. To regenerate the studies, run the following sequence from the root folder. The generation commands replace the respective study CSVs and plots. Set fewer workers for the main simulation on machines with limited memory.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
.venv/bin/python identical_states/experiments/pooling.py --workers 4
.venv/bin/python identical_states/experiments/recalibrate_pooling.py
.venv/bin/python identical_states/experiments/validate_pooling.py
.venv/bin/python identical_states/experiments/plot_pooling.py
```

The cached inputs are `chip_paths.csv`, `reference_bit_response.csv` and `relay_response.csv` under `identical_states/data`. To refresh the Qiskit detector fits, run `reference_bit.py` and then `relay.py` in the same environment before regenerating the study. These also update their earlier experiment outputs. For an independent check, the validation script compiles joint four-wire circuits on both middle paths and compares entire probability distributions, including the classical coin used to remove readout offsets.

### Reading the data

- `distributed_exact.csv` gives the exact binomial rejection probability for the earlier individual checks. The integer `tilted` counts the rotated sites. Each nonzero discrepancy is spread equally over 3 to that power products.
- `pooled_trials.csv` has 58 designs, each with an independent set of 3,999 target experiments used to set cutoffs. Each of the 240 rows summarizes 2,000 additional experiments. Rates are fractions. The `null` rows check false alarms. The `tilt0` case has a single changed product. The `tiltN` case for N qubits spreads the change across all full products. The `multi` case uses the independently rotated state in `pooled_directions.csv`.
- In this table `peak` takes the largest standardized discrepancy, `within` and `split` use two independent halves, and `within_pairs` and `all_pairs` use distinct pairs of runs. The first member of each pair of columns works within bases. The second pools compatible bases first. The `combined` rule gives each of `peak` and `all_pairs` a 2.5% false alarm allowance. The `paired_se` column compares `all_pairs` with `within` and `pooling_se` compares it with `within_pairs` conditional on the thresholds.
- `pooled_recalibration.csv` contains 20 independent repetitions of the five-qubit full-record comparison, with 3,999 new threshold experiments, 1,000 null and 1,000 spread trials each. The gain columns are paired differences. The approximate 95% intervals use a Student t multiplier over the 20 independent panels.
- `pooled_layouts.csv` reports 720 schedules by size, model, placement, detector policy and allocation. The local gains are listed in path order with X, Y, Z at each site. The ratio compares the rounded design criterion with the optimum over continuous fractions. Detector selection uses the larger calibrated gain on each site and axis. Both detector options use the same candidate sites.
- Pseudorandom streams use seed 241219 with separate keys 515 for experiment draws, 516 for random orientations and 517 for repeated calibrations. Different designs use separate trials. All scoring rules within one design and case share the same simulated observations.

The main table in the paper uses job 9. Jobs 0–9 cover the ideal size sweep, 10–33 the snapshot study, 34–39 deliberately unequal axis gains, 40–47 isolated error sources and 48–57 the Bell examples. The QR rotation is a single fixed draw per size. The simulated alternatives are examples and do not certify power against every possible change.

## Archived work

The [54-page version 3](identical_states/archive/paper-v3.pdf), [its source package](identical_states/archive/paper-v3-source.zip) and [its code and data](identical_states/archive/paper-v3-experiments.zip) preserve the earlier studies. The one-bit reference, hybrid measurement, grouped Bell counts and batch-replacement analysis address different experimental assumptions. The remaining sections below describe version 3 and use its theorem and study numbers.

The [original experiment](identical_states/phase1/) retains all five supplied files. The original scripts and raw trials were unavailable. The archive preserves the [earlier study](identical_states/archive/study.pdf) with its [source](identical_states/archive/study-source.zip), the [first paper draft](identical_states/archive/paper-v1.pdf) with its [source](identical_states/archive/paper-v1-source.zip) and the [43-page draft](identical_states/archive/paper-v2.pdf) with its [source](identical_states/archive/paper-v2-source.zip).

## Version 3 paper structure

| Part | Question | Source |
| --- | --- | --- |
| Problem and motivation | How much could a change in the source affect a later experiment? Why might we miss it? | [Introduction](identical_states/introduction.tex) |
| Earlier approaches | Why reconstruct a state, check a few properties, compare copies directly or measure them separately? Where can each strategy fail? | [Prior work](identical_states/approaches.tex) |
| What the evidence establishes | When does recognizing one target require enough information to reconstruct the whole state? | [Comparison of strategies](identical_states/perspective.tex) |
| Proposed test | Which changes are still visible in the recorded bits? How can we allow for one unreliable batch? | [Theory and example](identical_states/proposal.tex) |
| The reference source | Can a single bit about how the reference was made recover otherwise invisible changes? | [Examples](identical_states/reference.tex) and [proofs](identical_states/reference_proofs.tex) |
| Experimental design | How are shots, physical qubits and noise channels assigned? | [Methods](identical_states/design.tex) |
| Study I | How do sampling error and routing affect overlap estimation? | [Overlap](identical_states/baseline.tex) |
| Study II | Which designs detect population and coherence changes? | [Bell mixtures](identical_states/findings.tex) |
| Study III | How do hardware layout and register size affect detection? | [Register size](identical_states/scaling.tex) |
| Study IV | How should we allocate runs and which detector should read the answer? | [Preparation and readout](identical_states/reference_study.tex) |
| Discussion and conclusion | What carries over to hardware and what still needs validation? | [Discussion](identical_states/discussion.tex) |

The appendices contain [circuits and individual results](identical_states/methods.tex), [chip graphs](identical_states/connectivity.tex), [routing and variance calculations](identical_states/analysis.tex), [additional distance bounds](identical_states/bounds.tex) and [proofs for the identity test](identical_states/theory.tex).

The [shot-budget calculation](identical_states/experiments/power_budgets.py) reproduces the comparison in “How conservative is the shot guarantee?” using the saved responses. Its [data](identical_states/data/power_budgets.csv) cover nine linear designs including the repeated local control, each under four noise profiles. The uniform bound applies to any Bell population change at trace distance at least 0.15. The fixed bound uses the specific change in Table 1. The observed value is the first tested budget with at least 90% empirical detection after masking one block.

## What the same four bits tell us

Each Bell pair has a label with a letter and a sign. In the paper's example, comparing two independent draws from the target gives 39 matching labels per 100 comparisons on average. Replacing one source with the candidate also gives 39 matches. What changed is how the other 61 comparisons split among three kinds of disagreement.

![Expected matches and the three kinds of disagreement](identical_states/figures/bell_counts.png)

The [Qiskit experiment](identical_states/experiments/same_records.py) applies three rules to the very same simulated records. It compares the usual SWAP sign, a count of matches alone and the four separate counts. The first two have the same ideal mean for these mixtures, although they score individual runs differently. At 30,240 runs, keeping the four counts detected this change in 1,983 of 2,000 trials on the Sherbrooke model and 1,917 on Torino. The SWAP sign detected it in zero trials on either model. These are local simulations using archived calibrations. A target that draws all four labels uniformly hides every change in their probabilities from this comparison.

The [detection plot](identical_states/figures/same_records.png) uses the [trial summaries](identical_states/data/same_records.csv). The [outcome probabilities](identical_states/data/same_records_laws.csv) include all 16 bit strings per placement and the four category probabilities. The [compiled circuits](identical_states/data/same_records_circuits.csv) cover all ordered pairs of input labels.

## When the reference hides the change

Suppose a source sends a random zero or one. If we compare it with an unknown bit, the two will agree half the time whatever the unknown source does. If the reference source also records its coin toss, we can use agreement or disagreement to recover the unknown bit. The reference looks exactly the same to anyone who receives only the qubit.

Theorem 5 extends this argument to any known quantum target. It requires control of which two states the reference source mixes and access to the bit identifying the chosen preparation. It concerns ideal outcome probabilities. A rare preparation or a weak measurement can make the finite experiment expensive. Theorem 6 gives a schedule that protects the weakest direction for a uniformly mixed target and a specified noise model. It optimizes the separation of outcome distributions. The actual detection rates below use a separate binomial calculation.

![Lowest detection rate across Pauli changes on high-score chip paths](identical_states/figures/reference_bit.png)

The [one-bit experiment](identical_states/experiments/reference_bit.py) compares the same parity with and without the reference bit, as well as direct measurements on the candidate sites. For each size from one to five qubits it uses 240 times the number of nonidentity Pauli products in total runs. Each alternative changes just one product mean by 0.30, at trace distance 0.15. The input is supplied at the analyzer. Reference gates and measurement are noisy. The null response is assumed known, with no corrupted batch. These costs differ from the two-sample studies.

At fixed budget, weighting improved the lowest detection rate in all 30 snapshot comparisons for the one-bit test. Average detection fell in 14. The direct weighted control beat the one-bit test in 26. The four exceptions led to the [neighbor control](identical_states/experiments/relay.py). On the three-qubit middle Torino path, the lowest rate was 45.49% with direct readout, 48.66% with the bit and 78.87% using the neighboring detectors. The follow-up selects a detector from the calibration for each site and axis before testing. Selection beat the one-bit test in all 30 comparisons on these archived calibrations. It still needs evaluation on independent calibrations.

- [One-bit summaries](identical_states/data/reference_bit.csv), [compiled circuits](identical_states/data/reference_bit_circuits.csv) and [single-pair responses](identical_states/data/reference_bit_response.csv) cover all four noise models. [Per-axis results](identical_states/data/reference_bit_axes.csv) include all cases through three qubits and the snapshot cases with no recording error at four and five.
- [Neighbor summaries](identical_states/data/relay.csv), [circuits](identical_states/data/relay_circuits.csv) and [choice of detector](identical_states/data/relay_response.csv) describe the exploratory control. The [validation program](identical_states/experiments/validate_reference.py) checks the original target, exact binomial calculations and a full four-wire simulation with an entangled candidate.

## Chip layout, noise and register size

![Coupling maps and selected paths for the Sherbrooke and Torino snapshots](identical_states/figures/chip_maps.png)

The size sweeps use two archived IBM chip models. [Sherbrooke](https://quantum.cloud.ibm.com/docs/en/api/qiskit-ibm-runtime/fake-provider-fake-sherbrooke) has 127 sites and ECR gates. [Torino](https://quantum.cloud.ibm.com/docs/en/api/qiskit-ibm-runtime/fake-provider-fake-torino) has 133 sites and CZ gates. The chip maps show the selected ten-site paths. The actual circuit response uses each physical gate channel and the assignment error on the final measured wire.

### Full qubit connectivity graphs

Appendix B labels every physical qubit and lists the paths in circuit order. The node colors show readout error. Dashed orange links fail the study's noise screen. Each Sherbrooke arrow follows the operand order of a native ECR gate. Torino lists CZ in both orders on each link.

| Chip | Zoomable map | Image | Links before → after screening | Maximum disjoint pairs before → after |
| --- | --- | --- | --- | --- |
| Sherbrooke | [SVG](identical_states/figures/sherbrooke_connectivity.svg) · [PDF](identical_states/figures/sherbrooke_connectivity.pdf) | [PNG](identical_states/figures/sherbrooke_connectivity.png) | 144 → 134 | 54 → 52 |
| Torino | [SVG](identical_states/figures/torino_connectivity.svg) · [PDF](identical_states/figures/torino_connectivity.pdf) | [PNG](identical_states/figures/torino_connectivity.png) | 150 → 139 | 56 → 53 |

The [graph calculations](identical_states/experiments/connectivity.py) check all selected paths and save [matching and vertex cover certificates](identical_states/data/connectivity.csv) along with component sizes, diameters and degree counts. Every matching has as many disjoint links as there are sites in its cover. This proves the maximum number of pairs allowed by the graph in one layer. Control electronics, crosstalk or input preparation could impose further limits.

### Experiments by register size

| Question | Qubits per register | Matched condition | Results |
| --- | --- | --- | --- |
| When do shadows beat routed SWAP? | 1–5 | Product overlap 0.25 | [Plot](identical_states/figures/overlap_size.png) · [RMSE coefficients and crossings](identical_states/data/overlap_scaling.csv) |
| Can routing improve with the inputs fixed? | 1–5 | Same starting wires and product rotations | [Plot](identical_states/figures/routing_control.png) · [Interleaved circuits and RMSE](identical_states/data/routing_control.csv) |
| What if the change spans the register? | 2–10 | GHZ phase mixture at trace distance 0.15 | [Plot](identical_states/figures/ghz_power.png) · [Power and false alarms](identical_states/data/ghz_scaling.csv) |
| Can each Study II test find one changed pair? | 2, 4, 6, 8, 10, 12 | One of up to six independent pairs changes, trace distance 0.15 | [Plot](identical_states/figures/pair_power.png) · [Location summary](identical_states/data/pair_summary.csv) |

![Detecting the whole-register phase change at 3,780 executions](identical_states/figures/ghz_power.png)

The [placement code](identical_states/experiments/chip.py) screens links with reported gate error at least 15% and sites with readout error at least 25%. A path score sums a readout error per site and the smaller available native error per link. We choose the minimum, median and 90th percentile scores (`low`, `middle`, `high`). Paths start at their lower numbered endpoint. Shorter global circuits use prefixes. Scores are selection heuristics and can rank shorter circuits differently. The data includes [sites](identical_states/data/chip_nodes.csv), [directed links](identical_states/data/chip_edges.csv), [global paths](identical_states/data/chip_paths.csv), [pair paths](identical_states/data/pair_paths.csv) and [compiled pair circuits](identical_states/data/pair_circuits.csv).

Each GHZ batch compares two independent samples on one layout. The program sums binomial tails for the probability of rejecting in at least two of three batches. The Bell study instead combines simulated records from disjoint five-site regions, one per pair, using the same setting in parallel. It adjusts the threshold for the number of pairs. The [per-position data](identical_states/data/pair_scaling.csv) uses zero-based pair indices. These trials reuse unchanged pair records across sizes and locations. Null rates repeat across changed locations. Pairwise scans can miss correlations across pairs.

### Mathematical checks

Appendices C and D derive the graph limits, routing costs, shadow variance, GHZ shot budgets and trace-distance bounds. The [routing experiment](identical_states/experiments/routing_analysis.py) alternates the registers after preparation using the minimum number of neighbor swaps on a line. With five qubits per register the circuit used 35 native two-qubit gates, compared with 95 for basic routing and five for pairs placed together at the start. At 10,000 executions, interleaving improved snapshot RMSE in 21 of 24 comparisons with basic routing across sizes 2–5. All three exceptions were at size 2.

The [analysis script](identical_states/experiments/check_analysis.py) checks the shadow moments and crossover calculations, plots the routing comparison and generates two additional datasets.

- [GHZ budgets](identical_states/data/ghz_budgets.csv) give sufficient executions for at least 90% detection with one arbitrary batch replacement, at a 5% false-alarm bound and trace distance 0.15. The program verifies each budget against the exact binomial calculation. The budgets can be conservative.
- [Two-source responses](identical_states/data/paired_spectrum.csv) give all 16 ordered Bell input responses for each route and profile, and the three eigenvalues on the subspace of changes that conserve total probability. The resulting distance interval assumes independent copies and a calibrated Bell mixture model. The original two-source plots still report detection.

## Run the earlier experiments

The project environment uses CPython 3.14.4, Qiskit 2.6.3, Aer 0.18.4 and IBM Runtime 0.53.0. Use the existing `.venv` in this workspace. To recreate it on a fresh checkout with Python 3.14 on Linux, run these commands from the repository root.

```bash
python3.14 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
```

All runs use local simulation. Both bundled IBM snapshots are dated 26 February 2025. No credentials or QPU time are needed. The models cover ideal operation, readout alone, 2% depolarization after each native two-qubit gate, and the Aer approximation to the snapshot. They omit crosstalk, leakage, added idle times and drift. The study compares circuit executions. Two-register tests consume extra state copies.

### Try your own density matrices

```bash
.venv/bin/python identical_states/experiments/compare_states.py identical_states/examples/coherence.json identical_states/examples/target.json --profile snapshot --shots 10000
.venv/bin/python identical_states/experiments/compare_states.py identical_states/examples/ghz_candidate.json identical_states/examples/ghz_target.json --chip torino --placement low --shots 10000
```

The first file is the candidate and the second is the target. Supply two square JSON matrices of the same dimension, from 2 by 2 to 64 by 64 (one to six qubits). Use Qiskit computational order, with qubit 0 least significant. Entries can be numbers or quoted complex values such as `"0.1-0.2j"`. The program checks Hermiticity, positivity and unit trace. See the [examples](identical_states/examples/). Choose `ideal`, `readout`, `twoq` or `snapshot` and set `--tolerance` or `--seed` as needed.

Use `--chip sherbrooke` or `--chip torino` and `--placement low`, `middle` or `high` for three disjoint placements. Alternatively pass three explicit layouts in logical wire order, for example `--sites 0,1 --sites 2,3 --sites 3,4`. These are the original two-qubit Sherbrooke defaults. Other cases default to low scores. A shared site can invalidate the one-bad-block assumption if a fault persists.

Inputs are already prepared. Only local measurement noise applies, so the two-qubit gate model here has the same action as ideal. The program uses four calibration states per site and axis and computes Born probabilities for complete Pauli scans. Total executions equal six times the shots per setting times 3 to the power n. The reference distance is computed separately from the statistical decision. The 95% interval assumes the specified response and at most one corrupted block. Inconclusive means the interval crosses the tolerance. This general scan costs more than the targeted GHZ test.

### Reproduce the version 3 studies

```bash
.venv/bin/python identical_states/experiments/crossover.py
.venv/bin/python identical_states/experiments/simulate.py
.venv/bin/python identical_states/experiments/same_records.py
.venv/bin/python identical_states/experiments/reference_bit.py
.venv/bin/python identical_states/experiments/relay.py
.venv/bin/python identical_states/experiments/validate_reference.py
.venv/bin/python identical_states/experiments/validate.py
.venv/bin/python identical_states/experiments/plot.py
.venv/bin/python identical_states/experiments/power_budgets.py
.venv/bin/python identical_states/experiments/scale_global.py
.venv/bin/python identical_states/experiments/scale_pairs.py
.venv/bin/python identical_states/experiments/plot_scaling.py
.venv/bin/python identical_states/experiments/connectivity.py
.venv/bin/python identical_states/experiments/routing_analysis.py
.venv/bin/python identical_states/experiments/check_analysis.py
.venv/bin/python identical_states/experiments/validate_scaling.py
```

These commands overwrite generated CSV files and plots. To reuse the saved data, run only validation and plotting. To rerun a single two-qubit design, replace `simulate.py` with its file below. The default seed is 241219. Each method has an independent reproducible stream. The full simulation takes several minutes. The scaling validation also compares a reordered five-site circuit on each compact simulator to 200,000 shots with its full physical backend noise model.

| Method | Runnable file | Main observable |
| --- | --- | --- |
| Inverse preparation | [inverse.py](identical_states/experiments/inverse.py) | Two decoded bits and their parity |
| Local correlations | [stabilizers.py](identical_states/experiments/stabilizers.py) | Three axes and four tilted checks |
| Coherent SWAP | [controlled.py](identical_states/experiments/controlled.py) | One ancilla tested against seven probes |
| Destructive SWAP | [destructive.py](identical_states/experiments/destructive.py) | Both Bell syndromes |
| Balanced shadows | [shadows.py](identical_states/experiments/shadows.py) | Three correlations from a nine-basis scan |
| Matched axes | [matched.py](identical_states/experiments/matched.py) | Four-qubit parity against a Bell probe |
| Tomography | [tomography.py](identical_states/experiments/tomography.py) | Single-site signs and all Pauli products |
| Hybrid | [hybrid.py](identical_states/experiments/hybrid.py) | Two decoders plus three local settings |
| Two unknown sources | [paired.py](identical_states/experiments/paired.py) | Like versus unlike pairs |
| Local control | [repeat.py](identical_states/experiments/repeat.py) | Three complete scans of XX, YY and ZZ |

[Circuit construction](identical_states/experiments/circuits.py), [hardware model](identical_states/experiments/hardware.py) and [statistical bounds](identical_states/experiments/statistics_test.py) are shared. In the benchmark the compiler includes Bell preparation gates, with the same label-conditioned process in both arms. The proximity guarantee refers to the input mixture weights. Outside that family, the benchmark only reports detection. The custom matrix program uses a separate general bound.

### Read the results

The [data folder](identical_states/data/) contains the following files.

- Each of the ten benchmark CSVs gives 2,000-trial rates at each of ten total budgets, four profiles and three input cases. The additional same-record comparison uses two input cases and three scoring rules. `reject` is ordinary rejection of equality. `masked` and `inflated` give the least and greatest rejection over one arbitrary block replacement. On equal inputs, rejection is a false alarm. `close` and `far` use the 0.10 proximity threshold, with the remaining probability inconclusive.
- Files ending in `_circuits.csv` give physical layouts, two-qubit gate counts and depth by label. Input labels 0 through 3 mean Phi+, Phi-, Psi+, Psi-. Label 4 represents the |00> component used for the coherence challenge. A setting can involve several circuits mixed using classical probabilities.
- In the Bell mixture benchmark, files ending in `_response.csv` give noisy sign means per label. A mask selects the measured bits whose parity produces a sign, with bit 0 least significant. The two-source comparison is quadratic and has no linear response file. In Study IV the columns I, X, Y and Z give the constant and three coefficients of the single-site sign response.
- [crossover.csv](identical_states/data/crossover.csv) contains the coefficients for squared RMSE = bias² + leading/M + interaction/M². The curves use exact simulated probabilities. The new code does not regenerate the old 100-trial measurements.

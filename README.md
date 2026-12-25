# Testing Quantum State Identity under Noise

[Read the paper](identical_states/identical_states.pdf) · [Edit the LaTeX source](identical_states/main.tex) · [Download the standalone source package](output/pdf/identity-paper-source.zip)

Two laboratories receive pairs of qubits from a source that has just been repaired. Their bits still agree every time. Is the source working? The opening example shows how the source could have changed completely while passing that check. The paper asks which measurements can detect a change, what noise can hide and how much uncertainty remains when a test passes.

The [original experiment](identical_states/phase1/) retains all five supplied files. The original scripts and raw trials were unavailable. The archive preserves the [earlier study](identical_states/archive/study.pdf) with its [source](identical_states/archive/study-source.zip), the [first paper draft](identical_states/archive/paper-v1.pdf) with its [source](identical_states/archive/paper-v1-source.zip) and the [43-page draft](identical_states/archive/paper-v2.pdf) with its [source](identical_states/archive/paper-v2-source.zip).

## Paper structure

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

## Run locally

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

### Reproduce the paper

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

### Build the manuscript

Use TeX Live with latexmk, BibTeX, newtxtext, Qcircuit and the packages in [main.tex](identical_states/main.tex).

```bash
cd identical_states
latexmk -pdf -halt-on-error -jobname=identical_states main.tex
```

The reported percentages in [numbers.tex](identical_states/figures/numbers.tex) are regenerated by the plotting command. The discussion and analytic examples describe the default experiment. Review those if changing inputs or budgets.

The study asks what additional information can be recovered from the same measurement and how to compare plans with one unreliable batch. The shared measurement technique has precedents. The literature search cannot establish priority. See the [literature notes](identical_states/literature.md) for the search scope and closest results.

# Experiments for Quantum State Identification under Noise

[Paper](../identical_states/identical_states.pdf) · [Environment setup](README.md)

## Simulations and numerical calculations

Run these commands from the repository root with the Python environment activated.

| Experiment | Program to run |
| --- | --- |
| Bell-state sensitivity to phase in XX and XY on simulated Kingston | `python team/phase_experiment.py` |
| Neighboring Bell pairs measured separately and simultaneously on simulated Kingston | `python team/block_check.py` |
| Detection of a 15% change in preparation commands using the archived Torino model | `python team/command_test.py --trials 128` |
| Two-parity detection limits and checks of the five Bell measurement settings | `python identical_states/experiments/bell_resolution.py` |
| Candidate and reference measurements with an unknown detector offset | `python identical_states/experiments/reference_budget.py` |
| Effect of noisy links on optimal measurement schedules and the two gain thresholds | `python identical_states/experiments/noisy_design.py` followed by `python identical_states/experiments/plot_noise.py` |
| Kingston phase response, SX errors, four-qubit pairing strategies and scaling from 2 to 10 qubits | `python identical_states/experiments/kingston.py` |
| Verify the Kingston results and generate the figures | `python identical_states/experiments/validate_kingston.py` followed by `python identical_states/experiments/plot_kingston.py` |

## IBM Quantum hardware

Run these commands from the repository root. Each asks for confirmation before using time on `ibm_kingston`.

| Experiment | Program to run |
| --- | --- |
| Bell-state phase response in XX and XY | `python team/phase_experiment.py --submit --backend ibm_kingston` |
| Interference between neighboring pairs during simultaneous measurements | `python team/block_check.py --submit --backend ibm_kingston` |
| Detection of a 15% change in preparation commands on three physical pairs | `python team/command_test.py --trials 128 --submit --backend ibm_kingston` |

## Experiments requiring additional code

| Experiment | Starting point |
| --- | --- |
| Compare two and five settings at equal shot budgets across trace distances and error directions | [Bell-state calculations](../identical_states/experiments/bell_resolution.py) |
| Compare equal and noise-dependent allocation across the three spin axes | [Allocation theory, Section IV](../identical_states/identical_states.pdf#page=9) |
| Test basis rotations and compare separate, fixed-pair and changing-pair measurements on four physical qubits | [Kingston simulation](../identical_states/experiments/kingston.py) |
| Find the first finite shot budget at which a noisy link improves detection | [Measurement design calculations](../identical_states/experiments/noisy_design.py) |

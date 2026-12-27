# Questions addressed in *Quantum State Identification under Noise*

**Which observables suffice to identify a quantum state, and how accurately must they be measured?**

For a spin with outcomes +1 and −1, knowing that ⟨Z⟩ = 1 fixes the entire state. Knowing that ⟨Z⟩ = 0 leaves a disk of possibilities. The [introduction](identical_states/identical_states.pdf#page=1) derives both statements from the positivity of a density matrix.

A **preparation** is the procedure that produces the system. Its **state** assigns an expectation value to each observable. The **trace distance** is the largest difference in the probability of the same event in any ideal measurement on one copy.

The [paper](identical_states/identical_states.pdf) distinguishes exact identification from sensitivity to small departures. At a pure state, a measurement can identify the target uniquely while responding only quadratically to a change in the state. For a full-rank target, every traceless Hermitian perturbation is physically allowed at sufficiently small amplitude. These two cases lead to different requirements on measurements of a Bell pair and of a maximally mixed register.

## Main article

| Section | Pages | Question addressed |
| --- | --- | --- |
| I. Introduction | [1](identical_states/identical_states.pdf#page=1) | Why can the same observable determine one state uniquely while leaving infinitely many others indistinguishable? |
| II. State identity and the limits of a measurement | [2–3](identical_states/identical_states.pdf#page=2) | How do positivity, the kernel of the measurement map and detector noise determine which changes can be observed? |
| III. Spin correlations in a Bell pair | [4–7](identical_states/identical_states.pdf#page=4) | Why do two spin correlations identify a Bell state exactly yet respond so weakly to a small rotation? How do three further settings improve the sensitivity? |
| IV. Optimal allocation of measurements | [8](identical_states/identical_states.pdf#page=8) | How should trials be divided among unequal detectors and a trusted reference when the form of the error is unknown? |
| V. Many spins and restricted interactions | [9–12](identical_states/identical_states.pdf#page=9) | How does the number of preparations depend on the number of spins and the interactions available during measurement? |
| VI. Bell measurements on IBM Torino | [13–16](identical_states/identical_states.pdf#page=13) | How reliably can a change of command be detected on each of three physical pairs? What do the records imply about the states? |
| VII. Dependence on the chip layout and the number of qubits | [16–18](identical_states/identical_states.pdf#page=16) | When do the positions of noisy qubits and the choice of partners change the optimal experiment on Sherbrooke and Torino? |
| VIII. Four-qubit circuit simulations | [18–20](identical_states/identical_states.pdf#page=18) | Why can paired readings improve detection even when a change affects only one qubit? |
| IX. Discussion and experimental tests | [20](identical_states/identical_states.pdf#page=20) | How could a phase experiment distinguish linear from quadratic sensitivity, and which finite sample question remains open? |

**Open question from Section IX.** At what sample size, if any, does using a particular noisy connection first reduce the probability of missing a change compared with the best test using separate measurements?

## Mathematical appendices

| Appendix | Pages | Question addressed |
| --- | --- | --- |
| A. Density matrices and statistical decision rules | [21–22](identical_states/identical_states.pdf#page=21) | How do we translate a physical difference between states into a distance, a set of measurable correlations and a probability of missing the change? |
| B. Limits of distinguishability under noise | [23–31](identical_states/identical_states.pdf#page=23) | When is the first-order response bounded below in every physical direction, and how does the smallest observable change determine the number of copies? |
| C. Sample size as a function of chip connectivity | [32–33](identical_states/identical_states.pdf#page=32) | With only one layer of pair measurements, how do the wiring and noise determine the number of copies needed to meet fixed error limits? |
| D. Optimal asymptotic rate on a noisy graph | [34–35](identical_states/identical_states.pdf#page=34) | On a fixed chip, which measurement schedule detects the least visible small change most efficiently, and when can we keep the same partners? |
| E. Dependence on connectivity and pair noise | [36–37](identical_states/identical_states.pdf#page=36) | How much can changing partners reduce the number of copies we need, and how reliable must a link be before it helps? |
| F. Construction of an optimal fixed schedule | [38–39](identical_states/identical_states.pdf#page=38) | Can we turn the optimal measurement fractions into a fixed list of circuits that achieves the predicted accuracy even when the source is faulty? |
| G. Lower bound for all allowed measurements | [40–43](identical_states/identical_states.pdf#page=40) | How can we prove that every allowed strategy using too few copies will miss some sufficiently large change too often? |
| H. Bounds for complete graphs and graphs of bounded degree | [44–46](identical_states/identical_states.pdf#page=44) | Even with ideal measurements, why does the number of copies grow faster on chips with few neighbors per qubit than on fully connected chips? |

## Experimental methods and supporting results

| Appendix | Pages | Question addressed |
| --- | --- | --- |
| I. Finite tests with uncertain calibration | [47–51](identical_states/identical_states.pdf#page=47) | How can we prove that a particular number of trials is sufficient and that one fewer cannot work, even if we choose the next measurement using earlier results? |
| J. Physical placement and numerical methods | [52–57](identical_states/identical_states.pdf#page=52) | How can we compare layouts and measurement plans fairly, and what can we guarantee for a specified set of 510 four-qubit faults? |
| K. Estimation with the full detector response | [58](identical_states/identical_states.pdf#page=58) | When one error rate cannot describe the detector, how can we use all recorded outcomes to estimate the total change without bias? |
| L. Physical connectivity and selected paths | [59–60](identical_states/identical_states.pdf#page=59) | Which qubits can interact directly on Sherbrooke and Torino, which links pass the error checks, and which paths did the study use? |
| M. Original two-register overlap experiment | [61–62](identical_states/identical_states.pdf#page=61) | With the same number of trials, which method estimated the overlap more accurately, the destructive SWAP test or classical shadows, and what can that overlap tell us about equality? |

## Worked examples

- [Page 3](identical_states/identical_states.pdf#page=3) — How can a measurement identify a state exactly and still miss a change to first order?
- [Page 4](identical_states/identical_states.pdf#page=4) — Why do the same phase fluctuations have different consequences in the source and the detector?
- [Pages 5–6](identical_states/identical_states.pdf#page=5) — Why do two errors at the same distance require 41 and 3,569 pairs to detect in the illustrative model?
- [Page 7](identical_states/identical_states.pdf#page=7) — Why does a third additional choice of axes change the scaling of the required sample size?
- [Page 8](identical_states/identical_states.pdf#page=8) — Why assign 80 of 120 measurements to the least reliable axis?
- [Page 9](identical_states/identical_states.pdf#page=9) — How can every proper subsystem be completely random when the whole system has trace distance 0.15 from the target?
- [Page 12](identical_states/identical_states.pdf#page=12) — Why can the same noisy link improve one measure of performance and leave another unchanged?
- [Pages 13–15](identical_states/identical_states.pdf#page=13) — Why do the calibration intervals on sites 87 and 88 give a minimum of 139 trials for the command test while admitting an undetectable state at distance 0.15?
- [Page 17](identical_states/identical_states.pdf#page=17) — Why does a fixed readout error per spin make a correlation harder to see as the system grows?
- [Pages 27–30](identical_states/identical_states.pdf#page=27) — How are the two-parity bound and the number of additional measurement settings proved?
- [Page 31](identical_states/identical_states.pdf#page=31) — How does the tangent cone of the state space give a test for linear sensitivity?
- [Page 48](identical_states/identical_states.pdf#page=48) — Why does the randomized rule require at least 41 trials for the specified substitution?

[Definitions and notation](identical_states/identical_states.pdf#page=21) · [Chip maps](identical_states/identical_states.pdf#page=59) · [References](identical_states/identical_states.pdf#page=63) · [LaTeX sources](output/pdf/identity-paper-source.zip)

See the [research guide](RESEARCH_GUIDE.md) for setup instructions, experiment data, manuscript sources and earlier versions.

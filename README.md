# Quantum State Identification under Noise

[Paper (PDF)](identical_states/identical_states.pdf) · [Presentation (PDF)](output/slides/quantum-state-identification.pdf) · [Questions by section](questions.md) · [Research guide](RESEARCH_GUIDE.md)

**How many independent copies of a quantum system do we need to tell whether its state differs from the intended one, given the measurements our apparatus can actually perform?**

A preparation is the physical procedure that supplies a system to the measuring apparatus. We know the intended state $\sigma$. The state $\rho$ that actually reaches the apparatus is unknown. We assume that repeating the preparation produces independent copies of the same state.

A quantum state predicts the outcome probabilities of *every* measurement. An experiment checks only some of those predictions. Even if the observed probabilities agree perfectly, how far apart could the predictions be for a measurement we did not perform?

The **trace distance** $D(\rho,\sigma)$ is the largest difference in the probability of the same event over all ideal measurements on one copy. A distance of 0.15 means that some measurement gives a difference of 15 percentage points. We do not know in advance which measurement reveals it, or whether our apparatus can perform it.

We seek a measurement strategy that uses as few copies as possible to distinguish $\rho=\sigma$ from **every** state with $D(\rho,\sigma)\geq\delta$. Our usual requirements are at most 5% false alarms on the target and at least 90% detection for each such alternative. For distances strictly between zero and $\delta$, either decision is acceptable.

## Why the target matters

The [original experiment](identical_states/identical_states.pdf#page=62) compared two ways of measuring the overlap $\mathrm{Tr}(\rho\sigma)$. For a pure target, an overlap of one establishes equality. For the maximally mixed state $\sigma=I/d$ in dimension $d$, the overlap is $1/d$ for **every** input. Even a perfectly accurate overlap measurement then tells us nothing about equality.

Reconstructing the entire state would answer the question. When can we get by with fewer measurements? Consider [one spin](identical_states/identical_states.pdf#page=4). If a measurement along $Z$ gives spin up with probability one, only one state is possible. If it gives spin up half the time, the spin could be completely random or perfectly aligned along $X$. Geometrically, the first observation picks out one point on the surface of the ball of possible spin states. The second leaves the entire disk through its center perpendicular to $Z$.

## What the paper contributes

### A measurement can identify a state exactly and still be insensitive to small errors

Our first target is the Bell state $(|00\rangle+|11\rangle)/\sqrt{2}$. Measure both spins along $X$ or both along $Z$. In either setting the two signs always agree, and only this state has that property. Now multiply the second term by $e^{i\phi}$. The $Z$ probabilities stay the same. The probability of disagreement along $X$ becomes

$$
\Pr(\text{disagreement in }XX)=\frac{1-\cos\phi}{2}=D(\rho,\sigma)^2.
$$

The state changes to first order in the phase, while the disagreement probability changes only to second order. If the detector sometimes reports disagreement even for the target, this small signal competes with fluctuations in the background count.

When both axes have the same known detector response and we keep only agreement or disagreement (the **parity**), we derive the [best detection probability at each sample size](identical_states/identical_states.pdf#page=6). Choosing the axes independently with equal probabilities is optimal. Choosing the next axis based on earlier readings cannot improve the worst-case guarantee.

In the [illustrative noise model](identical_states/data/bell_resolution.csv), replacing the target with a particular orthogonal Bell state on 15% of trials takes **41 pairs** to detect. A coherent change at the same trace distance of 0.15 can split a much smaller disagreement probability between the two axes. Guaranteeing detection for every state at least this far away requires **3,569 pairs**.

Measuring $X$ on one spin and $Y$ on the other gives a correlation of $\sin\phi$, which responds linearly. What if the direction of the error is unknown? We prove that [three more settings are necessary and sufficient](identical_states/identical_states.pdf#page=8) when each qubit is measured along a fixed choice of axis in each setting. Adding $XY$, $YZ$ and $ZX$ to $XX$ and $ZZ$ and keeping both outcomes reduces the number of copies from order $\delta^{-4}$ to $\delta^{-2}$. This assumes known, invertible readout matrices with all entries positive.

[Uncertain calibration](identical_states/identical_states.pdf#page=8) creates a different limit. A faulty source and a correct source can give identical records under two plausible detector calibrations. We calculate the largest trace distance that can remain hidden this way for the two Bell parities. More copies alone cannot resolve that ambiguity.

### The wiring of a chip changes the cost of identifying a state

Our second target is the maximally mixed state of $n$ qubits. Here even checking every smaller subsystem can miss a change. In [one example](identical_states/identical_states.pdf#page=10), every proper subset of spins looks completely random, yet the probability of an even number of down spins in the full register is 65% instead of 50%.

A joint measurement on two qubits can reveal three correlations at once, at the cost of losing the individual spin readings. The chip determines which pairs can interact. We allow one layer of disjoint neighboring pairs per copy, measure the other qubits separately and fix the schedule before collecting data.

![Three schedules for four qubits. A line joins two qubits measured together on that run. The schedules use separate readings, fixed partners or changing partners.](identical_states/figures/graph_choices.png)

The error can be spread over many weak correlations. We therefore estimate the sum of their squares. The key step is to **pool all readings of the same correlation across compatible settings**. For example, a reading of $X$ on the first qubit counts regardless of which axis we used on the second. We pool the readings separately in two independent groups of copies, then multiply the two estimates of each correlation. This avoids the bias from squaring a noisy estimate.

We choose how often to use each pairing by minimizing the fluctuations of this sum at the target. For independent depolarizing noise, which attenuates spin correlations by known positive factors at each site and link, we prove [matching upper and lower bounds](identical_states/identical_states.pdf#page=33) on the number of copies. Even arbitrary joint measurements on each allowed pair obey the lower bound. With ideal measurements, sufficiently large $n$ and $0<\delta\leq 0.15$, the costs are as follows up to constant factors.

| Available measurements | Copies required |
| --- | --- |
| Separate measurements on each qubit | $28^{n/2}/\delta^2$ |
| Any disjoint pairs on a fully connected chip | $4^n/\delta^2$ |

If the number of neighbors per qubit stays bounded as the register grows, [an extra exponential cost remains](identical_states/identical_states.pdf#page=45) even with ideal gates and freedom to change partners between trials.

### When does a noisy link help?

On two otherwise ideal qubits, suppose a noisy link preserves 59% of a correlation. Should we use it? The answer depends on [which quantity we optimize](identical_states/identical_states.pdf#page=13).

- To make the probability of missing the least visible small change fall as fast as possible with repeated trials, use the link. The threshold is $1/\sqrt{3}$, about 57.7%.
- To minimize the fluctuations in the sum of squared correlations, leave the link unused. The threshold is $\sqrt{29}/9$, about 59.8%.

This leaves an [open question](identical_states/identical_states.pdf#page=21). For a given noisy link and fixed false alarm limit, at what number of copies, if any, does allowing the link first reduce the worst-case probability of missing a change?

## What the processor records and simulations show

**IBM Torino records.** We reanalyzed [122,880 published trials](identical_states/identical_states.pdf#page=14) on three qubit pairs. Under the fitted calibration intervals and a stable response, detecting a 15% substitution of one preparation command for another requires [47, 50 or 139 new trials](identical_states/data/torino_tests.csv), depending on the pair. The commands were recorded on different dates. The actual states were never independently characterized. Suppose we grant that the commands prepare the ideal states and the detector responds only to parity. Even then, the [calibration intervals](identical_states/data/bell_radius.csv) on each pair allow a state at distance 0.15 to reproduce both target parity distributions exactly.

**Layout and noise.** On [ten-qubit paths](identical_states/identical_states.pdf#page=18) with identical connectivity, differences in the archived noise profiles changed the predicted detection rate for small departures by a factor of 4.68 on Sherbrooke and 3.40 on Torino. The [chip maps](identical_states/identical_states.pdf#page=60) show the sites and links used in the study.

**Qiskit Aer simulations.** For a [four-qubit change spread over 81 correlations](identical_states/identical_states.pdf#page=20), separate measurements detected the change in 33.65% of simulated experiments. Allowing fixed pairs raised detection to 88.60%. Changing partners gave 88.90%. Each design used [2,000 experiments of 32,768 copies](identical_states/data/graph_aer_trials.csv) on the same simulated Torino sites. The six extra detections were too few to establish an advantage from switching partners.

**Kingston simulations.** The [Kingston study](identical_states/identical_states.pdf#page=64) tests a limitation of selecting qubits by readout and two-qubit gate errors. On one four-site path, fixed pairs detected the same distributed change in 8.70% of simulated experiments. Removing the modeled noise on the SX rotation at site 131 alone and recalibrating the test raised detection to 84.10%. The [proposed hardware experiment](identical_states/identical_states.pdf#page=67) will need fresh calibration. No Kingston hardware data were used.

[Kingston map](identical_states/figures/kingston_map.png) · [Phase response](identical_states/figures/kingston_phase.png) · [Four-qubit controls](identical_states/figures/kingston_detection.png) · [Offline simulation](identical_states/experiments/kingston.py)

## Reading and reproducing the work

The [main article](identical_states/identical_states.pdf) runs through page 21. [Section I.A](identical_states/identical_states.pdf#page=2) states the six theoretical contributions. The [research guide](RESEARCH_GUIDE.md) covers setup, scripts, data and earlier experiments. See [definitions and notation](identical_states/identical_states.pdf#page=22) for the mathematical conventions.

[Manuscript source](identical_states/main.tex) · [Standalone LaTeX archive](output/pdf/identity-paper-source.zip) · [Experiments and data](output/identity-experiments.zip) · [References](identical_states/identical_states.pdf#page=68)

<details>
<summary>Questions, proofs and worked examples by section</summary>

### Main article

| Section | Pages | Question addressed |
| --- | --- | --- |
| I. Introduction | [1–2](identical_states/identical_states.pdf#page=1) | Why can the same observable determine one state uniquely while leaving infinitely many others indistinguishable? |
| II. State identity and the limits of a measurement | [3–4](identical_states/identical_states.pdf#page=3) | How do positivity, the kernel of the measurement map and detector noise determine which changes can be observed? |
| III. Spin correlations in a Bell pair | [5–8](identical_states/identical_states.pdf#page=5) | Why do two spin correlations identify a Bell state exactly yet respond so weakly to a small rotation? How do three further settings improve the sensitivity? |
| IV. Optimal allocation of measurements | [9](identical_states/identical_states.pdf#page=9) | How should trials be divided among unequal detectors and a trusted reference when the form of the error is unknown? |
| V. Many spins and restricted interactions | [10–13](identical_states/identical_states.pdf#page=10) | How does the number of preparations depend on the number of spins and the interactions available during measurement? |
| VI. Bell measurements on IBM Torino | [14–17](identical_states/identical_states.pdf#page=14) | How reliably can a change of command be detected on each of three physical pairs? What do the records imply about the states? |
| VII. Dependence on the chip layout and the number of qubits | [17–19](identical_states/identical_states.pdf#page=17) | When do the positions of noisy qubits and the choice of partners change the optimal experiment on Sherbrooke and Torino? |
| VIII. Four-qubit circuit simulations | [19–21](identical_states/identical_states.pdf#page=19) | Why can paired readings improve detection even when a change affects only one qubit? |
| IX. Discussion and experimental tests | [21](identical_states/identical_states.pdf#page=21) | Why must a phase experiment retain both signs of the phase, and when does a noisy link first improve detection? |

### Mathematical appendices

| Appendix | Pages | Question addressed |
| --- | --- | --- |
| A. Density matrices and statistical decision rules | [22–23](identical_states/identical_states.pdf#page=22) | How do we translate a physical difference between states into a distance, a set of measurable correlations and a probability of missing the change? |
| B. Limits of distinguishability under noise | [24–32](identical_states/identical_states.pdf#page=24) | When is the first-order response bounded below in every physical direction, and how does the smallest observable change determine the number of copies? |
| C. Sample size as a function of chip connectivity | [33–34](identical_states/identical_states.pdf#page=33) | With only one layer of pair measurements, how do the wiring and noise determine the number of copies needed to meet fixed error limits? |
| D. Optimal asymptotic rate on a noisy graph | [35–36](identical_states/identical_states.pdf#page=35) | On a fixed chip, which measurement schedule detects the least visible small change most efficiently, and when can we keep the same partners? |
| E. Dependence on connectivity and pair noise | [37–38](identical_states/identical_states.pdf#page=37) | How much can changing partners reduce the number of copies we need, and how reliable must a link be before it helps? |
| F. Construction of an optimal fixed schedule | [39–40](identical_states/identical_states.pdf#page=39) | Can we turn the optimal measurement fractions into a fixed list of circuits that achieves the predicted accuracy even when the source is faulty? |
| G. Lower bound for all allowed measurements | [41–44](identical_states/identical_states.pdf#page=41) | How can we prove that every allowed strategy using too few copies will miss some sufficiently large change too often? |
| H. Bounds for complete graphs and graphs of bounded degree | [45–47](identical_states/identical_states.pdf#page=45) | Even with ideal measurements, why does the number of copies grow faster on chips with few neighbors per qubit than on fully connected chips? |

### Experimental methods and supporting results

| Appendix | Pages | Question addressed |
| --- | --- | --- |
| I. Finite tests with uncertain calibration | [48–52](identical_states/identical_states.pdf#page=48) | How can we prove that a particular number of trials is sufficient and that one fewer cannot work, even if we choose the next measurement using earlier results? |
| J. Physical placement and numerical methods | [53–58](identical_states/identical_states.pdf#page=53) | How can we compare layouts and measurement plans fairly, and what can we guarantee for a specified set of 510 four-qubit faults? |
| K. Estimation with the full detector response | [59](identical_states/identical_states.pdf#page=59) | When one error rate cannot describe the detector, how can we use all recorded outcomes to estimate the total change without bias? |
| L. Physical connectivity and selected paths | [60–61](identical_states/identical_states.pdf#page=60) | Which qubits can interact directly on Sherbrooke and Torino, which links pass the error checks, and which paths did the study use? |
| M. Original two-register overlap experiment | [62–63](identical_states/identical_states.pdf#page=62) | With the same number of trials, which method estimated the overlap more accurately, the destructive SWAP test or classical shadows, and what can that overlap tell us about equality? |
| N. Kingston simulations and proposed hardware tests | [64–67](identical_states/identical_states.pdf#page=64) | How do phase sensitivity, one-qubit gate errors and path length affect the measurement, and what still needs a hardware test? |

### Worked examples

- [Page 4](identical_states/identical_states.pdf#page=4) — How can a measurement identify a state exactly and still miss a change to first order?
- [Page 5](identical_states/identical_states.pdf#page=5) — Why do the same phase fluctuations have different consequences in the source and the detector?
- [Pages 6–7](identical_states/identical_states.pdf#page=6) — Why do two errors at the same distance require 41 and 3,569 pairs to detect in the illustrative model?
- [Page 8](identical_states/identical_states.pdf#page=8) — Why does a third additional choice of axes change the scaling of the required sample size?
- [Page 9](identical_states/identical_states.pdf#page=9) — Why assign 80 of 120 measurements to the least reliable axis?
- [Page 10](identical_states/identical_states.pdf#page=10) — How can every proper subsystem be completely random when the whole system has trace distance 0.15 from the target?
- [Page 13](identical_states/identical_states.pdf#page=13) — Why can the same noisy link improve one measure of performance and leave another unchanged?
- [Pages 14–16](identical_states/identical_states.pdf#page=14) — Why do the calibration intervals on sites 87 and 88 give a minimum of 139 trials for the command test while admitting an undetectable state at distance 0.15?
- [Page 18](identical_states/identical_states.pdf#page=18) — Why does a fixed readout error per spin make a correlation harder to see as the system grows?
- [Pages 28–31](identical_states/identical_states.pdf#page=28) — How are the two-parity bound and the number of additional measurement settings proved?
- [Page 32](identical_states/identical_states.pdf#page=32) — How does the tangent cone of the state space give a test for linear sensitivity?
- [Page 49](identical_states/identical_states.pdf#page=49) — Why does the randomized rule require at least 41 trials for the specified substitution?

</details>

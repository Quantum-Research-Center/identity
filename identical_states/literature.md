# Literature search and research claims

The search covered arXiv abstracts, full-text indexes and publisher records in December 2026. This is a targeted review. A failure to find the same experiment does not establish priority.

## Distinguishability under noise

The report treats the state at the input to the noisy analyzer as the object of inference. The largest hidden distance in Appendix B.1 separates structural loss of information from sampling error. This and the fixed-menu error exponent specialize established statistical arguments. [Bergh, Datta and Salzmann](https://arxiv.org/abs/2303.02016) give the finite-set comparison in Proposition 11. [Zhu, Chen, Chen and Yang](https://arxiv.org/abs/1908.10037) discuss two-sample error exponents. [Gazit, Ng and Suzuki](https://arxiv.org/abs/1904.11849) study experimental design for quantum tomography. [Zhang and colleagues](https://arxiv.org/abs/2406.01470) analyze verification of entangled targets under noisy measurements. The rank and noise assumptions matter when comparing these questions.

The proposed graph results need scrutiny of the support bound for arbitrary effects, both orders of limits and the maximum matching and cover construction. The balanced reference proof assumes a full-dimensional set of stable additive baseline offsets and known linear responses. Uncertain gains, common offsets shared by settings or sequential drift require separate analysis. The local result says nothing by itself about a finite budget at a pure target.

The finite proof in Appendix I.3 uses the classical comparison of experiments described by [Bertschinger and Rauh](https://arxiv.org/abs/1401.3146). The use of a stronger simulated observation to bound a decision procedure is established theory. The report supplies explicit certificates for a particular uncertain response family on three physical pairs. The [Pal et al. paper](https://arxiv.org/abs/2601.08290) and [data archive](https://github.com/ramkrip/qubitbellchsh/tree/9a9f0f62118006b32767882374d22331c58180e8) are the source of the published processor counts. The interval construction, choice of axes, replay and budgets are our reanalysis. The source experiments did not prepare the 15% mixture used in the replay. The later Aer simulation used different circuits and a different calibration date.

The claims do not imply priority, exact sample optimality for unrestricted mixed states or a successful prospective validation on current hardware. The search was targeted and independent review of the mathematics and statistical assumptions is still required.

## Archived version 6. Why the input state matters

[Knill and Laflamme](https://arxiv.org/pdf/quant-ph/9802037) discuss spectral information obtained with one clean qubit and a mixed register. [Lanyon and colleagues](https://arxiv.org/pdf/0807.0668) show the controlled-unitary circuit and an optical experiment. [Summer and colleagues](https://doi.org/10.1103/PhysRevResearch.6.013106) use randomized preparations and controlled evolution to estimate a many-body density of states. Section III of [their preprint](https://arxiv.org/pdf/2303.13476) gives the protocol. The common concern here is how the input weights the eigenstates. When a fresh preparation label is ignored, the average state determines those weights.

The four-site example of a reused sign is a constructed illustration. The 65–35 split is calculated exactly. None of the cited experiments is being described as having suffered this fault. The simulated detection study uses 19 other alternatives, each admitting a measurement with the same probability shift.

Section 3.5 uses [Ky Fan's maximum principle](https://doi.org/10.1073/pnas.35.11.652) to express the largest bias of one output bit after a unitary with no extra qubits. The argument specific to this draft is the uniform control of deviations from a spectral median in the lower bound. It allows the same gap range as the trace-distance result. The present search does not establish priority. This claim relies on the graph proof and concerns an unknown, unrestricted later unitary. Single-circuit tests and subsequent circuits of bounded depth can have different costs.

## What is claimed about one layer on a graph

Searches for the new manuscript included fixed and randomized mixedness testing, product and separable measurements, Bell shadows and dimer coverings, changing perfect matchings, shallow shadow measurements, and tomography with two-qubit detectors. The search located three distinct comparisons.

- [Liu and Acharya](https://arxiv.org/pdf/2401.09650) establish the unrestricted deterministic single-copy benchmark. [Acharya, Dharmavarapu, Liu and Yu](https://arxiv.org/pdf/2608.18839) address deterministic Pauli measurements in Theorem 1.5 and give a faster randomized scheme. Their protocols and the present public schedule require different orders of the choices made by the source and experimenter. The public schedule in this project should be compared to the fixed part of that work.
- [Ippoliti](https://arxiv.org/pdf/2305.10723) studies Bell shadows, the loss of products touching just one site of a pair, and tradeoffs from local entanglement. We use that established structure. A claim to have discovered Bell sampling or its support restriction would be misleading. [Zhang and colleagues](https://arxiv.org/pdf/2609.10408) study shallow global shadow estimation with a different circuit model and goal, including stabilizer fidelity.
- The random matrix input is [Bandeira, Boedihardjo and van Handel](https://arxiv.org/pdf/2108.06312), Corollary 2.2 and Lemma 2.5. The graph proof separately needs a truncation argument for a nondiagonal information matrix. The opportunity for error is greater here than in a comparison of Pauli circuits because a competitor can measure rotated linear combinations of the nominal directions.

The proposed results are the graph-dependent minimax characterization in Theorem 1, the matching construction and degree obstruction in Theorem 2, and the explicit exponential rate for uniform pair depolarization. The comparison class is defined by the normalized effects in Appendix C.1. This is one layer of disjoint pairs within one input register, with no interaction between input copies. The numerical comparison concerns calibrated snapshot simulations only. No empirical advantage over private randomized protocols, unrestricted-depth circuits or genuine device data is claimed.

For independent scrutiny, the central proof dependencies are the support-wise convex domination of general effects, the loss-of-trace estimate in the truncation lemma, positivity of the conditioned perturbation, the binomial tail comparison including odd supports, and the uniform bounded-differences argument over matchings. Separate tests in validate_graph.py check special cases. The search did not settle novelty, and numerical checks are not an independent proof review.

## Version 4. Fixed measurement schedules and distributed changes

The companion manuscript asks for the minimum number of independent copies when the laboratory announces the complete list of local Pauli bases and counts. The candidate is allowed to depend on this list and remains fixed across runs. Separate searches covered deterministic mixedness testing, local Pauli identity testing, compatible settings in tomography, quadratic shadow estimators, noise-dependent allocation and lower bounds for fixed measurements.

- [Liu and Acharya](https://arxiv.org/abs/2401.09650) explain why the order of the state and schedule choices matters. [Their restricted-measurement paper](https://arxiv.org/pdf/2408.17439) includes a test based on many two-outcome measurements in Section 7. The simple maximum in the old simulation is a baseline from this project.
- [Yu](https://arxiv.org/pdf/2009.04610) combines compatible observations in Pauli tomography. [Huang, Kueng and Preskill](https://arxiv.org/pdf/2002.08953) use pairs of distinct observations for nonlinear functions in classical shadows. Both operations have prior art.
- [Acharya, Dharmavarapu, Liu and Yu](https://arxiv.org/pdf/2608.18839) give the nearest fixed-basis comparison in Theorem 1.5 and Section 4.1 of the November 2026 revision. After translating their notation to n qubits with constant error probabilities, their lower and upper bounds have respective exponential bases √27 and √30. Their distance parameter is twice the trace distance used here. They multiply estimates from two independent halves within each basis and average the products. Their faster randomized protocol answers a different question.
- The proposed proof uses the Gaussian norm comparison in [Bandeira, Boedihardjo and van Handel](https://arxiv.org/pdf/2108.06312), Corollary 2.2 and Lemma 2.5. Its role is to ensure that the random perturbation yields a physical quantum state at fixed distance. The finite small-gap result uses a separate argument with independent signs.

The proposed contributions are the covariance bound for the pooled test on complete records, the optimal continuous allocation for its variance criterion, and a difficult ensemble chosen for any competing fixed schedule. In the ideal uniform case the draft derives matching bounds with base √28. The noisy lower bound requires the hypotheses of Appendix B. The allocation optimizes a specific criterion and need not maximize the detection probability of a particular error. The independent calibrations estimate a simulation effect and cannot validate an asymptotic proof. The targeted search did not locate the same matching-rate argument. Independent proof review and further literature checks are warranted.

## Archived version 3 literature notes

The following passages concern the earlier paper. Their theorem numbers and claims refer to that version.

### Scope

Searches combined quantum state identity, certification and restricted measurements with Bell diagonal states, coherent and destructive SWAP, graph diagonal Bell sampling, noisy stabilizer verification, tomography with corrupted measurements, robust shadows, entanglement distillation, erasure robust frames, partial conjunction testing and adversarial measurement settings. The main question was whether previous work established the same finite-sample test with one replaceable block, a worst-case distance bound after deleting two blocks, and the same circuit allocation.

The project considers repeated preparations on a small gate-based device. It covers representative access models. Collective permutation tests, adaptive schemes and distillation with communication are separate families with different resources. See [Buhrman et al.](https://arxiv.org/abs/2405.09626), [Bădescu et al.](https://arxiv.org/abs/1708.06002), [Liu and Acharya](https://arxiv.org/abs/2408.17439) and [Casapao et al.](https://arxiv.org/abs/2406.13937).

### Closest precedents

| Line of work | Established result or tool | Question explored here |
| --- | --- | --- |
| [Bell mixtures](https://arxiv.org/abs/1808.10533) and [separable estimation](https://arxiv.org/abs/2503.11454) | Bell decoding and Pauli parities reveal populations. | What does one corrupted placement cost when we use all decoder signs or add four tilted checks? |
| [Local verification](https://arxiv.org/abs/1709.03353) and [noisy verification](https://arxiv.org/abs/2406.01470) | Verification depends on which directions the noisy measurements still distinguish. | Can the same calibrated response still bound distance after losing the two most consequential blocks? |
| [Coherent comparison](https://arxiv.org/abs/quant-ph/0102001) and [destructive SWAP](https://arxiv.org/abs/1303.6814) | The SWAP mean gives the trace inner product. | What is the sensitivity of four pure and three mixed probes? How much information survives in routed syndrome bits? |
| [Bell sampling](https://arxiv.org/abs/2306.00083) and [graph-diagonal estimation](https://arxiv.org/abs/2512.06650) | Bell outcomes carry structure beyond one SWAP mean. | How much does a three-route syndrome test lose relative to the inverse decoder on this specific path? |
| [Classical shadows](https://arxiv.org/abs/2002.08953), [robust estimation](https://arxiv.org/abs/2011.09636) and [cross-platform comparison](https://arxiv.org/abs/1909.01282) | Local random bases can estimate many observables, purities and overlap. | How do balanced snapshot scans and four-sign coordinated checks compare at a fixed execution budget? |
| [Tomography](https://arxiv.org/abs/quant-ph/0103121) and [corrupted sensing](https://arxiv.org/abs/2405.14396) | State reconstruction and structured measurement errors have been studied jointly. | Can we detect differences using raw gaps while allowing an arbitrary corrupted scan, without reconstructing a density matrix? |
| [Partial conjunction](https://doi.org/10.1111/j.1541-0420.2007.00984.x) and [erasure-robust frames](https://arxiv.org/abs/1202.4525) | Multiple positive results and stable reconstruction after losses are established ideas. | How does a second-largest batch statistic translate into a trace distance interval with a circuit-specific amplification factor? |

### Counting disagreements in the same records

The revised introduction separates the general problem of identity testing from the cost of a particular measurement. [Bădescu, O'Donnell and Wright](https://arxiv.org/abs/1708.06002) study identity testing with joint measurements. [Pallister, Linden and Montanaro](https://arxiv.org/abs/1709.03353) ask how local tests can single out a pure target. [Zhang and colleagues](https://arxiv.org/abs/2406.01470) examine what remains distinguishable with noisy measurements. These questions explain why a good estimate of overlap alone may give insufficient evidence about a mixed target.

The circuit in the new experiment is the destructive comparison studied by [García-Escartín and Chamorro-Posada](https://arxiv.org/abs/1303.6814). Retaining individual Bell results has precedents in [Hangleiter and Gullans](https://arxiv.org/abs/2306.00083) and [Wang and colleagues](https://arxiv.org/abs/2512.06650). With two identical copies, multiplying two independent signs gives the square of their mean. With a known, independent reference the product contains the candidate mean times the reference mean. A nonzero reference mean then preserves the candidate's sign.

Our comparison uses two recipes with exactly 39 matches per 100 draws in expectation, derives when a known Bell reference retains every change in the four probabilities and scores the identical simulated records three ways. The experiment isolates what is lost when the data are summarized. We make no priority claim for Bell sampling, comparing the labels bit by bit or the mathematical transform used in Appendix E.

### What one preparation bit is worth

The follow-up search covered quantum membership tests, informationally complete Bell detectors, fixed and mixed auxiliary states, classical labels for preparation ensembles, restricted measurements, experimental design, noisy Pauli estimation and readout through a second qubit. The following distinctions limit the novelty claim.

- [Carmeli, Heinosaari, Schultz and Toigo](https://arxiv.org/abs/1611.04388) study when learning a property requires enough measurements to recover the entire state. The perturbation argument for a full-rank target belongs to this line of work.
- [D’Ariano, Perinotti and Sacchi](https://arxiv.org/abs/quant-ph/0309161) study fixed joint measurements with an auxiliary state. [Jiang and colleagues](https://arxiv.org/abs/1910.10746) use Bell measurements with prepared auxiliary qubits to learn Pauli averages. A calibrated auxiliary state and multiplication of Pauli averages are established tools.
- [Zhu and Hayashi](https://arxiv.org/abs/1709.06112) discuss uniform statistical information. [Gazit, Ng and Suzuki](https://arxiv.org/abs/1904.11849) optimize quantum experimental designs. [Liu and Acharya](https://arxiv.org/abs/2408.17439) use measurement information channels for restricted quantum testing. A one-bit preparation record here accompanies many Bell outcomes. It does not impose a two-outcome restriction on the complete experiment.
- [Hicks and colleagues](https://arxiv.org/abs/2108.12432) use encoding before readout to reduce errors. The neighbor control reads just one detector and was introduced after examining the Torino comparison.

The specific contributions proposed for further scrutiny are the prescribed average reference in Theorem 5 and the exact worst-case separation in Theorem 6. In the first, a single fixed binary decomposition must average to an arbitrary target, including at deficient rank. In the second, every scheduled decomposition must average to the maximally mixed target and its one classical bit can flip independently. The optimality statement concerns chi-square divergence under a fixed distribution of flips on Bell outcomes. It does not cover an unrestricted analyzer or imply minimum sample complexity. We did not locate the exact combination of claims in this targeted search. Priority remains unverified.

### Claim boundaries

The candidate contribution is a joint experimental design and its analysis. The two-deletion linear programs and five-block hybrid are concrete proposals to investigate. The hybrid minimality argument only concerns equal blocks consisting of one complete decoder or one individual Pauli parity. It gives no optimality result against other observables, unequal allocation or adaptive protocols. The named quantum primitives, concentration inequality, subset representation of total variation and general principle of discarding outliers are established ideas.

A strong follow-up would calibrate the proposed response matrices on a second device, compare the tilted and repeated local scans across several input directions, test correlated drift affecting multiple placements, and preregister which tolerance and budget determine the decision. The current simulations supply no live-device evidence.

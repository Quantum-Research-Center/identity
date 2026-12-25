# Literature search and research claims

The search covered arXiv abstracts, full-text indexes and publisher records in December 2026. This is a targeted review. A failure to find the same experiment does not establish priority.

## Scope

Searches combined quantum state identity, certification and restricted measurements with Bell diagonal states, coherent and destructive SWAP, graph diagonal Bell sampling, noisy stabilizer verification, tomography with corrupted measurements, robust shadows, entanglement distillation, erasure robust frames, partial conjunction testing and adversarial measurement settings. The main question was whether previous work established the same finite-sample test with one replaceable block, a worst-case distance bound after deleting two blocks, and the same circuit allocation.

The project considers repeated preparations on a small gate-based device. It covers representative access models. Collective permutation tests, adaptive schemes and distillation with communication are separate families with different resources. See [Buhrman et al.](https://arxiv.org/abs/2405.09626), [Bădescu et al.](https://arxiv.org/abs/1708.06002), [Liu and Acharya](https://arxiv.org/abs/2408.17439) and [Casapao et al.](https://arxiv.org/abs/2406.13937).

## Closest precedents

| Line of work | Established result or tool | Question explored here |
| --- | --- | --- |
| [Bell mixtures](https://arxiv.org/abs/1808.10533) and [separable estimation](https://arxiv.org/abs/2503.11454) | Bell decoding and Pauli parities reveal populations. | What does one corrupted placement cost when we use all decoder signs or add four tilted checks? |
| [Local verification](https://arxiv.org/abs/1709.03353) and [noisy verification](https://arxiv.org/abs/2406.01470) | Verification depends on which directions the noisy measurements still distinguish. | Can the same calibrated response still bound distance after losing the two most consequential blocks? |
| [Coherent comparison](https://arxiv.org/abs/quant-ph/0102001) and [destructive SWAP](https://arxiv.org/abs/1303.6814) | The SWAP mean gives the trace inner product. | What is the sensitivity of four pure and three mixed probes? How much information survives in routed syndrome bits? |
| [Bell sampling](https://arxiv.org/abs/2306.00083) and [graph-diagonal estimation](https://arxiv.org/abs/2512.06650) | Bell outcomes carry structure beyond one SWAP mean. | How much does a three-route syndrome test lose relative to the inverse decoder on this specific path? |
| [Classical shadows](https://arxiv.org/abs/2002.08953), [robust estimation](https://arxiv.org/abs/2011.09636) and [cross-platform comparison](https://arxiv.org/abs/1909.01282) | Local random bases can estimate many observables, purities and overlap. | How do balanced snapshot scans and four-sign coordinated checks compare at a fixed execution budget? |
| [Tomography](https://arxiv.org/abs/quant-ph/0103121) and [corrupted sensing](https://arxiv.org/abs/2405.14396) | State reconstruction and structured measurement errors have been studied jointly. | Can we detect differences using raw gaps while allowing an arbitrary corrupted scan, without reconstructing a density matrix? |
| [Partial conjunction](https://doi.org/10.1111/j.1541-0420.2007.00984.x) and [erasure-robust frames](https://arxiv.org/abs/1202.4525) | Multiple positive results and stable reconstruction after losses are established ideas. | How does a second-largest batch statistic translate into a trace distance interval with a circuit-specific amplification factor? |

## Counting disagreements in the same records

The revised introduction separates the general problem of identity testing from the cost of a particular measurement. [Bădescu, O'Donnell and Wright](https://arxiv.org/abs/1708.06002) study identity testing with joint measurements. [Pallister, Linden and Montanaro](https://arxiv.org/abs/1709.03353) ask how local tests can single out a pure target. [Zhang and colleagues](https://arxiv.org/abs/2406.01470) examine what remains distinguishable with noisy measurements. These questions explain why a good estimate of overlap alone may give insufficient evidence about a mixed target.

The circuit in the new experiment is the destructive comparison studied by [García-Escartín and Chamorro-Posada](https://arxiv.org/abs/1303.6814). Retaining individual Bell results has precedents in [Hangleiter and Gullans](https://arxiv.org/abs/2306.00083) and [Wang and colleagues](https://arxiv.org/abs/2512.06650). With two identical copies, multiplying two independent signs gives the square of their mean. With a known, independent reference the product contains the candidate mean times the reference mean. A nonzero reference mean then preserves the candidate's sign.

Our comparison uses two recipes with exactly 39 matches per 100 draws in expectation, derives when a known Bell reference retains every change in the four probabilities and scores the identical simulated records three ways. The experiment isolates what is lost when the data are summarized. We make no priority claim for Bell sampling, comparing the labels bit by bit or the mathematical transform used in Appendix E.

## What one preparation bit is worth

The follow-up search covered quantum membership tests, informationally complete Bell detectors, fixed and mixed auxiliary states, classical labels for preparation ensembles, restricted measurements, experimental design, noisy Pauli estimation and readout through a second qubit. The following distinctions limit the novelty claim.

- [Carmeli, Heinosaari, Schultz and Toigo](https://arxiv.org/abs/1611.04388) study when learning a property requires enough measurements to recover the entire state. The perturbation argument for a full-rank target belongs to this line of work.
- [D’Ariano, Perinotti and Sacchi](https://arxiv.org/abs/quant-ph/0309161) study fixed joint measurements with an auxiliary state. [Jiang and colleagues](https://arxiv.org/abs/1910.10746) use Bell measurements with prepared auxiliary qubits to learn Pauli averages. A calibrated auxiliary state and multiplication of Pauli averages are established tools.
- [Zhu and Hayashi](https://arxiv.org/abs/1709.06112) discuss uniform statistical information. [Gazit, Ng and Suzuki](https://arxiv.org/abs/1904.11849) optimize quantum experimental designs. [Liu and Acharya](https://arxiv.org/abs/2408.17439) use measurement information channels for restricted quantum testing. A one-bit preparation record here accompanies many Bell outcomes. It does not impose a two-outcome restriction on the complete experiment.
- [Hicks and colleagues](https://arxiv.org/abs/2108.12432) use encoding before readout to reduce errors. The neighbor control reads just one detector and was introduced after examining the Torino comparison.

The specific contributions proposed for further scrutiny are the prescribed average reference in Theorem 5 and the exact worst-case separation in Theorem 6. In the first, a single fixed binary decomposition must average to an arbitrary target, including at deficient rank. In the second, every scheduled decomposition must average to the maximally mixed target and its one classical bit can flip independently. The optimality statement concerns chi-square divergence under a fixed distribution of flips on Bell outcomes. It does not cover an unrestricted analyzer or imply minimum sample complexity. We did not locate the exact combination of claims in this targeted search. Priority remains unverified.

## Claim boundaries

The candidate contribution is a joint experimental design and its analysis. The two-deletion linear programs and five-block hybrid are concrete proposals to investigate. The hybrid minimality argument only concerns equal blocks consisting of one complete decoder or one individual Pauli parity. It gives no optimality result against other observables, unequal allocation or adaptive protocols. The named quantum primitives, concentration inequality, subset representation of total variation and general principle of discarding outliers are established ideas.

A strong follow-up would calibrate the proposed response matrices on a second device, compare the tilted and repeated local scans across several input directions, test correlated drift affecting multiple placements, and preregister which tolerance and budget determine the decision. The current simulations supply no live-device evidence.

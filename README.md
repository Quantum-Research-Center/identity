# Questions addressed in *Quantum State Identification under Noise*

**Central question.** A source prepares an unknown state ρ. The target σ is known. How far can ρ differ from σ without changing any measurement probability on a noisy processor? For changes above this limit, which measurements require the fewest preparations?

The [report](identical_states/identical_states.pdf) distinguishes two tasks. The first is to detect a specified change in preparation. The second is to detect every state at least a given distance from the target. A test can succeed in the first task and fail in the second. Section 6 examines this distinction using published IBM Torino data.

## Main report

| Section | Pages | Question addressed |
| --- | --- | --- |
| 1. The physical problem | [3–4](identical_states/identical_states.pdf#page=3) | How can a pair lose all its entanglement without changing the probabilities of 00 and 11? Which measurement detects the loss? |
| 2. Distance and probability of detection | [5–8](identical_states/identical_states.pdf#page=5) | Why does one change at trace distance 0.15 require 41 trials, while a test for every change at least that large requires 3,569 with the same detector? |
| 3. Limits of noisy measurements | [9–13](identical_states/identical_states.pdf#page=9) | When do two states give identical data, and when can a better calibration or a different measurement distinguish them? |
| 4. Allocation of trials | [14–17](identical_states/identical_states.pdf#page=14) | How many trials should be assigned to each axis when the detector makes more errors on some axes than on others? |
| 5. Qubit connectivity and measurement cost | [18–24](identical_states/identical_states.pdf#page=18) | Which correlations can be measured together, and how does the number of trials depend on the number of qubits and the connections between them? |
| 6. IBM Torino measurements | [25–30](identical_states/identical_states.pdf#page=25) | How many trials are needed to detect a change of preparation command on 15% of trials? What can the recorded data establish about the physical states? |
| 7. Chip layout and register size | [31–33](identical_states/identical_states.pdf#page=31) | How much does the predicted detection rate vary between paths of equal length on Sherbrooke and Torino? |
| 8. Four-qubit circuit simulations | [34–36](identical_states/identical_states.pdf#page=34) | How often do separate and joint measurements detect a change confined to one qubit or distributed over 81 correlations? |
| 9. Conclusions and experimental tests | [37–38](identical_states/identical_states.pdf#page=37) | Which limits follow from the theory, and how could measurements with opposite phases test the predictions on hardware? |

**Open question from Section 9.** At what sample size, if any, does using a particular noisy connection first reduce the probability of missing a change compared with the best test using separate measurements?

## Mathematical appendices

| Appendix | Pages | Question addressed |
| --- | --- | --- |
| A. States and testing | [40–41](identical_states/identical_states.pdf#page=40) | How do we translate a physical difference between states into a distance, a set of measurable correlations and a probability of missing the change? |
| B. What survives noise | [42–49](identical_states/identical_states.pdf#page=42) | What is the largest change the apparatus can hide, what is the best detection rate above it, and which additional measurements reveal coherent Bell faults? |
| C. Copies required on a chip | [50–51](identical_states/identical_states.pdf#page=50) | With only one layer of pair measurements, how do the wiring and noise determine the number of copies needed to meet fixed error limits? |
| D. Detecting small changes | [52–53](identical_states/identical_states.pdf#page=52) | On a fixed chip, which measurement schedule detects the least visible small change most efficiently, and when can we keep the same partners? |
| E. Changing partners | [54–55](identical_states/identical_states.pdf#page=54) | How much can changing partners reduce the number of copies we need, and how reliable must a link be before it helps? |
| F. Constructing a test | [56–57](identical_states/identical_states.pdf#page=56) | Can we turn the optimal measurement fractions into a fixed list of circuits that achieves the predicted accuracy even when the source is faulty? |
| G. Proving a lower limit | [58–61](identical_states/identical_states.pdf#page=58) | How can we prove that every allowed strategy using too few copies will miss some sufficiently large change too often? |
| H. Proving the effect of connectivity | [62–64](identical_states/identical_states.pdf#page=62) | Even with ideal measurements, why does the number of copies grow faster on chips with few neighbors per qubit than on fully connected chips? |

## Experimental methods and supporting results

| Appendix | Pages | Question addressed |
| --- | --- | --- |
| I. Uncertain calibration | [65–69](identical_states/identical_states.pdf#page=65) | How can we prove that a particular number of trials is sufficient and that one fewer cannot work, even if we choose the next measurement using earlier results? |
| J. Simulation design | [70–75](identical_states/identical_states.pdf#page=70) | How can we compare layouts and measurement plans fairly, and what can we guarantee for a specified set of 510 four-qubit faults? |
| K. Scoring the observations | [76](identical_states/identical_states.pdf#page=76) | When one error rate cannot describe the detector, how can we use all recorded outcomes to estimate the total change without bias? |
| L. Physical chip maps | [77–78](identical_states/identical_states.pdf#page=77) | Which qubits can interact directly on Sherbrooke and Torino, which links pass the error checks, and which paths did the study use? |
| M. Original overlap experiment | [79–80](identical_states/identical_states.pdf#page=79) | With the same number of trials, which method estimated the overlap more accurately, the destructive SWAP test or classical shadows, and what can that overlap tell us about equality? |

## Finding a worked example

- [Page 6](identical_states/identical_states.pdf#page=6) — Why does raising the alarm threshold from five disagreements to six in 50 trials cause too many misses?
- [Pages 7–8](identical_states/identical_states.pdf#page=7) — How can erasing a phase change the trace distance without changing either disagreement count?
- [Pages 12–13](identical_states/identical_states.pdf#page=12) — Why do three additional local settings change how rapidly the number of trials grows as the fault shrinks?
- [Pages 16–17](identical_states/identical_states.pdf#page=16) — How should we spend 120 trials if one measurement is less reliable or we also need a trusted reference?
- [Pages 25–27](identical_states/identical_states.pdf#page=25) — Why does the fitted model for qubits 87 and 88 require 139 trials, and why does the rule sometimes reject at exactly 24 disagreements?
- [Page 28](identical_states/identical_states.pdf#page=28) — How can the same calibration intervals still conceal a different fault at distance 0.15?
- [Pages 46–49](identical_states/identical_states.pdf#page=46) — What are the proofs of the two-parity limits and the three additional settings?
- [Page 66](identical_states/identical_states.pdf#page=66) — In the illustrative 50-trial example, why can a randomized rule meet both error limits with 41 trials but fail with 40?

The [glossary](identical_states/identical_states.pdf#page=39) explains the terminology. The [references](identical_states/identical_states.pdf#page=81) list the earlier studies and data sources.

See the [research guide](RESEARCH_GUIDE.md) for setup instructions, experiment data, manuscript sources and earlier versions.

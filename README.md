# Questions addressed in *Quantum State Identification under Noise*

**Central question.** Given a target quantum state σ, which departures from it can a noisy chip detect, and how should we choose measurements to detect them with as few fresh preparations as possible?

The [report](identical_states/identical_states.pdf) asks both how to detect **any sufficiently large change** and how to detect **one specific preparation fault**. Section 6 studies the specific fault using published IBM Torino records. The distinction matters because a test can reliably catch one fault and miss another of the same size.

## Main report

| Section | Pages | Question addressed |
| --- | --- | --- |
| 1. Reading a quantum state | [3–4](identical_states/identical_states.pdf#page=3) | If an entangled pair and a source that tosses a coin both produce 00 and 11 equally often, what measurement can tell them apart? |
| 2. Making a decision | [5–6](identical_states/identical_states.pdf#page=5) | How large a change should the test detect, and how many disagreements justify rejecting the source without too many false alarms? |
| 3. Limits of detection | [7–8](identical_states/identical_states.pdf#page=7) | When can a different measurement or better calibration reveal a hidden change, and when has noise erased the difference completely? |
| 4. Choosing a strategy | [9–12](identical_states/identical_states.pdf#page=9) | How should we divide a limited number of trials among measurements of unequal reliability when we do not know which fault will occur? |
| 5. Chip connectivity | [13–17](identical_states/identical_states.pdf#page=13) | When is measuring neighboring qubits together worth the loss of individual readings, and how does that choice change as we add qubits? |
| 6. IBM Torino records | [18–22](identical_states/identical_states.pdf#page=18) | If the source switches to a different Bell pair on 15% of trials, how many trials does each physical pair need under the fitted model, and how well do the unused records support that prediction? |
| 7. Choosing a chip region | [23–25](identical_states/identical_states.pdf#page=23) | Where should we place the same experiment on Sherbrooke or Torino, given the available links and the different error rates at each site? |
| 8. Circuit simulations | [26–28](identical_states/identical_states.pdf#page=26) | With the same number of preparations, how often do separate readings, fixed pairs and changing partners detect faults concentrated on one qubit or spread across many correlations? |
| 9. Conclusions | [29](identical_states/identical_states.pdf#page=29) | Which conclusions follow from the mathematics, which are supported by the records and simulations, and which still require a fresh hardware experiment? |

**Open question from Section 9.** For a particular chip, fault size and acceptable risk, when should we focus on the single hardest change to detect, and when should we focus on reducing uncertainty across many possible changes?

## Mathematical appendices

| Appendix | Pages | Question addressed |
| --- | --- | --- |
| A. States and testing | [31–32](identical_states/identical_states.pdf#page=31) | How do we translate a physical difference between states into a distance, a set of measurable correlations and a probability of missing the change? |
| B. What survives noise | [33–36](identical_states/identical_states.pdf#page=33) | What is the largest change the apparatus can hide, and how fast can the worst-case miss probability fall when the change exceeds that limit? |
| C. Copies required on a chip | [37–38](identical_states/identical_states.pdf#page=37) | With only one layer of pair measurements, how do the wiring and noise determine the number of copies needed to meet fixed error limits? |
| D. Detecting small changes | [39–40](identical_states/identical_states.pdf#page=39) | On a fixed chip, which measurement schedule detects the least visible small change most efficiently, and when can we keep the same partners? |
| E. Changing partners | [41–42](identical_states/identical_states.pdf#page=41) | How much can changing partners reduce the number of copies we need, and how reliable must a link be before it helps? |
| F. Constructing a test | [43–44](identical_states/identical_states.pdf#page=43) | Can we turn the optimal measurement fractions into a fixed list of circuits that achieves the predicted accuracy even when the source is faulty? |
| G. Proving a lower limit | [45–48](identical_states/identical_states.pdf#page=45) | How can we prove that every allowed strategy using too few copies will miss some sufficiently large change too often? |
| H. Proving the effect of connectivity | [49–51](identical_states/identical_states.pdf#page=49) | Even with ideal measurements, why does the number of copies grow faster on chips with few neighbors per qubit than on fully connected chips? |

## Experimental methods and supporting results

| Appendix | Pages | Question addressed |
| --- | --- | --- |
| I. Uncertain calibration | [52–56](identical_states/identical_states.pdf#page=52) | How can we prove that a particular number of trials is sufficient and that one fewer cannot work, even if we choose the next measurement using earlier results? |
| J. Simulation design | [57–62](identical_states/identical_states.pdf#page=57) | How can we compare layouts and measurement plans fairly, and what can we guarantee for a specified set of 510 four-qubit faults? |
| K. Scoring the observations | [63](identical_states/identical_states.pdf#page=63) | When one error rate cannot describe the detector, how can we use all recorded outcomes to estimate the total change without bias? |
| L. Physical chip maps | [64–65](identical_states/identical_states.pdf#page=64) | Which qubits can interact directly on Sherbrooke and Torino, which links pass the error checks, and which paths did the study use? |
| M. Original overlap experiment | [66–67](identical_states/identical_states.pdf#page=66) | With the same number of trials, which method estimated the overlap more accurately, the destructive SWAP test or classical shadows, and what can that overlap tell us about equality? |

## Finding a worked example

- [Page 6](identical_states/identical_states.pdf#page=6) — Why does raising the alarm threshold from five disagreements to six in 50 trials cause too many misses?
- [Pages 11–12](identical_states/identical_states.pdf#page=11) — How should we spend 120 trials if one measurement is less reliable or we also need a trusted reference?
- [Pages 18–20](identical_states/identical_states.pdf#page=18) — Why does the fitted model for qubits 87 and 88 require 139 trials, and why does the rule sometimes reject at exactly 24 disagreements?
- [Page 53](identical_states/identical_states.pdf#page=53) — In the illustrative 50-trial example, why can a randomized rule meet both error limits with 41 trials but fail with 40?

The [glossary](identical_states/identical_states.pdf#page=30) explains the terminology. The [references](identical_states/identical_states.pdf#page=68) list the earlier studies and data sources.

See the [research guide](RESEARCH_GUIDE.md) for setup instructions, experiment data, manuscript sources and earlier versions.

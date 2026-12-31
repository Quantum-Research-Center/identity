# Team experiments: Quantum State Identification under Noise

Put this `team` folder inside the cloned `identity` repository, next to `identical_states`.
Always practise first. Nothing uses IBM time unless you add `--submit`.

| File | What it does | Paper | Estimated IBM time |
| --- | --- | --- | --- |
| `setup_ibm.py` | Saves your IBM key and lists the chips you can use | | none |
| `phase_experiment.py` | Tests whether XY responds in a straight line and XX in a curve | IX | 2.7 minutes |
| `block_check.py` | Tests whether two neighbouring pairs disturb each other | IX | 1.2 minutes |
| `command_test.py` | Runs Dr. Mithilesh's two-stage Bell test on a current chip | VI, App. I | at most 2.1 minutes |
| `test_team.py` | Checks this code without IBM | | none |
| `paper/` | LaTeX for the author details and the phase results | | |

The times use IBM's rule of thumb (2 s + 0.35 ms per execution). The IBM dashboard shows the real use.

## Set up (Windows, from the repository's main folder)

    py -3.14 -m venv .venv
    .venv\Scripts\activate
    python -m pip install -r requirements.txt -r team\requirements-team.txt
    python identical_states\experiments\validate_noise.py

On Mac or Linux use `python3.14 -m venv .venv` and `source .venv/bin/activate`.

## Practise

    cd team
    python -m pytest -q
    python phase_experiment.py
    python block_check.py
    python command_test.py --trials 128

`command_test.py` is the slowest. It took several minutes on our test machine.

## Run on a real chip

    python setup_ibm.py --save
    python phase_experiment.py --submit --backend ibm_kingston
    python block_check.py --submit --backend ibm_kingston
    python command_test.py --submit --backend ibm_kingston

Before a job is sent, the results folder already holds `chip.json` (calibration and links) and
`circuits.qpy` (the compiled circuits), as Appendix N of the paper asks. `command_test.py` saves only
`chip.json`, in a folder next to its results. The phase test also reports the signed check of XX.

Each command shows the estimated time and waits for you to type YES. If the window closes while
a phase or block job is waiting, run the same script with `--resume` and the results folder.

## Rules

1. Never put your IBM key in a file, a chat or GitHub.
2. Fix the settings before a live run. Do not keep changing them until the result looks good.
3. Keep every live result, including bad ones. Copy the whole results folder to the shared drive,
   because `results/` is ignored by Git.
4. Figures titled PRACTICE SIMULATION must not go into the paper as hardware results.

## Why command_test.py exists

- The example pairs in `ibm_identity.py` belong to ibm_torino, which IBM retired on 1 April 2026.
- With the pinned qiskit-ibm-runtime 0.53.0, a job whose circuits have different shot counts stops
  with an error, and the second stage of `ibm_identity.py` needs different counts. `command_test.py`
  runs equal chunks and gives each trial its own shots. The original script is not changed.

An AI assistant wrote this code. The team must check it before using the results.

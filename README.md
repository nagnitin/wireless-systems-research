# Wireless Systems Research

Simulation experiments on channel estimation and receiver design for LDPC-coded MIMO uplinks. Two QPSK users transmit to four receive antennas. The same data and channel draws support paired comparisons of OFDM and SC-FDE.

## Experiment index

| Directory | Question | Start here |
|---|---|---|
| [pilot](pilot) | How does soft-information scaling affect decoding with known channels? | [MATLAB pilot](pilot/run_study.m) |
| [baseline](baseline) | How much does uncertainty-aware filtering contribute? | [Derivation and controls](baseline/README.md) |
| [lab1](lab1) | What does channel estimation cost? | [MATLAB results](lab1/summary.csv) |
| [lab2](lab2) | What happens when the delay support is wrong? | [Delay mismatch](lab2/README.md) |
| [lab3](lab3) | Which receiver component explains the improvement? | [Controlled comparisons](lab3/paired.csv) |
| [lab4](lab4) | Can pilots reveal the boundary between strong and weak paths? | [Adaptive selection](lab4/README.md) · [Replay audit](lab4/matlab/audit.csv) |
| [phase6](phase6) | How robust is grouping to correlation, noise estimation and off-grid cuts? | [Phase 5 prior work](phase6/prior_work.csv) · [Phase 6 results](phase6/all_methods.csv) |

## Reproduce

Use a clean checkout for experiments. Python scripts regenerate some tracked CSV files. MATLAB writes timestamped output folders for Labs 1–4 and Phase 6.

From the repository root in MATLAB R2024b with Communications Toolbox, run

```matlab
cd lab4
S4 = dinis_lab4;
cd ../phase6
S6 = dinis_phase6;
cd ..
```

The MAT inputs are included. The earlier labs can be run from their respective directories with dinis_lab1, dinis_lab2 and dinis_lab3. The optional original-script wrappers need separately supplied source files in pilot/Originals. They are independent of the main experiments.

On Linux with Python 3.12 and a C++17 compiler, use a virtual environment and run

```bash
python -m pip install -r phase6/requirements.txt
python lab4/matlab/audit.py
bash phase6/run.sh
(cd phase6 && python screen.py && python extra_methods.py && python compare.py && python verify.py)
```

For the original Lab 4 Python simulation use `bash lab4/run.sh`. The Python simulations compile a local sum-product decoder. The MATLAB replay uses the toolbox decoder.

## Reading the results

![Lab 4 paired block error reduction for two waveforms](lab4/gains.png)

Positive values favor adaptive selection over a fixed split at tap 16. Read each panel on its own horizontal scale. The gain depends on the channel profile. A uniform profile can make a simpler estimator competitive.

The MATLAB comparisons cover 60,480 Lab 4 and 42,000 Phase 6 records. The additional DFT-LS and permutation benchmarks ran in Python only. A replay uses the same inputs and does not increase the independent sample count. The experiments use a custom rate-half code and simulated channels. These exploratory results do not establish novelty or performance on measured channels.

Code and analysis were developed with AI assistance. See the individual experiment notes for design choices and limitations.

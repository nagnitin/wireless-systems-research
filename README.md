# Wireless Systems Research | LDPC-coded MIMO-OFDM and SC-FDE

**[MATLAB receiver](lab4/dinis_lab4.m)** · [Results across channel profiles](lab4/summary.csv) · [Stress tests](phase6/all_methods.csv) · [Array and feedback experiments](extension/README.md) · [Reproduce the experiments](#reproduce-the-experiments)

I built a simulated uplink in which two users transmit to four receive antennas. I used the same LDPC code for OFDM and single-carrier transmission with frequency-domain equalization (SC-FDE). My question was **can the receiver use pilots to decide which delayed copies of the signal to trust?**

When the channel power dropped after tap 12, a receiver that always split the channel after tap 16 missed that change. At 8 dB, choosing the split from pilots reduced failed codewords from **123 to 98 for OFDM** and **170 to 135 for SC-FDE**, out of 720 per waveform. When the power was uniform, the receiver often found a split where none existed.

## How I chose the split

A tap represents one possible arrival delay. A weak late arrival can carry useful signal, but giving it the same weight as a strong early arrival can amplify noise. I compared three ways to handle this uncertainty.

- **Pooled** estimates one average power across all 24 taps.
- **Fixed** estimates separate powers for the first 16 taps and the last eight.
- **Adaptive** chooses between pooling and splitting after tap 8, 12, 16 or 20.

For each candidate, I held out one of the eight transmit–receive links. I estimated the power in each group from the other seven links and scored how well it predicted the held-out pilot observations. I repeated this for every link, selected the lowest total Gaussian prediction loss and refitted the weights using all eight links.

### What changed when the receiver chose its own boundary?

In the `Ratio12` channel, each early tap had 5.75 times the expected power of each late tap. The receiver selected tap 12 in **355 of 360 frames** at 8 dB. Each frame carried two codewords. A codeword counted as failed if any information bit was wrong.

| Receiver | OFDM block error rate | SC-FDE block error rate |
|---|---:|---:|
| Pooled | 26.81% | 32.08% |
| Fixed split at 16 | 17.08% | 23.61% |
| **Adaptive split** | **13.61%** | **18.75%** |
| Reference with known average tap powers | 12.50% | 17.36% |

The reference still estimates individual channel coefficients from noisy pilots. It knows the average power at each delay.

![Reduction in block error rate relative to a fixed split at tap 16, by channel profile and signal strength](lab4/gains.png)

**How to read the graph.** Points to the right of zero favor adaptive grouping. Each panel has its own horizontal scale. At 8 dB on `Ratio12`, the reduction was 3.47 percentage points for OFDM (95% interval 1.39–5.56) and 4.86 points for SC-FDE (3.06–6.81). The advantage largely disappeared when the true boundary was already at 16.

[Channel definitions](lab4/README.md) · [Selected boundaries](lab4/cuts.csv) · [Paired uncertainty intervals](lab4/paired.csv)

## Which receiver change helped most?

I separated three changes that could affect decoding. I changed how the receiver weights the channel taps, how confident it tells the LDPC decoder to be, and how the equalizer accounts for estimation error. In this experiment the true boundary stayed at tap 16, so boundary selection could not explain the improvement.

| Receiver change, applied cumulatively | OFDM failures | SC-FDE failures |
|---|---:|---:|
| Keep or discard all eight late taps together | 273 | 342 |
| Apply a continuous weight to each group | 161 | 213 |
| Adjust the bit log-likelihood ratios (LLRs) | 144 | 188 |
| Account for channel uncertainty in the MMSE equalizer | **130** | **157** |

Each column uses 720 codewords at 8 dB on `Split16`. **Changing the weights produced the largest reduction in this sequence.** Adjusting only the LLR magnitudes also helped. MATLAB verified that every hard bit decision before decoding stayed the same during that step. The decoder benefited from a change in confidence alone.

[Soft-information pilot](pilot/run_study.m) · [Receiver derivation](baseline/README.md) · [Channel estimation baseline](lab1/README.md) · [Delay mismatch](lab2/README.md) · [Controlled comparison](lab3/summary.csv)

## Does the improvement hold on unfamiliar channels?

I tested boundaries at taps 10 and 18, neither of which the receiver could choose. I also tested correlated receive antennas, estimated noise power and a smaller drop in tap power. Each configuration used 1,200 codewords at 8 dB.

**A simpler method tied the adaptive receiver on the strong tap-10 channel.** Both cross-validation and in-sample maximum likelihood produced 208 OFDM failures and 261 SC-FDE failures. The fixed split produced 269 and 316. The benefit here came from allowing the split to move. These results do not establish an advantage for cross-validation over maximum likelihood.

**Fewer unnecessary splits did not always mean fewer decoding errors.** On a uniform channel, a power-ratio test reduced unnecessary splits from 45.33% to 4.17% of frames. With a weaker power drop at tap 10, the same test increased SC-FDE failures from 367 to 379. This trade-off is the main open question.

[MATLAB stress test](phase6/dinis_phase6.m) · [All seven methods](phase6/all_methods.csv) · [Paired comparisons](phase6/paired.csv) · [Related work](phase6/prior_work.csv)

## How I kept the comparisons fair

- **Signal model.** Both waveforms use QPSK, 256 tones, a custom rate-1/2 LDPC code and 32 disjoint pilot tones per user. The reported data $E_b/N_0$ excludes pilot and cyclic-prefix energy.
- **Paired trials.** Within each comparison, receivers share the transmitted bits, channel and noise. I resampled whole frames within each seed 5,000 times to estimate pointwise 95% intervals, keeping both users together.
- **Independent implementations.** I replayed the saved inputs in MATLAB R2024b and compared them with Python and a C++ sum-product decoder. The selected boundaries and error counts matched across [60,480 adaptive-study records](lab4/matlab/audit.csv) and [42,000 stress-test records](phase6/matlab/audit.csv). Replaying the same inputs adds no independent trials. The original Phase 6 DFT-LS and permutation comparisons ran in Python only.

## How much feedback helps?

I compared linear SC-FDE with up to four equalizer passes. The receiver feeds soft symbol estimates back to the equalizer after each pass. At 8 dB, a follow-up with fresh random seeds gave these [failed codeword counts](extension/holdout.csv) out of 2,400 per condition.

| Channel profile | OFDM | Linear SC-FDE | Pass 2 | Pass 3 | Pass 4 |
|---|---:|---:|---:|---:|---:|
| TDL-A | 520 | 550 | 489 | 485 | 484 |
| TDL-C | 305 | 329 | 234 | 242 | 227 |

The second pass accounted for about 93% of the total reduction in failures on both profiles. The [paired intervals](extension/holdout_pairs.csv) for the additional benefit of passes 3 and 4 include zero. I would test a two-pass baseline against a receiver that decides when to stop using its own confidence estimates.

![SC-FDE error rates by array size and feedback pass](extension/results.png)

Across the [array tests](extension/summary.csv), maximum likelihood and cross-validation differed by at most one failed word out of 240 per condition. Results depended strongly on whether the total received power or the power per antenna stayed constant.

The [MATLAB replay](extension/run_extension.m) matched the selected boundaries and error counts for [2,880 rows](extension/replay.txt) covering all 240 initial configurations. The full sweep and the separate 30-seed follow-up ran in Python and C++. See the [experiment checklist](EXPERIMENT_PLAN.md) for settings, evidence and open questions.

## Reproduce the experiments

Use a clean checkout for experiments. Python scripts regenerate some tracked CSV files. MATLAB writes timestamped output folders for Labs 1–4 and Phase 6.

From the repository root in MATLAB R2024b with Communications Toolbox, run the main comparisons

```matlab
cd lab4
S4 = dinis_lab4;
cd ../phase6
S6 = dinis_phase6;
cd ../extension
extResults = run_extension; % rewrites matlab_replay.csv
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

For the array sweep, feedback tests and independent follow-up, see the [extension reproduction instructions](extension/README.md#reproduction-and-scope).

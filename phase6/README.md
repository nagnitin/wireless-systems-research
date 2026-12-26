# Phase 5 and 6 experiment guide

Start with all_methods.csv. Filter Profile to Cut10 and Wave to OFDM. Failed counts words with at least one incorrect information bit. BLER divides Failed by 1,200. BER counts individual information-bit errors. Split is the proportion selecting two groups, not the probability of recovering the true boundary. For DFT-LS, Choice=0 is a placeholder for no split.

[Extended comparisons planned for 30 December and validation review for 31 December](../EXPERIMENT_PLAN.md)

## Design

The 8 dB stress test uses 600 paired frames per scenario, 120 for each seed from 501 through 505. The same underlying draws feed every scenario, method and waveform at each frame index. Subsets are dependent. The uplink has two QPSK users, four receive antennas, 256 tones, 32 disjoint pilots per user, and a custom rate-1/2 sparse code with up to 25 decoding iterations. Data Eb/N0 excludes pilot and prefix energy. No Doppler, interblock interference or fractional delays. The channel remains fixed through training and data. Each antenna link has 24 Gaussian taps with expected summed power 1/4.

- Flat means equal tap powers. Cut10 and Cut18 change power after tap 10 or 18, with an early/late ratio of 5.75 per tap. Weak10 uses 2. These cuts are absent from the receiver's candidate list of 8, 12, 16 and 20.
- Corr applies receive covariance 0.7 raised to antenna separation. The detector still uses a scalar uncertainty term and the held-out links are dependent.
- Cut10Est estimates tap noise using the eight unused delay bins per link after the pilot inverse FFT. This assumes the maximum support is correct. The mean estimated/true variance ratio was 1.00259. The other cases supply true noise.

## Implementations

Pool and Fixed16 fit one and two groups. ML minimizes in-sample Gaussian negative log likelihood over the five partitions. CV uses leave-one-link-out predictive likelihood from Lab 4. For noisy group power v floored at tap noise q, the shrinkage weight is 1 − q/v. The equalizer uses a regularizer 32q + 2q times the sum of weights, meaning 32q + 2q·sum(weights).

Guard permits CV if any of four early/late mean energy ratios exceeds its one-sided F threshold at 0.05/4. Otherwise it pools. With independent equal-power circular Gaussian samples the two groups at cut c have 16c and 16(24−c) real degrees of freedom. The union bound controls false splits under those assumptions. Correlation breaks that calibration.

PermCV instead compares the maximum standardized early energy excess over all cuts to 199 random reorderings of the 24 tap energies, holding all eight links together at each delay. It permits CV for a Monte Carlo p-value at most .05. This relies on exchangeable delay vectors under the null. It runs after inspecting the first guard and remains exploratory. Both screens allow the CV-selected cut, which may differ from the strongest test location. Both favor earlier power.

DFT-LS keeps all 24 observed pilot taps without shrinking. It uses the common equalizer rule with unit weights. It is a benchmark for truncation, not an exact reproduction of another study's end-to-end receiver. The ML rule is a likelihood benchmark, not symbol-level ML detection.

## How to reproduce

Use a fresh working copy. In MATLAB R2024b with Communications Toolbox, run S = dinis_phase6; from the extracted directory. This loads the five saved MAT inputs and compares five receivers against the original Python/C++ frame logs. MATLAB profile order is Flat, Cut10, Cut18, FlatCorr, Cut10Corr, Cut10Est, Weak10. Methods are Pool, Fixed16, ML, CV, Guard. Waves are OFDM then SC-FDE.

On Linux with Python 3.12, the packages in requirements.txt and g++, bash run.sh rebuilds the decoder and main logs. Run python extras.py to regenerate the MAT inputs. Run python screen.py for the independent 25,000-frame selection test and 31 timing batches of 100 frames. Timings are Python microseconds per frame for fitting alone and depend on hardware. Run python extra_methods.py and python compare.py for two additional Python benchmarks. PermCV directly selects the appropriate CV or Pool output for the same frame, since every subsequent operation is identical. DFT-LS is decoded separately.

paired.csv gives A minus B in BLER percentage points. perm_pairs.csv gives baseline minus PermCV. Positive favors the second method. Intervals use 5,000 paired frame bootstrap samples within seeds and retain both users. screen_intervals.csv uses Wilson intervals. All are pointwise and exploratory. Identical observed errors cannot prove equivalence. The channel-only sample is independent of the coded tests. No timing figures represent deployment latency.


## Readout

All 42,000 primary records were replayed in MATLAB R2024b. See matlab/audit.csv and matlab/stress.png. Additional methods ran in Python only. The strong step at 10 shows gains versus Fixed16, but the simpler likelihood selector matches CV on both aggregate failure rates here. The guard increased weak-step SC-FDE failures by 1.00 percentage point compared with CV (paired 95% interval 0.33 to 1.75). Do not equate fewer spurious splits with reliably lower BLER.

prior_work.csv maps five relevant studies to this implementation. It is a targeted comparison of techniques. It does not establish priority, reproduce each published design or establish a new algorithm. The open technical question is whether controlling extra splits offers a useful accuracy and complexity trade-off against ML over a wider range of channel statistics.

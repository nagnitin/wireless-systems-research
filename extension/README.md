# Pilot-based channel estimation and iterative SC-FDE

Can a two-user uplink recover most of the benefit of four equalizer passes with just two? At 8 dB, the second pass accounted for 61 of the 66 net failures avoided on TDL-A and 95 of 102 on TDL-C. These results support testing a two-pass receiver as a lower-cost baseline. They do not establish statistical equivalence.

![Receiver results](results.png)

## Independent follow-up at 8 dB

Each entry counts failed 256-bit information blocks out of 2,400 per profile. The same 1,200 two-user frames are used for every column within a row. Seeds 701–730 were reserved for this follow-up after inspecting the initial sweep. These results come from Python and C++.

| Profile | OFDM | Linear SC-FDE | Pass 2 | Pass 3 | Pass 4 | BLER reduction from 1 to 4, percentage points (95% interval) |
|---|---:|---:|---:|---:|---:|---:|
| TDL-A | 520 | 550 | 489 | 485 | 484 | 2.75 (1.88 to 3.63) |
| TDL-C | 305 | 329 | 234 | 242 | 227 | 4.25 (3.33 to 5.17) |

The extra reduction from pass 2 to 4 was 0.21 points on A (−0.38 to 0.79) and 0.29 on C (−0.17 to 0.79). Feedback can hurt individual frames. On C, 113 frames improved from pass 1 to 4 and 14 worsened. See holdout.csv and holdout_pairs.csv. Intervals use 10,000 paired resamples of whole frames within each seed. They are pointwise, conditional on the simulated model and the chosen interleaver.

## Array size and selection

With fixed total expected channel power per user, each link has power 1/R. With fixed power per antenna it has power 1/4. The four-antenna control is shared. At 8 dB, linear SC-FDE with cross-validation (CV) lost 53, 33, 52, 171 and 240 words out of 240 as R increased from 4 to 64 at fixed total power. At fixed branch power it lost zero words at R ≥ 8 in this sample. Zero errors give limited information about rare failures. A fixed pilot budget leaves weaker individual links harder to estimate. A pilot-energy sweep with perfect channel knowledge as a control would help isolate this effect.

Across the array sweep, maximum likelihood (ML) and CV differed by at most one failed word per condition. At R=64 median selection time was 16.45 microseconds for ML and 28.28 for CV. ML is a useful simpler baseline on this stepped profile. The first ten taps have 5.75 times the expected power of each remaining tap.

The stress test used flat, stepped, A and C profiles at 6, 8 and 10 dB. The candidate cuts are no split, 8, 12, 16 and 20. CV holds out one antenna-user link at a time. Guard permits CV splitting only after an upper-tail F test across four cuts with Bonferroni correction. Perm uses 199 random permutations of delay-bin energies and a maximum early-energy statistic. Both gates use a nominal 5% level. Only Flat has an unambiguous false-split rate. At 8 dB, CV split 55/120 flat frames and each safeguard split 7/120. All three had 85 failed SC-FDE words. On TDL-A and C, Guard matched CV at 8 dB and Perm lost one extra word on A. Correlated delay bins complicate calibration.

## Reference settings and signal model

- Previous MATLAB controls at 8 dB, two users, four antennas, 250 frames per seed. Lab 1 seeds 102–104 gave 249 SC-FDE failures with pilot LS and 141 with aware MMSE. Lab 2 seeds 201–203 at 8% late power gave 706 with LS16 and 338 with group MMSE. Each comparison used 1,500 words. These counts come from the [earlier labs](https://github.com/nagnitin/wireless-systems-research), with different channel assumptions from this extension.
- Each user sends 256 unit-energy QPSK symbols with a custom rate-1/2 LDPC code and up to 25 sum-product iterations. Data Eb/N0 excludes the separate 32 unit pilots per user and the prefix. Counting pilots adds 10 log10(288/256) = 0.512 dB to transmitted energy per information bit. A separate training block also costs airtime.
- [3GPP TR 38.901 V19.3.0](https://www.etsi.org/deliver/etsi_tr/138900_138999/138901/19.03.00_60/tr_138901v190300p.pdf), Tables 7.7.2-1 and 7.7.2-3 supply relative powers and delays. Independent block Rayleigh rays, 200 ns nominal RMS spread, 7.68 MHz sampling, energy-normalized nine-sample Kaiser-windowed sinc per ray, beta 5, common four-sample shift. Last filter indices are 22 and 21, within 24 retained bins. A 32-sample prefix is assumed through circular convolution. The pilot spacing of eight tones gives a 32-bin alias period. Clean pilot recovery is asserted per run. No mobility or full 3GPP system simulation is implied.
- Pass 1 is checked against linear soft outputs. Later passes use the FFT of soft QPSK means from tanh of half the real and imaginary bit log-likelihood ratios. Reliability is the mean absolute tanh across both bit streams per user. The filter uses 1 minus squared reliability as its residual symbol variance. It normalizes the mean diagonal gain, subtracts predicted residual interference and approximates the output variance. Channel uncertainty uses twice the pilot noise variance per tap times the sum of shrinkage weights. Decoding measures each pass independently. No decoded bits feed back.

## Reproduction and scope

Run in a copy of this directory. MATLAB R2024b with Communications Toolbox can run **extResults = run_extension** directly. The included input files cover frames 0–3 from each seed 601–603 across 240 configurations. The saved MATLAB replay matched all 2,880 rows on cut, raw errors and both decoded counts. Maximum channel MSE difference was 2.91e-16. See replay.txt, reference.csv and matlab_replay.csv. The 30-seed follow-up was run separately in Python and C++.

On Linux with Python, Bash and g++ use the following commands from this directory.

```bash
python -m pip install -r requirements.txt
bash run.sh
bash confirm.sh
python validate.py
python benchmark.py
python plot.py
```

To regenerate replay inputs run python replay_inputs.py with argument 4 for the supplied subset or 40 for all initial frames. This replaces the reference and input files. Rerun MATLAB to match the chosen subset.

The six array and stress logs contain 28,800 frame-condition rows, with 120 frames per configuration. All 480 overlapping control pairs matched. summary.csv includes BER, BLER, split rate and runtime. paired.csv reports each named method minus CV pass 1 in percentage points with 5,000 paired within-seed bootstrap draws. Negative BLER differences favor the named method. The 30 confirm logs add 12,000 rows. Repeated evaluations share frames and cannot be treated as independent samples.

Fit_us includes selection and weight calculation. Receiver_us is cumulative per frame through decoding, including earlier passes and intermediate bookkeeping, excluding pilot extraction. Parallel worker timings are approximate. median_us.csv isolates selection in a single process with 21 randomized repetitions after three warmups on batches of 40 frames. Timings are machine-specific.

The related-work table includes earlier work on IB-DFE robustness. Novelty remains open. A useful next test would compare a fixed two-pass rule with a reliability-based stopping rule on unseen delays, pilot energies and spatial correlations.

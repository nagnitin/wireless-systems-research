# Lab 4 | Can pilots reveal where the channel changes?

Nitin Ranjan Nag • 26 December 2026 • exploratory study for discussion with Professor Rui Dinis

## Main result

Start with gains.png. Read each panel separately because the horizontal scales differ. A positive point means fewer failed codewords with adaptive grouping than when always splitting after tap 16. In Ratio12, the adaptive receiver improved both waveforms at every tested data Eb/N0. The advantage was largest at 7 dB. There was little benefit when the correct split was already 16. Under uniform power, selection frequently found a spurious boundary. This experiment cannot establish superiority on arbitrary channels or publication novelty.

| Ratio12 | OFDM gain in percentage points [95% interval] | SC-FDE gain |
|---|---|---|
| 7 dB | 10.42 [8.06, 12.92] | 9.17 [6.53, 11.94] |
| 8 dB | 3.47 [1.39, 5.56] | 4.86 [3.06, 6.81] |
| 9 dB | 1.53 [0.42, 2.78] | 1.53 [0.28, 2.92] |

At 8 dB Ratio12, OFDM went from 123 to 98 failures and SC-FDE from 170 to 135 per 720 codewords. The receiver selected cut 12 in 355/360 frames. Uniform at 8 dB yielded 189/360 pooled decisions and 171 unnecessary splits. OFDM BLER rose from 25.56% to 26.53% in this control. The paired interval for improvement was −2.08 to +0.14 points, so the direction is uncertain. The study did not test equivalence.

## How it works

A tap represents one delay. A pilot is a known signal used to estimate the channel. We consider one group of 24 taps or two groups split after 8, 12, 16 or 20. For each choice, hide one of the eight antenna links. Estimate the noisy power v of each group from the other seven links, with a floor at pilot noise q. Score each hidden complex observation z by log(v) + |z|²/v. Sum over delays and all eight held-out links. Choose the lowest score, breaking ties in the listed order. This predicts variance, since the complex channel itself has mean zero.

Refit on all links and shrink each group by 1 − q/v. All four receivers use the same linear equalizer rule with effective variance n + 2q times the sum of weights (i.e. n + 2q·sum(weights)). Pooled always uses one group. Fixed16 implements Lab 3 GroupFull. KnownPDP knows the expected power per tap and still sees noisy pilots. Only Adaptive selects the split. The model assumes known noise n, q=n/32 and independent antenna links.

## Design and limits

Two users, four antennas, QPSK, 256 tones, 32 unit pilots per user, 24 independent Gaussian delay taps, expected link power 1/4. Static circular channel, rate-1/2 custom LDPC, 256 information bits per user, up to 25 sum-product iterations. Pilot and prefix energy excluded from data Eb/N0. Ratio profiles fix the early/late power ratio per tap at 5.75. Tail profiles place 8% of total power after the cut. Tail16 equals Ratio16 and is counted once. Exponential uses exp(−delay/5). Uniform has equal power. True step boundaries are in the candidate set, a favorable assumption.

Each condition has seeds 401–403 with 120 frames each. Common draws across profiles, methods and waveforms within each seed and SNR enable paired comparisons. The 60,480 rows are repeated evaluations, not independent trials. paired.csv subtracts adaptive BLER from the baseline in percentage points. The 5,000 percentile bootstrap draws resample frames within seed, keeping both users together. Intervals are pointwise, exploratory and unadjusted for multiple comparisons. Identical observed outcomes can produce zero-width intervals. BLER counts a failure when any information bit is wrong.

A batched Python microbenchmark took median 16.57 microseconds per frame for adaptive fitting versus 2.22 for fixed grouping (about 7.5 times as long). See timing_us.csv for 51 batches of 10 repetitions of 120 frames. This measures fitting alone on synthetic inputs and depends on the hardware and implementation. Fit_us in the run logs records shared fitting time during parallel simulation, repeated for each method and waveform.

## Reproduce and audit

The supplied results came from Python 3.12 and the project's C++ sum-product decoder. MATLAB R2024b replay passed. See [the validation logs](matlab/README.md). The interleaver uses NumPy seed 2412 and may differ from Lab 3. Compare methods within this run.

- MATLAB R2024b with Communications Toolbox — extract everything into a writable directory, set it as the current folder and run S = dinis_lab4; . The function loads all nine input MAT files, writes a new Adaptive_ folder, checks selection and channel MSE against the supplied CSVs and reports any failure-count differences. Investigate discrepancies before citing MATLAB results.
- Linux — in a fresh extracted copy with Python dependencies in requirements.txt and g++ installed, run bash run.sh. It regenerates the inputs and outputs. Timings will vary. The compiled library is built locally.
- To audit existing logs without recompilation, run python analyze.py and python check.py. The latter uses direct tap-domain observations and explicit link deletion to check 7,560 cuts and adaptive MSE values. It does not independently decode.
- summary.csv contains all 168 conditions. cuts.csv counts selected boundaries, with 0 meaning pooled. Each run CSV has the selected cut copied across methods for pairing. Raw counts hard coded-bit errors out of 1024, Err1 and Err2 count information errors out of 256 per user. MATLAB profile order is Ratio12, Ratio16, Ratio20, Tail12, Tail20, Exponential, Uniform. Wave order is OFDM, SC-FDE. Method order is Pooled, Fixed16, Adaptive, KnownPDP.

## Proposed roadmap

Phases 1–4 cover the channel-estimation baseline, delay mismatch, controlled comparisons and this adaptive pilot experiment. Phase 5 should compare published alternatives and seek supervisor feedback. Phase 6 should test off-grid boundaries, correlated antennas, estimated noise and a conservative preference for pooling on fresh seeds, with matched runtime measurements. Phase 7 covers the manuscript and reproducibility review. This plan is provisional. No supervisor approval or novelty claim is implied.

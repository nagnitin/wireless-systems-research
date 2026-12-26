# Lab 3 | Which part of the receiver matters?

Nitin Ranjan Nag • NOVA internship • exploratory simulation • 26 December 2026

## Read the experiment in four steps

1. A transmitted symbol reaches the receiver along paths with different delays. Here 24 complex numbers (taps) represent those paths for each antenna link. Known pilot symbols reveal a noisy version of the taps. Look for Z in dinis_lab3.m.
2. Weak late taps may mostly contain noise. Switch keeps all or none of the final eight. GroupBasic estimates the average power in each group and reduces the amplitude of noisier taps continuously. Compare these two rows to test weighting under a common thermal-noise-only detector.
3. An LDPC decoder uses both a bit guess and the strength of that guess. GroupLLR keeps the GroupBasic equalizer and changes only the confidence (log-likelihood ratio magnitude). MATLAB checks that every pre-decoding sign stays identical. The decoder may still produce different answers.
4. GroupFull also changes the linear equalizer to account for uncertainty. Compare GroupLLR with GroupFull for the incremental effect including the corresponding output variance. Compare Pooled with GroupFull to ask if the split itself earns its complexity under the same uncertainty rule. KnownPDP gets the true average power at each delay but still observes noisy pilots.

## Reproduce

Extract to a writable directory. In MATLAB R2024b with Communications Toolbox, run S = dinis_lab3; from that directory. Each run creates a new Robust_ timestamped directory next to the function. To audit the supplied run, run python verify.py with NumPy and pandas installed. To audit a new run, copy verify.py into its output directory first. It regenerates verified.csv and paired.csv. The supplied MATLAB figure uses a linear percentage axis. Refer to counts for small rates.

## Simulation choices

This extension is a proposed experiment. Two users send QPSK to four receive antennas. Each user has 256 information bits and 512 coded bits per frame, using a custom rate-1/2 sparse code, a fixed permutation and up to 25 decoding iterations. The linear receivers use 256 tones with ideal circular convolution and no channel evolution between training and data. Each user gets 32 unit pilots on disjoint combs. The data Eb/N0 excludes pilot and prefix energy. Complex Gaussian taps are independent with expected total link power 1/4. Split12, Split16 and Split20 place 92% of power uniformly before the named cut and 8% uniformly after it. Exponential uses exp(-delay/5). Uniform gives each delay equal power. The receiver always splits after 16.

Known noise variance n gives pilot tap noise q = n/32. Average noisy power over eight links and each group, subtract q, and clip at zero to get estimated power p. The weight is p/(p+q). The estimated extra receive variance is twice q times the sum of tap weights. This plug-in approximation neglects uncertainty in estimated powers and mismatch within groups. The known-profile check compares empirical channel MSE against q times the sum of known-profile weights within 6% relative tolerance.

## Reading the data

frames*.csv uses numeric codes in this order, starting at 1.

- Profile — Split12, Split16, Split20, Exponential, Uniform
- Wave — OFDM, SC-FDE
- Method — Switch, Pooled, GroupBasic, GroupLLR, GroupFull, KnownPDP

Raw counts coded-bit hard errors out of 1024. Err1 and Err2 count information-bit errors out of 256 each. A failed word has at least one wrong information bit. BLER is the fraction of failed words. BER is the fraction of wrong information bits. MSE is the mean squared frequency-response error per link and tone.

The 360 frames per condition use three seeds with 120 frames each. Conditions at one Eb/N0 reuse the underlying random draws, so do not count them as independent replications. In paired.csv a positive A_minus_B_pp means B reduced BLER in percentage points. The 95% percentile intervals resample paired frames within seeds 5,000 times, keeping both users together. These are exploratory pointwise intervals without multiplicity adjustment. Sparse failures and zero differences can make bootstrap intervals misleading. A zero count cannot establish error-free operation.

## Literature boundaries

Approximate delay profiles for pilot-based LMMSE estimation and error-aware soft MIMO detection have precedents. These two starting points do not constitute a systematic review.

- [Pilot-Based LMMSE Channel Estimation for OFDM Systems With Power–Delay Profile Approximation](https://ieeexplore.ieee.org/abstract/document/5204227)
- [Soft-Output MIMO Detectors with Channel Estimation Error](https://scholarworks.aub.edu.lb/items/c257ce96-7e03-48d2-9749-936b0241361a)

## Findings from this run

At 8 dB, the table shows the reduction in block error rate from Pooled to GroupFull in percentage points with pointwise 95% paired intervals. Positive values favor grouping.

| Profile | OFDM | SC-FDE |
| --- | --- | --- |
| Split12 | 12.36 [9.44, 15.28] | 10.69 [8.06, 13.33] |
| Split16 | 10.28 [7.64, 13.06] | 12.22 [9.58, 14.86] |
| Split20 | 1.39 [0.00, 2.92] | −0.28 [−1.53, 0.97] |
| Exponential | 14.17 [11.25, 17.09] | 15.56 [12.92, 18.33] |
| Uniform | 0.42 [−0.42, 1.25] | 0.00 [−1.11, 1.11] |

In Split16 at 8 dB, the sequence Switch → GroupBasic → GroupLLR → GroupFull gave 273 → 161 → 144 → 130 failed OFDM words and 342 → 213 → 188 → 157 failed SC-FDE words out of 720 each. Most of the reduction came from changing the weights along this sequence. Effects can depend on the order of changes. Confidence correction alone sometimes increased failures at 6 dB. At 10 dB the small counts limit precision.

The exponential case still leaves room for improvement. GroupFull failed on 16.67% of OFDM words versus 7.64% with KnownPDP. The fixed split cannot describe a smooth decay well. Moving the true split also changes the per-tap contrast because tail power stays fixed. The present run cannot isolate the effect of boundary mismatch alone.

## Proposed follow-up

Hold the early-to-late power ratio per tap at 5.75 (the Split16 value), move the cut to 12, 16 or 20 and normalize the total power. Keep the existing fixed-tail family as a separate test. Compare pooling, fixed split, and pilot-only selection among pooling and candidate cuts. Choose the model by predicting held-out pilot observations across antenna links before refitting on all links. Keep true tap powers out of model selection. Freeze the rule before running fresh seeds. Evaluate paired BLER at 7, 8 and 9 dB, include flat and exponential controls and record computation time. Confirm the direction with Professor Dinis before treating it as the paper topic.

# Lab 1 | How does an imperfect channel estimate affect decoding?

26 December 2026 · MATLAB R2024b · First guided experiment for Nitin Ranjan Nag

The assistant prepared and ran this extension on the Windows MATLAB installation. The original pilot was supplied in the project handoff. These are simulation results for study, with no claim of independent student validation, supervisor endorsement or novelty.

## Start with one row

Open summary.csv. Find SC-FDE, Pilot LS, 8 dB. Of 1,500 decoded words, 249 contained at least one wrong information bit. Divide 249 by 1,500 to obtain 16.60% block error rate (BLER). The information bit error rate (BER) is only 0.893% because each word carries 256 bits and many survive even in failed words. Compare Aware MMSE on those same transmissions. It failed on 141 words (9.40%). That difference is 108 fewer failures in total.

## Follow a signal in dinis_lab1.m

1. The transmitter adds redundancy with the same custom rate-half LDPC code as run_study. Each 256-bit message becomes 512 bits, then 256 QPSK symbols. LDPC is the error-correcting code.
2. Two users share four receive antennas. The channel H mixes the users and introduces delayed copies. MATLAB knows H because it generates the simulation. A practical receiver has to estimate it.
3. Find Y and P. Y is received data. P is the least-squares channel estimate from separate known pilot tones. Each user occupies 32 distinct frequencies in a training block. The inverse FFT finds the delayed paths. Keeping 16 taps rejects noise outside the assumed delay window. The phase term compensates the second user's frequency offset.
4. OFDM places symbols directly on frequency bins. SC-FDE spreads them using an FFT, then returns to the symbol domain after equalization. The MMSE filter W separates the streams while limiting noise amplification.
5. The sign of a log-likelihood ratio (LLR) gives the bit decision. Its magnitude expresses confidence. Compare Shrinkage and LLR correction. Their raw decisions are identical by assertion. The LDPC decoder can still make different decisions because it uses confidence as well as sign.
6. The receiver names correspond to j=1 through 5. Perfect CSI uses the true H. Pilot LS trusts P. Shrinkage scales P by beta using known channel statistics. LLR correction keeps the same filter and increases the predicted residual variance. Aware MMSE also changes the filter regularization from n to n+delta. Delta is the predicted contribution of both users' estimation errors.

## Reproduce and inspect

Open the extracted folder as MATLAB's Current Folder. Communications Toolbox is required. Run the full function, not an isolated section.

```matlab
S = dinis_lab1;
disp(S(S.dB==8,:))
```

For an immediate inspection without rerunning, use the included output.

```matlab
S = readtable('summary.csv','TextType','string');
disp(S(S.Wave=="SC-FDE" & S.dB==8,:))
```

A fresh run creates a timestamped folder beside the function. To inspect a single transmission, place a breakpoint on the W calculation and compare H(1,1,1), P(1,1,1), F(1,1,1), n and reg as j advances. Do not change the true channel while comparing receivers.

## What the evidence supports

Three seeds (102–104), 250 independent frames per seed at each data Eb/N0 and two users per frame give 1,500 words per receiver and waveform at each point. Users in the same frame share conditions. The optional verify.py (Python with NumPy and pandas) checks the CSV totals and generates paired.csv using 5,000 within-seed paired frame bootstrap resamples. Positive differences favor Aware MMSE. Intervals are exploratory and pointwise.

At 8 dB versus Pilot LS, OFDM improved by 2.47 percentage points (95% interval 1.20 to 3.74) and SC-FDE by 7.20 (5.60 to 8.73). Against LLR correction alone, the OFDM interval spans zero. At 4 dB nearly every estimated-channel word failed. Zero observed failures for perfect SC-FDE at 8 dB does not imply a zero underlying rate.

The known 16-tap uniform delay profile, known noise variance, custom code, linear equalization and assumed sufficient cyclic prefix limit generalization. Training consumes one block per data block. Eb/N0 excludes training and prefix energy. These results are separate from the Python simulation and do not test iterative feedback.

## Next controlled question

If the real channel has 24 taps and the estimator retains 16, what happens to BLER? Separate the true and assumed lengths before changing either. Keep total channel power, pilot energy and data fixed. Compare a matched 16-tap control with 24-tap channels estimated using 16 and 24 taps. The current zero-noise and MSE checks assume matched support and must be adapted for that experiment.

# Separating channel estimation, soft decisions and equalization in coded MIMO uplinks

Research continuation for Nitin Ranjan Nag · 24 December 2026 · exploratory results

**Main finding.** Under a known uniform 16-tap channel model, recalculating the filter with the posterior error variance reduced held-out block errors beyond correcting only the soft decisions. At 8 dB the additional gain was about one percentage point for each waveform. The remaining gap to perfect channel knowledge is considerably larger. The practical question is whether one can estimate the required uncertainty when the assumed channel support is wrong.

### What to keep and what to correct

- Test_OFDM uses 512 tones, 1,000 blocks, conjugate combining and division by channel power. The wrapper switches the incomplete REAL branch to the defined 32-tap XTAP branch. For the archived single-branch BER, the largest absolute deviation from 0.5(1−√(γ/(1+γ))) was 0.000635. This checks the marginal Rayleigh model. There are no measured channel data.
- Test_SC_FDE uses 256 symbols, 32 taps and five iterations. At 8 dB the archived BER falls from 0.01546 to 0.001029. Line 123 uses the transmitted data for feedback reliability. Label this an oracle benchmark. The supplied block-transmission chapter, equations (2.68)–(2.70), gives a practical starting point using tanh(|LLR|/2) averaged over the real and imaginary bits.
- Test_SC_FDE_mMIMO uses two streams and four receive antennas, 16 taps, 100 blocks and MRC, EGC, ZF and conventional iterative block detection. At lines 125, 178, 207 and 254 the complex distance divided by two gives √2 for a double bit flip. Discard the exported ZF curve as a BER benchmark. The wrapper here changes only counting, helper case and plotting. A rerun is pending. Also examine the iterative filter regularizer. With the supplied FFT and Eb=R*N, noise relative to a stream's FFT power is R/(2γ), while the CIB expression uses 1/(2γ) with unnormalized channels. Test both explicitly. Distance to the nearest hard decision can also underestimate error power.
- The original helpers compute a Gaussian tail, a rectangular window and binomial coefficients. Neither original uncoded SISO curve is a matched control for the new uplink. The file name mMIMO does not establish massive-array performance.
- The Johnson tutorial motivates separate checks of parity, extrinsic messages and graph cycles. The custom matrix has 16 four-cycles, counted as the sum over distinct column pairs of choose(shared checks,2). This can correlate messages. No causal claim about an error floor follows.

## Signal chain and derivation

1. Each user sends 256 independent bits. The parity-check matrix [A B] uses three permutations in A and a lower bidiagonal B. XOR the three contributions then accumulate modulo two to solve for parity. Apply a fixed common interleaver and map adjacent bits to (±1 ± j)/√2. One 512-bit word fills 256 QPSK symbols. The original FFT-length conflict is avoided with a custom code.
2. OFDM puts symbols directly on tones. SC-FDE takes a unitary FFT first. Use the same bits, channels and frequency-domain data noise for the two waveforms and every receiver. Model circular convolution with sufficient prefix and no time variation within a frame. Each receive link has 16 independent complex Gaussian taps with power 1/64 each. Expected column energy is one. At rate 1/2 with QPSK, data-only complex noise power n = 10^(−dB/10).
3. A separate training symbol carries 32 unit pilots per user on tones 8m and 8m+4 respectively. Other tones are silent. Apply a 32-point inverse FFT, keep taps 0–15, undo the comb offset phase and FFT to 256 tones. The LS error per frequency coefficient is q = 16n/32. With prior variance 1/4, the posterior mean F = β H_LS, β = 1/(1+4q), has error variance βq. Two independent streams contribute δ = 2βq. Conditioning is on the pilots. Errors across tones remain correlated.
4. Compute W = (FᴴF + λI)⁻¹Fᴴ. For OFDM let s be one element of Wy and g the corresponding diagonal of WF. For SC-FDE take the unitary inverse FFT of Wy and average g over tones. Let w be the squared row norm of W, averaged over tones for SC-FDE. With unit-covariance input and matched λ, the output power equals g. Removing the desired power g² leaves v = g(1−g). With a thermal-only filter and extra disturbance δ, use v = g(1−g) + δw. For SC-FDE subtract the square of the mean gain, preserving residual intersymbol interference.
5. Use complex soft metric 2√2 gs/v. Its real and imaginary parts are bit LLRs, positive for zero. Undo the permutation. The scalar Gaussian likelihood is approximate even when the second moments are right. Run flooding sum-product for at most 25 iterations, stop on parity, and compare recovered information bits to truth. A failed word has at least one information error. Raw BER measures coded-bit hard decisions before decoding. Bit log loss in bits measures confidence using log2(1+exp(−signed LLR)).
6. No LDPC messages return to the equalizer in this experiment. For a later turbo receiver, request soft outputs for every coded bit, remove the decoder input to form extrinsic LLRs, interleave, compute symbol means and variances and exclude self-feedback at the detector. Compare final-only decoding to exchange at equal total decoding work.

### Receiver keys

| Key | Channel and filter | LLR variance |
|---|---|---|
| ideal, ideal1.5 | True H, λ=n | nominal or ×1.5 |
| LS | projected LS, λ=n | nominal |
| P0.75, P1.0, P1.5, P2.0 | posterior F, λ=n | nominal times suffix |
| fixed | posterior F, λ=n | nominal plus δw |
| aware | posterior F, λ=n+δ | nominal under updated filter |

The pilots cost 32/256 extra energy per user, or +0.512 dB on an energy-per-information-bit axis excluding CP. The separate training symbol occupies half the two-symbol frame. All methods reserve it, including the genie. There is no throughput claim. The simulation assumes exact support, noise power and prior. It does not model clipping, synchronization error or time-domain prefix insertion.

## Exploratory results

Independent Python/C++ simulation. Each cell below counts failed words out of 1,500 on seeds 102–104. Each seed supplies 250 independent two-user frames at each SNR. Seed 101 selected the smallest mean validation bit loss among four scalar factors separately per waveform and SNR. It selected 1.5 throughout. The pilot setup, interleaver and detector assumptions are shared across seeds.

| dB | Waveform | Ideal | LS | P1.0 | P1.5 | Fixed | Aware |
|---:|---|---:|---:|---:|---:|---:|---:|
| 4 | OFDM | 122 | 1499 | 1496 | 1499 | 1499 | 1499 |
| 4 | SC-FDE | 186 | 1499 | 1497 | 1497 | 1497 | 1497 |
| 6 | OFDM | 8 | 1178 | 1085 | 1079 | 1083 | 1059 |
| 6 | SC-FDE | 7 | 1253 | 1120 | 1109 | 1115 | 1098 |
| 8 | OFDM | 2 | 155 | 128 | 123 | 117 | 100 |
| 8 | SC-FDE | 1 | 260 | 187 | 184 | 181 | 162 |

At 8 dB the aware-minus-fixed BLER differences were −1.13 percentage points for OFDM (95% interval −2.00 to −0.33) and −1.27 for SC-FDE (−2.20 to −0.33). We resampled paired frames 4,000 times within seed, retaining both users. The fixed control was added after inspecting early results. These are pointwise exploratory intervals with no multiplicity correction. At saturation a zero-width empirical interval gives little evidence about the population. The best validation bit loss need not give the lowest BLER. At 8 dB OFDM P2.0 had 113 failures versus 123 for P1.5. Do not tune again on these test results.

## Prior art and a candidate paper

The following screening used public abstracts. Check the full methods and citations before making a novelty claim.

- [Impact of Imperfect Channel Estimation on SC-FDE](https://www.it.pt/Publications/PaperConference/13054) covers robust linear FDE and an OFDM comparison.
- [Reliability of an IB-DFE in the Presence of Channel Estimation Errors](https://it.pt/Publications/PaperConference/13055) already modifies iterative equalization for imperfect channel knowledge.
- [Soft-output MIMO detectors with channel estimation error](https://scholarworks.aub.edu.lb/items/c257ce96-7e03-48d2-9749-936b0241361a) addresses uncertainty-dependent soft detection.
- [Linear Correction of Mismatched L-values in BICM receivers](https://arxiv.org/abs/1111.7265) motivates a validated scalar competitor.
- [Joint Detection & Enhanced Channel Estimation for MIMO SC-FDE](https://www.it.pt/Publications/PaperConference/11405) already combines equalization, decoding and estimation.

**Candidate title** · Pilot residuals for calibrating LDPC-coded OFDM and SC-FDE receivers under delay-support mismatch

**Hypothesis** · A receiver can use the discarded delay bins to detect missed channel energy and decide when to expand its tap window. This could reduce BLER relative to a fixed window and calibrated scalar LLRs without additional pilot symbols. This hypothesis has yet to be tested.

For each user and antenna examine the 32 inverse-FFT pilot bins before truncation. With unit pilots the noise power per bin is n/32. Aggregate bins 16–23 across antennas, subtract the expected noise and compare against a threshold calibrated on independent 16-tap channels. Under the Gaussian noise-only null the sum of squared magnitudes divided by n/32 has Gamma shape 32 and scale one per user. Expanding to 24 taps adds 8n/32 of LS noise per link. Use the excess-energy estimate to predict whether the missed energy exceeds that cost. Selection on the same noisy pilots can bias this estimate. Compare a split-antenna cross-fit, estimating support on other antennas and applying it to the held-out branch. Report the cost of extra estimates. Do not interpret energy beyond 32 taps without resolving comb aliasing.

1. Search IEEE Xplore and citation chains for adaptive DFT windowing, tap selection, PDP mismatch, noise debiasing, cross-fitted channel estimation, and reliability-aware turbo SC-FDE. Compare estimator assumptions, pilot overhead, decoder, and complexity. If prior work already covers the rule, treat it as a baseline.
2. Freeze the rule on new validation seeds. Use equal-power 8/16/24-tap channels, exponential profiles and weak late clusters. Hold total channel energy fixed. Include fixed 16, fixed 24, thresholded taps, estimated-PDP LMMSE, oracle PDP, scalar calibration, fixed correction and updated filtering. Compare equal training energy and duration. For 16/32/64 pilots use energy 32/M per active tone and flag aliasing when delay exceeds M.
3. Preselect SC-FDE BLER at 8 dB under a 24-tap late cluster as the primary endpoint. Evaluate 5–10 dB in 0.5 dB steps with fresh independent frames. Report paired intervals, NMSE, bit loss, information BER, decoder iterations, operations and runtimes. Plan sample size using variance of paired frame differences on a separate pilot. Publish failures and null findings. Check for regressions under matched support.
4. Repeat with a standardized rate-half QC-LDPC and multiple interleavers. A 648-bit codeword maps to 324 QPSK symbols. One clean mapping uses 324-point blocks with redesigned combs for both waveforms. Recompute pilot overhead and compare the receivers within that configuration. Evaluate feedback separately with the supplied reliability reference [IEEE 5469792](https://ieeexplore.ieee.org/document/5469792), pending full-text review.
5. Review the mismatch question before making any novelty claim. Stop short of claiming a new algorithm if an established adaptive estimator explains the gains.

## Reproduction

Keep this package separate from the uploaded archive. The new MATLAB files have been inspected but could not be run here. In MATLAB with Communications Toolbox, add this folder to the path and start in the extracted original project. Use fresh filenames.

```matlab
ref = readtable('pilot.csv');
r = run_study(200,2412,'pilot_repeat.csv');
assert(isequal(r.InfoErrors,ref.InfoErrors) && isequal(r.FailedWords,ref.FailedWords))
m = corrected_mimo(pwd);
save('corrected_counts.mat','m')
for seed=101:104
    run_csi(250,seed,sprintf('matlab_%d.csv',seed));
end
```

The MATLAB code uses its own random stream, one-based indices and toolbox decoding. Compare distributions with the independent run. Exact cross-language count agreement is not expected.

On Linux, extract a fresh copy and run `bash run.sh` from the study directory. This compiles the C++17 decoder, regenerates all data, analyzes results and runs tests. Tested components used Python 3.12.16, NumPy 2.3.5, pandas 2.2.3 and g++ 14.2.0. The reference decoder clips check products at ±(1−10⁻¹⁴). The supplied data combine an initial simulation and a deterministic replay for the fixed control. The normal script evaluates all arms together.

- paired.csv.gz contains 108,000 user-method records including the validation seed. Key by seed, db, frame, user, wave and model. The loss column is per coded bit. Raw and errors count errors out of 512 and 256 respectively.
- by_seed.csv and heldout.csv contain rates. The latter reports aware minus each row's BLER and paired interval limits in absolute probability units.
- check.py checks parity for every basis message, graph cycles, clean decoding, QPSK bit counting, pilot phases, filter moments, pairing, summary counts and a full 8 dB replay for seed 104.

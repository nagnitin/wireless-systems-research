# Wireless Systems Research | LDPC-coded MIMO-OFDM and SC-FDE

**Nitin Ranjan Nag** · Research internship under **Professor Rui Dinis**

[Main findings](#main-findings) · [Signal model](#signal-model) · [Receiver design](#receiver-design) · [Experiments](#experiments) · [Validation](#validation) · [Reproduction](#reproduce-the-experiments) · [Open questions](#open-questions)

I built a two-user wireless uplink simulator to compare orthogonal frequency-division multiplexing (OFDM) with single-carrier transmission using frequency-domain equalization (SC-FDE). Both waveforms use the same low-density parity-check (LDPC) code. This lets me change the receiver while keeping the information payload and coding rate fixed.

The central question is **how much should a receiver trust a weak, delayed copy of the transmitted signal?** Keeping a noisy path can degrade the channel estimate. Discarding a real path loses signal energy. Even when the detector gets the sign of a bit right, an inaccurate confidence estimate can affect how the decoder handles other bits in the codeword.

## Main findings

| Question | Observation at 8 dB | Evidence |
|---|---|---|
| Does channel uncertainty matter after decoding? | Accounting for uncertainty reduced SC-FDE failures from 249 to 141 per 1,500 words compared with pilot least squares. | [Known delay support](lab1/summary.csv) |
| Should the receiver keep every late path? | With 8% of the power in the last eight taps, continuous group weighting and uncertainty correction reduced SC-FDE failures from 706 to 338 per 1,500 words compared with a hard switch. | [Delay mismatch](lab2/summary.csv) |
| Can pilots locate a change in average path power? | On a channel with a drop after tap 12, the receiver selected that boundary in 355 of 360 frames. | [Boundary counts](lab4/cuts.csv) |
| Is cross-validation worth the extra computation? | On a strong drop after tap 10, maximum likelihood and cross-validation gave identical failure counts for each waveform. | [Seven-method comparison](phase6/all_methods.csv) |
| How many SC-FDE passes help? | The second pass delivered about 93% of the net reduction in failures measured by pass four on both tested delay profiles. | [Fresh-seed results](extension/holdout.csv) |

Each row describes a separate controlled comparison. The channel profiles, random seeds and sample sizes change between experiments. Compare methods **within a row** before comparing results across studies.

## Where to start

| Directory | Research question | Implementation | Saved output |
|---|---|---|---|
| [pilot](pilot/) | How does assumed noise variance affect decoding? | [Initial MATLAB study](pilot/run_study.m) | [Variance sweep](pilot/pilot.csv) |
| [baseline](baseline/README.md) | How do channel estimation errors enter the linear receiver? | [MATLAB](baseline/run_csi.m) · [Python](baseline/experiment.py) | [Held-out estimates](baseline/heldout.csv) |
| [lab1](lab1/README.md) | What changes when the receiver knows the delay window? | [MATLAB](lab1/dinis_lab1.m) | [Paired comparisons](lab1/paired.csv) |
| [lab2](lab2/README.md) | How much energy can the receiver discard safely? | [MATLAB](lab2/dinis_lab2.m) | [Summary](lab2/summary.csv) |
| [lab3](lab3/README.md) | Which part of the receiver explains the gain? | [MATLAB](lab3/dinis_lab3.m) | [Verified counts](lab3/verified.csv) |
| [lab4](lab4/README.md) | Can the receiver learn the split from pilots alone? | [MATLAB](lab4/dinis_lab4.m) · [Python](lab4/simulate.py) | [Summary](lab4/summary.csv) |
| [phase6](phase6/README.md) | What happens when the true split is missing from the candidate set? | [MATLAB](phase6/dinis_phase6.m) · [Python](phase6/simulate.py) | [Stress tests](phase6/all_methods.csv) |
| [extension](extension/README.md) | How do array size, feedback and fractional delays change the results? | [MATLAB replay](extension/run_extension.m) · [Python simulation](extension/experiment.py) | [Sweep](extension/summary.csv) · [Follow-up](extension/holdout_pairs.csv) |

The [experiment checklist](EXPERIMENT_PLAN.md) links each planned comparison to its output. The main coded studies run independently of the original teaching scripts.

## Signal model

### Transmitter and channel

The main experiments model two independent users transmitting simultaneously to an array of $R$ receive antennas. Each user sends one codeword per frame. On frequency bin $k$ the receiver observes

$$
\mathbf{y}_k = \mathbf{H}_k\mathbf{x}_k + \mathbf{w}_k,
\qquad \mathbf{H}_k \in \mathbb{C}^{R\times 2}.
$$

Each column of the channel matrix represents one user. Each row represents one receive antenna. The simulator generates the true channel to form the received signal and measure estimation error. The practical detectors use estimates from pilots.

| Parameter | Choice in the main coded experiments |
|---|---|
| Spatial streams | Two, one per user |
| Receive antennas | Four in the main comparison, then 8, 16, 32 and 64 in the array sweep |
| Information and coding | 256 information bits per user, 512 coded bits, custom rate-1/2 LDPC code |
| Modulation | Unit-energy QPSK, two coded bits per symbol |
| Block size | 256 QPSK symbols per user and a 256-point transform |
| Training | 32 unit-energy pilots per user on disjoint frequency combs in a separate training block |
| Delay support | 16 taps for the known-support control, up to 24 retained taps in the extended model |
| Decoder | Sum-product decoding with up to 25 iterations |
| Channel evolution | The channel stays fixed between training and data. Circular convolution assumes a sufficient cyclic prefix. |

**Block alignment.** A 256-bit message becomes a 512-bit codeword. Pairing coded bits into QPSK symbols gives exactly 256 symbols, so a codeword fits into one transform block without padding. The code is a custom study matrix. Its construction and short-cycle checks are documented in the [baseline notes](baseline/README.md).

**Waveform difference.** OFDM maps QPSK symbols directly onto frequency bins. SC-FDE first applies a unitary FFT to the symbol block. After spatial equalization, SC-FDE uses an inverse transform to recover the symbol sequence. OFDM can use a different gain for each tone. SC-FDE must account for the combined response across tones.

**Energy convention.** The reported $E_b/N_0$ counts data energy per information bit. With unit-energy QPSK and rate-1/2 coding, the data block uses 256 energy units for 256 information bits. Including the 32 pilots adds $10\log_{10}(288/256) \approx 0.512$ dB per user before cyclic-prefix energy. Training also consumes a separate block of airtime. The curves therefore describe decoding performance under the stated training budget, without accounting for net throughput.

### From pilots to delay taps

The two pilot combs are spaced eight tones apart, with offsets of zero and four. A 32-point inverse FFT of each user's pilot observations produces estimates in the delay domain. A phase correction removes the offset of the second comb. The 32-bin periodicity limits the unambiguous delay window.

For complex noise variance $n$ and 32 unit pilots, the noise variance in a delay bin is $q=n/32$. I model a noisy tap as $z=h+e$, where $h$ is the channel coefficient and $e$ is the pilot estimation error. For a group of delay bins $G$, the receiver averages power over the bins and antenna links.

$$
\widehat p_G = \max\left(0,\operatorname{mean}_{G,\,\mathrm{links}} |z|^2-q\right),
\qquad b_G = \frac{\widehat p_G}{\widehat p_G+q},
\qquad \widehat h=b_G z.
$$

A group whose observed power barely exceeds the noise floor receives a weight near zero. Strong groups receive weights closer to one. Pooling many bins reduces variability in the power estimate, but can hide an abrupt change between early and late paths.

## Receiver design

### Spatial equalization and confidence

Let $\widehat{\mathbf H}_k$ be the frequency response obtained by transforming the weighted taps. The linear minimum mean-square error (MMSE) receiver uses

$$
\mathbf W_k =
\left(\widehat{\mathbf H}_k^H\widehat{\mathbf H}_k+
\lambda\mathbf I_2\right)^{-1}\widehat{\mathbf H}_k^H.
$$

The thermal-noise control uses $\lambda=n$. In the two-user grouped receiver, the estimated contribution from channel uncertainty is $\delta=2q\sum_\ell b_\ell$, with one weight per retained delay bin. The uncertainty-aware filter uses $\lambda=n+\delta$. This approximation treats the fitted weights as known and ignores some correlations between estimation errors.

A bit log-likelihood ratio (LLR) carries a decision in its sign and confidence in its magnitude. The receiver restores the original coded-bit order before decoding. This distinction matters because changing the assumed residual variance can change the decoded word even if every input sign stays fixed. [Lab 3](lab3/dinis_lab3.m) checks the sign agreement explicitly.

### Choosing a delay boundary

I compared five candidate partitions of the 24 delay bins. The receiver can pool all taps or divide them into two groups after tap 8, 12, 16 or 20.

1. For each partition, estimate the noisy power in each group, bounded below by $q$.
2. Score the partition using the Gaussian loss $\log v+|z|^2/v$, where $v$ is the fitted noisy power. Sum contributions across the bins.
3. Select the lowest-loss partition and estimate its weights again using all available links.
4. Apply the weights, transform the estimated channels and pass the equalized observations to the decoder.

**Maximum likelihood (ML)** fits and scores the same observations. **Cross-validation (CV)** leaves one user–antenna link out at a time. With four receive antennas there are eight links, so each fit uses seven links to predict the eighth. Neither selection rule sees the transmitted data bits or the true delay boundary.

A **guarded** version permits a split only if at least one early-to-late energy ratio exceeds a one-sided F threshold. Four tests share a nominal 5% family error rate. A second version uses 199 random permutations of the delay-bin energies in the extension. Both safeguards aim to avoid spurious boundaries. Their statistical assumptions become less reliable when links or delay bins are correlated.

### Iterative block decision-feedback equalization

The SC-FDE extension uses an iterative block decision-feedback equalizer (IB-DFE). Pass one is the linear receiver. Both implementations check that its soft outputs agree with the linear expression before feedback begins.

For subsequent passes, the receiver converts the in-phase and quadrature bit LLRs to a soft QPSK estimate

$$
\bar x = \frac{\tanh(L_I/2)+j\tanh(L_Q/2)}{\sqrt{2}}.
$$

It averages the absolute hyperbolic-tangent outputs over both bit streams for each user to obtain a reliability estimate $\rho$. The next pass uses $1-\rho^2$ as the estimated remaining symbol variance. It transforms the soft symbols, updates the filter, normalizes the mean desired gain and subtracts the predicted residual interference.

The LDPC decoder is evaluated after each pass to measure performance. The feedback comes from equalizer soft decisions. Decoded bits never enter the feedback loop. Four equalizer passes and 25 decoder iterations refer to different operations.

## Experiments

### 1. Known delay support

The first control uses a uniform 16-tap channel. The receiver knows the correct window, so the comparison isolates channel estimation and the treatment of uncertainty. The rows below count failed codewords at 8 dB out of 1,500 for each waveform.

| Receiver | OFDM | SC-FDE |
|---|---:|---:|
| Perfect channel knowledge | 1 | 0 |
| Pilot least squares (LS) | 161 | 249 |
| Shrinkage using channel statistics | 141 | 182 |
| Shrinkage with corrected LLRs | 135 | 168 |
| Uncertainty-aware MMSE | 124 | 141 |

On SC-FDE, the failure rate fell from 16.60% to 9.40% relative to pilot LS. The absolute reduction was 7.20 percentage points, with a paired 95% interval of 5.60 to 8.73 points. On OFDM the corresponding reduction was 2.47 points, with an interval of 1.20 to 3.74. The near-zero failure counts with perfect channel knowledge show how much performance still depends on estimating the channel.

[Full signal-strength sweep](lab1/summary.csv) · [Paired intervals](lab1/paired.csv) · [Frame records](lab1/trials.csv)

### 2. Unknown late-path energy

What if the receiver assumes 16 taps but the channel extends to 24? Let $r$ be the fraction of expected channel power in taps 17–24. With expected power $1/4$ per link, the two limiting LS estimates have predicted error

$$
\mathrm{MSE}_{16}=16q+r/4,\qquad \mathrm{MSE}_{24}=24q.
$$

At 8 dB these expressions cross at approximately 15.85% late power. This is a channel estimation crossover. The decoder can have a different crossover because its performance also depends on the spatial filter and bit confidence.

| Receiver at 8% late power | OFDM failures / 1,500 | SC-FDE failures / 1,500 |
|---|---:|---:|
| Keep 16 taps | 556 | 706 |
| Keep 24 taps | 593 | 824 |
| Switch between the two windows | 559 | 706 |
| Estimate continuous group weights and adjust MMSE | 276 | 338 |
| Supply the true average power profile | 264 | 335 |

The hard switch chose the longer window in only eight of 750 frames. Continuous weighting preserved some evidence from late arrivals while reducing their noise contribution. The known power-delay profile (PDP) reference still estimates the instantaneous channel from pilots. It has less information than the perfect-channel reference in the first experiment.

[Delay mismatch results](lab2/summary.csv) · [Paired comparisons](lab2/paired.csv)

### 3. Separating tap weighting, bit confidence and equalization

I fixed the true boundary at tap 16 and placed 92% of the power in the first group. I then changed one component at a time to separate the effects of weighting, decoder confidence and equalizer regularization.

| Receiver change, applied cumulatively | OFDM failures | SC-FDE failures |
|---|---:|---:|
| Keep or discard all eight late taps together | 273 | 342 |
| Apply a continuous weight to each group | 161 | 213 |
| Adjust the bit log-likelihood ratios (LLRs) | 144 | 188 |
| Account for channel uncertainty in the MMSE equalizer | **130** | **157** |

Each column uses 720 codewords at 8 dB on `Split16`. **Changing the weights produced the largest reduction in this sequence.** Adjusting only the LLR magnitudes also helped. MATLAB verified that every hard bit decision before decoding stayed the same during that step. The decoder benefited from a change in confidence alone.

[Soft-information pilot](pilot/run_study.m) · [Receiver derivation](baseline/README.md) · [Channel estimation baseline](lab1/README.md) · [Delay mismatch](lab2/README.md) · [Controlled comparison](lab3/summary.csv)

### 4. Selecting the boundary from pilots

In the `Ratio12` channel, each early tap had 5.75 times the expected power of each late tap. The receiver selected tap 12 in **355 of 360 frames** at 8 dB. Each frame carried two codewords. Relative to a fixed split at 16, the adaptive receiver reduced failures from 123 to 98 for OFDM and from 170 to 135 for SC-FDE out of 720 words per waveform.

| Receiver | OFDM block error rate | SC-FDE block error rate |
|---|---:|---:|
| Pooled | 26.81% | 32.08% |
| Fixed split at 16 | 17.08% | 23.61% |
| **Adaptive split** | **13.61%** | **18.75%** |
| Reference with known average tap powers | 12.50% | 17.36% |

The reference still estimates individual channel coefficients from noisy pilots. It knows the average power at each delay.

![Reduction in block error rate relative to a fixed split at tap 16, by channel profile and signal strength](lab4/gains.png)

**How to read the graph.** Points to the right of zero favor adaptive grouping. Each panel has its own horizontal scale. At 8 dB on `Ratio12`, the reduction was 3.47 percentage points for OFDM (95% interval 1.39–5.56) and 4.86 points for SC-FDE (3.06–6.81). The advantage largely disappeared when the true boundary was already at 16. On the uniform profile, the algorithm split 171 of 360 frames even though no true boundary existed.

[Channel definitions](lab4/README.md) · [Selected boundaries](lab4/cuts.csv) · [Paired uncertainty intervals](lab4/paired.csv)

### 5. Boundaries outside the candidate set

The stress test moves the true drop to tap 10 or 18. Neither is available to the selector. A strong drop has an early-to-late power ratio of 5.75 per tap. The weak drop uses a ratio of 2. The correlated case uses receive covariance $0.7^{|i-j|}$ for antennas $i$ and $j$. In a separate case, the receiver estimates noise from the eight unused delay bins.

The table reports **SC-FDE failures out of 1,200 words** at 8 dB. DFT-LS retains the full delay window without group shrinkage. Guard and PermCV gate the CV decision with the power-ratio test and permutation test respectively.

| Profile | DFT-LS | Pool | Fixed 16 | ML | CV | Guard | PermCV |
|---|---:|---:|---:|---:|---:|---:|---:|
| Flat | 440 | 408 | 412 | 415 | 416 | 409 | 410 |
| Strong drop at 10 | 432 | 393 | 316 | 261 | 261 | 261 | 261 |
| Strong drop at 18 | 435 | 305 | 353 | 351 | 348 | 349 | 356 |
| Weak drop at 10 | 431 | 405 | 387 | 368 | 367 | 379 | 376 |
| Correlated, drop at 10 | 1,009 | 993 | 934 | 888 | 890 | 890 | 890 |

**Where a simpler receiver wins.** With a drop at tap 18, pooling recorded 43 fewer SC-FDE failures than CV. With a drop at tap 10, ML and CV both produced 208 OFDM failures and 261 SC-FDE failures. Allowing the boundary to move helped in the latter case, but the more expensive scoring rule provided no additional reduction in the observed count.

**Why the safeguards matter.** On a flat profile, the power-ratio guard reduced unnecessary splits from 45.33% to 4.17% of frames. On the weak tap-10 profile it increased SC-FDE failures from 367 to 379. A method that rejects more false boundaries may also miss real, weak changes in power.

[Stress-test design](phase6/README.md) · [All methods and both waveforms](phase6/all_methods.csv) · [Paired differences](phase6/paired.csv) · [Permutation comparisons](phase6/perm_pairs.csv)

### 6. Scaling the receive array

Adding receive antennas changes the amount of available signal energy unless the channel is rescaled. I therefore ran two controls with the same 32 pilots per user and a stepped power profile. In the first, each link has expected power $1/R$, so the total per user stays at one. In the second, each link has expected power $1/4$, so the total per user grows as $R/4$.

| Receive antennas | Fixed total power | Fixed power per antenna |
|---:|---:|---:|
| 4 | 53 | 53 |
| 8 | 33 | 0 |
| 16 | 52 | 0 |
| 32 | 171 | 0 |
| 64 | 240 | 0 |

Each cell counts failed words out of 240 for **linear SC-FDE with CV at 8 dB**. The two columns share the four-antenna control. At fixed total power, the pilot noise per estimated coefficient stays constant while the expected channel power per coefficient falls. A sweep over pilot energy with perfect channel knowledge as a reference would help isolate the role of this effect.

Across the array sweep, ML and CV differed by at most one failed word per condition. At 64 antennas, median selection time was 16.45 microseconds per frame for ML and 28.28 for CV. These timings cover selection and weight calculation in a single Python process. They depend on the machine and implementation.

[Array results](extension/summary.csv) · [Benchmark code](extension/benchmark.py) · [Median selection times](extension/median_us.csv)

### 7. Feedback under fractional delays

For the four-antenna comparison, I used the relative delay and power tables for TDL-A and TDL-C from [3GPP TR 38.901 V19.3.0, Tables 7.7.2-1 and 7.7.2-3](https://www.etsi.org/deliver/etsi_tr/138900_138999/138901/19.03.00_60/tr_138901v190300p.pdf). The implementation uses independent block Rayleigh fading with a nominal RMS delay spread of 200 ns and a sampling rate of 7.68 MHz.

Each ray uses a nine-sample, energy-normalized, Kaiser-windowed sinc filter with a common four-sample shift. The final occupied indices are 22 for A and 21 for C, counting from zero. Both fit inside the 24 retained bins and the assumed 32-sample prefix. The simulator checks noiseless pilot recovery. This model uses standardized delay and power profiles with a custom interpolation filter. It does not simulate Doppler or a complete cellular link.

I compared linear SC-FDE with up to four equalizer passes. The receiver feeds soft symbol estimates back to the equalizer after each pass. At 8 dB, a follow-up with fresh random seeds gave these [failed codeword counts](extension/holdout.csv) out of 2,400 per condition.

| Channel profile | OFDM | Linear SC-FDE | Pass 2 | Pass 3 | Pass 4 |
|---|---:|---:|---:|---:|---:|
| TDL-A | 520 | 550 | 489 | 485 | 484 |
| TDL-C | 305 | 329 | 234 | 242 | 227 |

On TDL-A, pass two avoided 61 of the 66 net failures avoided by pass four. On TDL-C the corresponding counts were 95 of 102. The paired results quantify how much uncertainty remains in the smaller improvement after pass two.

| Profile | BLER reduction from pass 1 to 4, percentage points | Additional reduction from pass 2 to 4, percentage points |
|---|---:|---:|
| TDL-A | 2.75 [1.88, 3.63] | 0.21 [−0.38, 0.79] |
| TDL-C | 4.25 [3.33, 5.17] | 0.29 [−0.17, 0.79] |

The brackets show pointwise 95% paired bootstrap intervals. Both intervals for the extra passes include zero. These runs support using two passes as a lower-cost baseline, but do not establish equivalence. Feedback can reinforce an incorrect decision. On TDL-C, 113 frames improved between passes one and four and 14 worsened. Pass three also produced more failures than pass two in aggregate.

![Linear SC-FDE under two array power conventions and iterative SC-FDE on TDL-A and TDL-C](extension/results.png)

[Delay and power data](extension/profiles.csv) · [Follow-up results](extension/holdout.csv) · [Paired intervals and frame outcomes](extension/holdout_pairs.csv)

## Validation

### Sample sizes and pairing

| Study | Seeds | Data $E_b/N_0$ in dB | Frames per condition | Codewords per condition |
|---|---|---|---:|---:|
| Known support | 102–104 | 4, 6, 8 | 750 | 1,500 |
| Delay mismatch | 201–203 | 8 | 750 | 1,500 |
| Receiver components | 301–303 | 6, 8, 10 | 360 | 720 |
| Adaptive partition | 401–403 | 7, 8, 9 | 360 | 720 |
| Off-grid stress test | 501–505 | 8 | 600 | 1,200 |
| Array sweep | 601–603 | 4, 8, 12 | 120 | 240 |
| Feedback and safeguard sweep | 601–603 | 6, 8, 10 | 120 | 240 |
| Independent feedback follow-up | 701–730 | 8 | 1,200 | 2,400 |

Within a paired comparison the receivers share the payload, channel and noise. The two users share a received signal and are detected jointly, so their error events can be dependent. I resampled whole frames within each seed to keep those dependencies intact. The initial extension uses 5,000 bootstrap replicates and the follow-up uses 10,000. The follow-up uses fresh draws at a signal strength chosen after inspecting the initial sweep.

### How to read the saved data

| Field | Meaning |
|---|---|
| `Failed`, `Words`, `BLER` | A codeword fails if any of its 256 information bits is wrong. BLER is failed words divided by total words. |
| `BER` | Incorrect information bits divided by all information bits after LDPC decoding. |
| `Raw`, `RawBER` | Coded-bit errors before decoding, recorded as a count or fraction. |
| `MSE` | Mean squared difference between estimated and simulated channel coefficients. |
| `Cut`, `Choice`, `Split` | Selected boundary or frequency of selecting two groups. A split can occur at the wrong location. |
| `Iteration` | Equalizer pass, with pass one corresponding to linear detection. |
| `Fit_us`, `Receiver_us` | Selection time and cumulative receiver time per frame in microseconds. The latter includes decoding and excludes pilot extraction. |

**Example.** For pilot LS in the first SC-FDE experiment, 249 failures among 1,500 words give 16.60% BLER. The corresponding BER is 0.893%. Many bits inside a failed word can still be correct.

**Sign convention.** In [extension/paired.csv](extension/paired.csv), the named method is compared with CV pass one by subtracting the CV result. A negative BLER difference favors the named method. In [extension/holdout_pairs.csv](extension/holdout_pairs.csv), a positive reduction favors the later pass. The files use percentage points for these differences.

### Cross-implementation checks

| Comparison | Matched frame records | Result |
|---|---:|---|
| [Adaptive grouping](lab4/matlab/audit.csv) | 60,480 | All selected boundaries and error counts matched. Maximum MSE discrepancy was below 7 × 10⁻¹⁶. |
| [Stress tests](phase6/matlab/audit.csv) | 42,000 | All five shared methods matched on choices and error counts. The extra DFT-LS and permutation comparisons in this study ran in Python only. |
| [Extension replay](extension/replay.txt) | 2,880 | All 240 initial configurations contributed 12 frames each. The maximum MSE difference was 2.91 × 10⁻¹⁶. |

The MATLAB implementations use Communications Toolbox. The Python simulations use a [C++ sum-product decoder](extension/spa.cpp). Replaying identical random inputs checks implementation agreement without adding independent observations. The initial extension contains 28,800 frame-condition records. The array and stress studies agreed on all 480 shared four-antenna control records at 8 dB. The 30-seed follow-up adds 12,000 records evaluated in Python and C++.

[MATLAB replay output](extension/matlab_replay.csv) · [Python reference](extension/reference.csv) · [Initial audit](extension/audit.py) · [Independent follow-up analysis](extension/validate.py)

## Reproduce the experiments

Use a writable checkout. Some analysis scripts regenerate tracked CSV files. Run them in a separate copy if you want to preserve the archived results for comparison.

### Inspect a result without simulating

From the repository root in MATLAB, this example reads the independent follow-up and calculates the failure percentage directly from integer counts.

```matlab
S = readtable(fullfile('extension','holdout.csv'),'TextType','string');
S = S(S.Wave == "SC-FDE", :);
S.FailurePercent = 100 * S.Failed ./ S.Words;
disp(S(:, {'Channel','Iteration','Failed','Words','FailurePercent'}))
```

For TDL-A, the first and fourth passes should show 550 and 484 failures. For TDL-C, expect 329 and 227.

### Run MATLAB simulations and replays

The recorded MATLAB runs used R2024b with Communications Toolbox. The MAT inputs for the matched replays are included. Each function can be run separately from its own folder.

```matlab
root = pwd;
cd(fullfile(root,'lab1'))
S1 = dinis_lab1;
cd(fullfile(root,'lab2'))
S2 = dinis_lab2;
cd(fullfile(root,'lab3'))
S3 = dinis_lab3;
cd(fullfile(root,'lab4'))
S4 = dinis_lab4;
cd(fullfile(root,'phase6'))
S6 = dinis_phase6;
cd(fullfile(root,'extension'))
extResults = run_extension;
cd(root)
```

The first five functions create timestamped result folders. The extension replaces `extension/matlab_replay.csv` and checks its numerical results against the provided reference. Expect a pass message for 2,880 rows with the included inputs.

### Verify archived results with Python

Use Python 3.12 on Linux. The analysis commands below read the saved frame logs and regenerate summaries or comparison tables. They do not require a new channel simulation.

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r extension/requirements.txt
(cd lab1 && python verify.py)
(cd lab2 && python verify.py)
(cd lab3 && python verify.py)
python lab4/matlab/audit.py
(cd extension && python audit.py && python validate.py)
```

### Regenerate the simulations

These commands also require Bash, GNU command-line utilities and a C++17 compiler available as `g++`. Run them from the repository root with the Python environment active. The shell scripts compile the decoder before running simulation jobs.

```bash
bash lab4/run.sh
bash phase6/run.sh
(cd phase6 && python screen.py && python extra_methods.py && python compare.py && python verify.py)
bash extension/run.sh
bash extension/confirm.sh
(cd extension && python validate.py && python benchmark.py && python plot.py)
```

The initial extension writes per-seed compressed logs for the array and stress tests. The follow-up script uses the compiled decoder from the initial run. The benchmark measures selection in a single process after warm-up. End-to-end timings in the simulation logs include parallel execution and bookkeeping, so they will vary across machines.

To rebuild the MATLAB replay inputs, run `python replay_inputs.py 4` inside `extension` after the initial simulation. The argument selects four frames per seed. Using 40 regenerates all initial frames and replaces the smaller input files and reference table. Rerun MATLAB after regenerating inputs.

## Open questions

- **Original receiver comparison.** The [baseline review](baseline/README.md) identifies an error-counting issue in the original uncoded massive-MIMO script. Its complex-distance metric can count a two-bit QPSK error as √2. The [corrected wrapper](baseline/corrected_mimo.m) is available, but a corrected rerun remains pending. The archived pilot ZF curve is excluded from the performance conclusions above. Original teaching files must be supplied separately for those wrappers.
- **Feedback at larger arrays.** The array sweep uses linear receivers. The iterative comparison uses four receive antennas. Combining these dimensions would test whether the second-pass gain survives at higher antenna counts.
- **Pilot budget.** Vary pilot energy under fixed total received power and include a perfect-channel control to separate estimation loss from array effects.
- **Stopping rule.** Compare a fixed two-pass receiver with a reliability-based stopping rule on unseen profiles. Record average passes, runtime and paired BLER differences against the four-pass reference.
- **Generality.** The simulations assume a stationary channel within each frame, a sufficient prefix and a custom LDPC code. Zero observed failures in a small sample do not establish zero underlying error probability. The standardized profiles cover only two delay distributions.

The [prior-work comparison](extension/prior_work.csv) connects the experiments to existing research on channel uncertainty, covariance estimation and iterative receivers. The results establish behavior under the simulated conditions. A claim of novelty would require a direct comparison with the closest published methods.

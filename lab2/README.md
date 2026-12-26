# Lab 2 | How many delayed copies should a receiver keep?

MATLAB R2024b · Delay support · [Array scaling planned for 27 December](../EXPERIMENT_PLAN.md)

## First reading

A tap represents one delay bin in a sampled channel. Late arrivals may contain useful signal or just noise. In Lab 1 we knew the correct window. Here the receiver chooses between 16 and 24 taps or assigns a fractional weight to each group. Both waveforms have the same training budget.

Open comparison.png, then summary.csv. Look at SC-FDE with 8% late power. The switch failed on 706 of 1,500 words. GroupMMSE failed on 338. KnownPDP failed on 335. KnownPDP knows the average channel power in each group but still has to estimate the individual channel coefficients. The three-word difference does not prove equivalent performance.

## Run and explore

Open the extracted folder in MATLAB R2024b with Communications Toolbox. Run the function from a writable folder.

```matlab
S = dinis_lab2;
disp(S(S.Profile=="8% late",:))
```

To inspect results without rerunning, use S = readtable('summary.csv','TextType','string') first. Each new run creates a separate Mismatch folder beside the function.

Place a breakpoint on line 44. Inspect power, noiseTap, est and use24. The true late power is used by the simulator and KnownPDP only. The switch keeps the final eight bins if estimated signal power per bin exceeds noise power. GroupMMSE uses a continuous weight estimated from all eight antenna links. Line 51 also adjusts the equalizer for estimated uncertainty. At line 60 each decoded word with at least one incorrect information bit counts as a block failure. Check the summary by dividing Failed by Words.

## Predict the crossover before looking at the curve

Let r denote the expected fraction of channel power in taps 17–24. The total expected power per link is 1/4. With 32 unit pilots per user and complex noise variance n = 10^(-8/10), each estimated delay bin contributes n/32 noise. The expected per-coefficient LS errors are

- LS16 = 16n/32 + r/4
- LS24 = 24n/32

Equating them yields r = n, or about 15.85%. This is a theoretical MSE crossover for this setup. The BLER crossover may be different. At 8% late power LS16 is predicted to have lower MSE. At one-third late power LS24 should have lower MSE. MATLAB checked that all six measured LS means were within 5% of their predictions. Shared pilot noise explains the identical LS24 MSE across profiles.

## Controls and limitations

The MATLAB simulation used two users, four receive antennas, unit-energy QPSK, 256 tones and a custom rate-1/2 LDPC code with up to 25 decoding iterations. It assumed uniform power within each group, known noise power and a sufficient cyclic prefix. Each profile uses the same underlying Gaussian draws, payload, pilot noise and data noise. The data-only Eb/N0 excludes the separate training block and prefix. Each condition uses 250 frames per seed (201–203) with two words per frame.

The hard switch selected 24 taps on 0, 8 and 750 of 750 frames respectively. GroupMMSE outperformed the switch in all six comparisons, but it changes both tap weighting and equalizer regularization. Its assumed two-group boundary matches the simulated power profiles. Neither novelty nor robustness to other boundaries follows. Prior reading on delay mismatch and noise suppression [ETRI](https://ksp.etri.re.kr/ksp/article/read?id=42264).

Next isolate regularization by running the same group weights with reg=n versus the current reg. Then compare one-group shrinkage and move the true group boundary to 12 or 20. Use fresh seeds, a denser late-power sweep near 16%, and more than one SNR. Keep the pilot and data budgets identical.

## Data dictionary

frames.csv holds 22,500 records. Each record has two users' error counts, Err1 and Err2. Wave codes 1 and 2 are OFDM and SC-FDE. Profiles 1–3 are 0%, 8% and one-third late power. Methods 1–5 are LS16, LS24, Switch, GroupMMSE and KnownPDP. Use24 and SwitchRate describe the switch on the shared observations and repeat across methods. LateWeight is method-specific.

The optional verify.py uses NumPy and pandas. It recomputes all 30 summary rows, checks every switch decision against the corresponding fixed receiver output, and generates paired.csv. Differences are A minus B in percentage points. The 95% intervals use 5,000 paired bootstrap samples of whole frames within seed, with both users together. These are pointwise, exploratory intervals.

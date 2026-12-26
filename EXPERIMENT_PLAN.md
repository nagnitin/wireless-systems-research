# Receiver experiment checklist

The dates are the original December 2026 targets. Each row links to the completed experiment and its evidence.

| Target | Experiment | Evidence |
|---|---|---|
| 26 Dec | Baseline and energy accounting | [Control counts and pilot overhead](extension/README.md#reference-settings-and-signal-model) |
| 27 Dec | Arrays with 4–64 receive antennas under two power assumptions | [BER, BLER and runtime](extension/summary.csv) |
| 28 Dec | Linear and iterative SC-FDE, passes 1–4 | [Feedback implementation](extension/experiment.py) and [follow-up results](extension/holdout.csv) |
| 29 Dec | TDL-A and TDL-C delay profiles | [Delay and power tables](extension/profiles.csv) and [model assumptions](extension/README.md#reference-settings-and-signal-model) |
| 30 Dec | Likelihood, cross-validation and safeguards at 6, 8 and 10 dB | [Paired estimates](extension/paired.csv) and [selection timings](extension/median_us.csv) |
| 31 Dec | Recompute summaries, check MATLAB agreement and compare prior work | [Audit](extension/audit.py), [MATLAB log](extension/replay.txt) and [prior work](extension/prior_work.csv) |

## Open questions

- Can reliability-based stopping improve on two fixed passes under unseen channel conditions?
- How much of the large-array performance loss at fixed total power comes from the pilot budget? Compare against perfect channel knowledge and vary pilot energy.

[Return to the research overview](README.md)

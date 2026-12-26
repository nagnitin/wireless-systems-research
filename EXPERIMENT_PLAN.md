# Receiver experiments | 26–31 December 2026

The dates below are targets for the remaining work. The existing MATLAB runs and their validation records are preserved. Mark an experiment complete only when its code, settings and results are available.

| Target | Experiment | Evidence to save |
|---|---|---|
| 26 Dec | Review the [coded baseline](lab1/README.md) and [delay mismatch](lab2/README.md). Check energy normalization and pilot overhead before changing the array size. | Record the reference configuration, seeds and error counts for the 2 × 4 control. |
| 27 Dec | Extend the [receiver comparison](lab3/README.md) to 8, 16, 32 and 64 receive antennas. Keep two users and the same pilot budget. | Report BER, BLER and runtime for each array size. Separate fixed total link power from fixed per-antenna power. |
| 28 Dec | Add iterative block decision-feedback equalization (IB-DFE) to SC-FDE. Retain linear SC-FDE and OFDM as controls. | Compare the first iteration with the linear receiver, then record errors and runtime for iterations 2–4. Document exactly what feeds back. |
| 29 Dec | Test [adaptive grouping](lab4/README.md) on two standardized multipath profiles, starting with 3GPP TDL-A and TDL-C. | Record the standard version, delay spread, sampling rate, fractional-delay treatment and cyclic-prefix coverage. Check for pilot aliasing. |
| 30 Dec | Extend the [stress tests](phase6/README.md) across signal strengths. Compare likelihood selection, cross-validation and both safeguards on identical inputs. | Save paired error rates, false-split rates, confidence intervals and timings. Distinguish MATLAB results from Python-only benchmarks. |
| 31 Dec | Audit the new results and update the [prior-work comparison](phase6/prior_work.csv). | Recompute summaries from frame logs, list discrepancies and identify cases where a simpler receiver performs equally well or better. |

## Decisions still open

- Does the extra cost of cross-validation reduce decoding errors compared with maximum likelihood when the receiver has more antennas?
- Does feedback improve SC-FDE when pilot estimates are inaccurate, or does it reinforce early decision errors?
- Do the safeguards still help when path delays fall between samples?

[Return to the research overview](README.md)

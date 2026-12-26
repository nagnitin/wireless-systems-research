# Lab 4 MATLAB replay • 26 December 2026

MATLAB R2024b 24.2.0.2712019 on Nitin's Windows laptop completed seeds 401–403 at 7, 8 and 9 dB using the nine saved inputs from the parent directory. The MATLAB transcript is Lab4_validation.txt. The MATLAB outputs are summary.csv and frames7.csv through frames9.csv. The parent directory contains the original Python/C++ outputs and the MATLAB function used for the replay. To rerun MATLAB, use the parent directory containing the MAT files.

Run python audit.py with pandas and NumPy to regenerate audit.csv, comparison.csv and frame_differences.csv. All 60,480 method and waveform records matched on chosen cut, raw error count and both users' decoded error counts. The chosen cut is repeated across methods and waveforms for 7,560 underlying selections. The frame differences file therefore contains only column names. All 168 summary rows matched within 1e-12 absolute tolerance for MSE, BER and BLER. All integer counts matched exactly. Each summary was also recomputed from its own logs.

This establishes numerical agreement for the recorded metrics on common inputs. Timings are implementation-specific and were excluded. No new independent samples or evidence of novelty are implied.

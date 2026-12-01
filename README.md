# Vibration Trend Classification and Onset Estimation — make.fun entry

[![make.fun · u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/DigitalDreams-Px/vibration-classification/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/leaderboard)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/DigitalDreams-Px/vibration-classification/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

A classifier for the [make.fun bounty "Vibration Trend Classification and
Onset Estimation"](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08).
Given a time series of vibration amplitudes, it labels the trend as
`sustained_rise`, `step_stable`, `spike_recovery`, `no_change` or
`insufficient_data`, and estimates the onset time of any change.

## How it works

`main.py` (Python 3.13, standard library only, nothing installed, no
network) works in log10 amplitude space, where multiplicative level
changes become additive shifts:

1. **Inactive readings.** A "floor" of low readings logged while the
   sensor is inactive is separated from active readings at the largest
   gap in the sorted log10 values (gap >= 0.15, low median <= 30% of
   the high median). A low block at the start followed by a long,
   well-populated higher block is treated as a genuine step, not a
   floor, unless the low values are at most 0.2 in amplitude.
2. **Rules A/B.** Fewer than 15 active readings, or an active span
   under 14 days, is `insufficient_data` whatever the shape.
3. **Smoothing and noise.** A centred rolling median (window 7)
   suppresses isolated glitches and daily/weekly cycles; noise is the
   MAD of the residuals around it (floor 0.005 in log10).
4. **Spike test first.** A clear peak with a return toward the
   baseline is a `spike_recovery` — but only if the onset has >= 6
   readings strictly before it spanning >= 10 days and the elevated
   run has >= 4 readings, so a restart transient at the very start
   cannot fake a spike.
5. **Best split.** A prefix-sum scan of the smoothed level finds the
   split with the largest mean shift, subject to the confirmation
   spans (>= 6 readings before spanning >= 10 days, >= 7 after
   spanning >= 14 days), verified with medians against a threshold of
   max(0.055, 4 x noise). The onset anchors at the split and walks
   back to where the smoothed level first rises above the baseline, so
   a restart transient or a gap before the real change cannot win.
6. **Shape.** If the level is still rising at the end (least-squares
   slope over the last quarter > 0.004 log10/day, or the end level
   exceeds the early post-onset level by > 0.06) it is a
   `sustained_rise`, otherwise a `step_stable` plateau.
7. **Rule C.** If no change is confirmed, a clear upward departure
   only at the very end with 2-5 elevated readings and under 7 days
   from the midpoint before it to the end is `insufficient_data`. A
   restart transient, a return to an earlier high regime, or a lone
   glitch does not trigger it.

Output is one JSON line, `{"label": ..., "onset_time": ...}`, with the
onset rounded to 4 decimals and clamped inside the input time range
for a change, else `null`. Two runs on the same input write identical
bytes.

## Results

On the kit's 8 dev cases it scores **8/8 labels correct**, with all 4
change onsets within the checker's tolerance (dev-1 42.02 vs 42.09,
dev-4 74.15 vs 74.09, dev-6 50.70 vs 50.99, dev-7 38.99 vs 38.99).
On 10 additional synthetic stress cases (rule C tail, wide-span tail,
slow rise, step with no floor, floor-then-flat, rule A, partial
recovery spike, step across a gap, restart transient only, and a
30,000-reading series) it scores **10/10**. The 30,000-reading case
runs in 0.09 s, well inside the 1.2 s per-case cap.

#!/usr/bin/env python3
"""Vibration trend classification and onset estimation.

Entry for the make.fun bounty "Vibration Trend Classification and Onset
Estimation" (program/v1, Python 3.13 standard library only).

Reads one UTF-8 JSON line from each .in file in MAKEFUN_INPUT_DIR
(default /input) and writes one UTF-8 JSON line to the matching .out
file in MAKEFUN_OUTPUT_DIR (default /output), using the same stem.

Input:  {"timestamps": [...], "values": [...]} — equal-length arrays of
4 to 30000 readings; times are finite, strictly increasing elapsed
days in [0, 3650]; values are finite positive amplitudes <= 1,000,000.
Output: {"label": ..., "onset_time": ...} where label is one of
sustained_rise, step_stable, spike_recovery, no_change,
insufficient_data, and onset_time is a finite number inside the
inclusive input time range for a change, else null.

Method (all deterministic, no network, no randomness):
  1. Inactive "floor" readings are separated from active readings by
     the largest gap in the sorted log10 values, guarded so a genuine
     step between two operating levels is never mistaken for a floor.
  2. Rules A/B: fewer than 15 active readings, or an active span under
     14 days, is insufficient_data whatever the shape.
  3. A rolling median (window 7) of the log10 active values suppresses
     isolated glitches and daily/weekly cycles; noise is the MAD of the
     residuals around it.
  4. Spike test first: a clear peak with a return toward the baseline.
     A restart transient at the very start is rejected by the
     confirmation rule (a real change needs >= 6 readings strictly
     before onset spanning >= 10 days, and a genuine spike needs >= 4
     elevated readings).
  5. Best split scan (prefix sums of the smoothed level) with the same
     confirmation spans, verified with medians. The onset is found by
     anchoring at the split and walking back to where the smoothed
     level first rises above the baseline, which keeps the onset honest
     when a restart transient or a gap precedes the real change.
  6. Shape: if the level is still rising at the end it is a
     sustained_rise, otherwise a step_stable plateau.
  7. Rule C: if no change is confirmed, a clear upward departure only
     at the very end with 2-5 elevated readings and under 7 days from
     the midpoint before it to the end is insufficient_data (a restart
     transient, a return to an earlier high regime, or a lone glitch
     does not trigger it).
"""

import json
import math
import os
import sys

LABELS = ("sustained_rise", "step_stable", "spike_recovery",
          "no_change", "insufficient_data")

INPUT_DIR = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
OUTPUT_DIR = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")


def med(a):
    """Median of a non-empty sequence."""
    a = sorted(a)
    n = len(a)
    mid = n // 2
    if n % 2:
        return a[mid]
    return 0.5 * (a[mid - 1] + a[mid])


def floor_mask(ts, vs):
    """Boolean mask of inactive (floor) readings."""
    lv = sorted(math.log10(v) for v in vs if v > 0)
    if len(lv) < 2:
        return [False] * len(vs)
    best_gap, best_idx = 0.0, -1
    for k in range(len(lv) - 1):
        g = lv[k + 1] - lv[k]
        if g > best_gap:
            best_gap, best_idx = g, k
    if best_gap < 0.15:
        return [False] * len(vs)
    thr = (lv[best_idx] + lv[best_idx + 1]) / 2.0
    mask = [math.log10(v) < thr for v in vs]
    low = [v for v, f in zip(vs, mask) if f]
    high = [v for v, f in zip(vs, mask) if not f]
    if not low or not high:
        return [False] * len(vs)
    if med(low) > 0.3 * med(high):
        return [False] * len(vs)
    low_idx = [k for k, f in enumerate(mask) if f]
    high_idx = [k for k, f in enumerate(mask) if not f]
    if max(low_idx) < min(high_idx):
        high_span = ts[max(high_idx)] - ts[min(high_idx)]
        if high_span >= 14 and len(high_idx) >= 15 and max(low) > 0.2:
            return [False] * len(vs)
    return mask
def rolling_median(y, w=7):
    """Centred rolling median with a shrinking window at the edges."""
    n = len(y)
    half = w // 2
    out = []
    for k in range(n):
        out.append(med(y[max(0, k - half):min(n, k + half + 1)]))
    return out


def classify(ts, vs):
    """Return (label, onset_time, reason) for one series."""
    fl = floor_mask(ts, vs)
    at = [t for t, f in zip(ts, fl) if not f]
    ay = [math.log10(v) for v, f in zip(vs, fl) if not f]
    n = len(at)
    if n < 15:
        return "insufficient_data", None, f"rule A: {n} active"
    if at[-1] - at[0] < 14:
        return "insufficient_data", None, f"rule B: span {at[-1]-at[0]:.1f}d"
    s = rolling_median(ay, 7)
    res = [a - b for a, b in zip(ay, s)]
    mres = med(res)
    noise = max(1.4826 * med([abs(r - mres) for r in res]), 0.005)
    q = max(4, n // 4)
    L_pre = med(s[:q])
    L_end = med(s[-q:])
    L_peak = max(s)
    peak_i = s.index(L_peak)
    thr = max(0.055, 4 * noise)
    # --- spike test ---
    if (L_peak - L_pre > thr and (L_end - L_pre) < 0.5 * (L_peak - L_pre)
            and peak_i < int(0.85 * n)):
        # onset: anchor = peak, walk back to last s <= on_thr
        on_thr = L_pre + max(3 * noise, 0.15 * (L_peak - L_pre))
        j = peak_i
        while j > 0 and s[j] > on_thr:
            j -= 1
        onset = at[min(j + 1, n - 1)]
        oi = min(range(n), key=lambda k: abs(at[k] - onset))
        # confirmation: >=6 readings strictly before onset spanning >=10 days,
        # and >=4 readings in the elevated run (a genuine multi-reading spike,
        # not a restart transient)
        pre_span = at[oi - 1] - at[0] if oi >= 1 else 0.0
        elev_run = sum(1 for v in s if v > L_pre + 0.5 * (L_peak - L_pre))
        if oi >= 6 and pre_span >= 10 and elev_run >= 4:
            return "spike_recovery", onset, f"peak {L_peak:.2f} end {L_end:.2f} pre {L_pre:.2f}"
    # --- best split (means of smoothed, prefix sums) with confirmation spans ---
    pref = [0.0]
    for v in s:
        pref.append(pref[-1] + v)
    best = None
    for i in range(6, n - 6):
        if at[i - 1] - at[0] < 10:
            continue
        if at[-1] - at[i] < 14:
            continue
        dmean = pref[n] / (n - i) - pref[i] / i if False else (pref[n] - pref[i]) / (n - i) - pref[i] / i
        if best is None or abs(dmean) > abs(best[0]):
            best = (dmean, i)
    if best is None:
        return "no_change", None, "no valid split"
    dmean, split = best
    d = med(ay[split:]) - med(ay[:split])
    if abs(d) < thr:
        # rule C tail check
        for k in range(2, 6):
            if n - k < 6:
                continue
            tail = ay[n - k:]
            base = med(ay[:n - k][-12:])
            if (med(tail) - base > max(0.08, 4 * noise)
                    and ay[n - k] - base > max(0.05, 3 * noise)):
                t_pre, t_first = at[n - k - 1], at[n - k]
                if at[-1] - 0.5 * (t_pre + t_first) < 7:
                    # return to earlier high regime?
                    if med(tail) <= max(s[:n - k]) + max(0.05, 3 * noise) and max(s[:n - k]) > base + max(0.08, 4 * noise):
                        continue
                    # decaying tail (restart transient)?
                    if len(tail) >= 3 and tail[-1] < tail[0] - 0.05:
                        continue
                    return "insufficient_data", None, f"rule C tail k={k}"
        return "no_change", None, f"no split d={d:.3f} thr={thr:.3f}"
    # --- onset: anchor on the confirmed split; walk back (or forward) to the
    # threshold crossing so a restart transient before the change cannot win ---
    on_thr = L_pre + max(3 * noise, 0.15 * abs(L_end - L_pre))
    j = split
    if s[j] > on_thr:
        while j > 0 and s[j] > on_thr:
            j -= 1
        onset = at[min(j + 1, n - 1)]
    else:
        while j < n - 1 and s[j] <= on_thr:
            j += 1
        onset = at[j]
    # --- shape: rising at end? compare end level to early post-onset level ---
    oi = min(range(n), key=lambda k: abs(at[k] - onset))
    post = s[oi:]
    half_post = len(post) // 2
    early_post = med(post[:max(4, half_post)]) if len(post) >= 4 else L_end
    n2 = max(4, n // 4)
    xs, ys = at[-n2:], ay[-n2:]
    mx, my = sum(xs) / len(xs), sum(ys) / len(ys)
    den = sum((x - mx) ** 2 for x in xs)
    slope = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / den if den else 0.0
    if slope > 0.004 or (L_end - early_post) > 0.06:
        return "sustained_rise", onset, f"slope {slope:+.4f} end {L_end:.2f} earlypost {early_post:.2f}"
    return "step_stable", onset, f"d={d:.3f} end {L_end:.2f} pre {L_pre:.2f}"
def process(in_path, out_path):
    """Classify one .in file and write its .out file."""
    with open(in_path, "r", encoding="utf-8") as f:
        data = json.loads(f.read())
    ts = [float(t) for t in data["timestamps"]]
    vs = [float(v) for v in data["values"]]
    label, onset, _reason = classify(ts, vs)
    if label in ("sustained_rise", "step_stable", "spike_recovery"):
        onset = round(float(onset), 4)
        onset = max(ts[0], min(ts[-1], onset))
    else:
        onset = None
    with open(out_path, "w", encoding="utf-8") as f:
        f.write(json.dumps({"label": label, "onset_time": onset},
                           separators=(",", ":")) + "\n")
    return label, onset


def main():
    in_files = sorted(
        fn for fn in os.listdir(INPUT_DIR) if fn.endswith(".in"))
    if not in_files:
        print("no .in files in %s" % INPUT_DIR, file=sys.stderr)
        return 1
    os.makedirs(OUTPUT_DIR, exist_ok=True)
    for fn in in_files:
        stem = fn[:-3]
        process(os.path.join(INPUT_DIR, fn),
                os.path.join(OUTPUT_DIR, stem + ".out"))
    return 0


if __name__ == "__main__":
    sys.exit(main())

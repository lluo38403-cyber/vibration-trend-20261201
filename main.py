#!/usr/bin/env python3
"""Vibration trend classification and onset estimation.

Reads one JSON line per .in file from MAKEFUN_INPUT_DIR (default /input),
writes one JSON line per matching .out file to MAKEFUN_OUTPUT_DIR
(default /output). Pure standard library, deterministic.

Method (all work in log amplitude, where ratios become differences):
  1. Split off low floor readings (the largest log gap below the median,
     kept only if the low cluster is under half the high cluster).
  2. Remove isolated single-point glitches (a reading far from both
     neighbours while the neighbours agree with each other).
  3. Apply the insufficient-data rules A (fewer than 15 active readings)
     and B (active span under 14 days).
  4. Scan for a confirmed level shift: the median of the next 7 readings
     must rise at least 15% over the median of the previous 20, the new
     level must be genuinely new (above the recent 30 readings' 9-point
     rolling-median maximum), and the median of the next 14 readings
     must also rise (this averages out alternating operating levels).
     A short spike may bypass the 14-reading test when it peaks sharply
     and recovers. A separate check catches spikes the 7-reading median
     would dilute: a sharp 3-point-median peak lasting at least 2 days
     that then returns near baseline and is new against recent peaks
     (a repeating weekly cycle fails the novelty test).
  5. A firing is confirmed only with enough readings and span before and
     after onset, and only if the elevation persists (7+ readings or a
     2+ day run), so restart transients and lone glitches never count.
  6. Classify the confirmed change: spike_recovery if the peak stands
     well above the ending level while the ending level has not risen
     most of the way to the peak; sustained_rise if the post-onset
     level keeps climbing (late vs early post median, or quartile
     medians); otherwise step_stable.
  7. With no firing, check rule C at the tail: 2-5 elevated readings
     at the very end, with the gap from the departure midpoint under
     7 days, means insufficient_data; otherwise no_change.
  Onset is refined by walking forward from the firing point to the
  first reading whose 5-point median crosses the midpoint between the
  pre-change and post-change levels.
"""

import json
import math
import os
import statistics

SHIFT = math.log(1.15)   # a level shift must exceed a 15% rise
PRE_W = 20               # readings averaged for the pre-change level
POST_W = 7               # readings averaged for the post-change level
POST_L = 14              # longer window that averages out operating levels
SPIKE_PEAK = math.log(1.35)
NOVEL = math.log(1.04)


def floor_split(vs):
    """Return indices of the active (non-floor) readings."""
    n = len(vs)
    sv = sorted(vs)
    med = statistics.median(vs)
    best_gap, best_j = 0.0, -1
    for j in range(n - 1):
        if sv[j] >= med:
            break
        if sv[j] <= 0:
            continue
        gap = math.log(sv[j + 1] / sv[j])
        if gap > best_gap:
            best_gap, best_j = gap, j
    if best_j < 0 or best_gap < math.log(1.4):
        return list(range(n))
    low_med = statistics.median(sv[:best_j + 1])
    hi_vals = [x for x in sv[best_j + 1:] if x <= sv[best_j + 1] * 2.0] or sv[best_j + 1:]
    if low_med < 0.5 * statistics.median(hi_vals):
        thr = sv[best_j]
        return [i for i in range(n) if vs[i] > thr]
    return list(range(n))


def flag_glitches(lv):
    """Indices of isolated single-point glitches in log values."""
    flagged = set()
    for _ in range(2):
        for j in range(1, len(lv) - 1):
            if j in flagged:
                continue
            neigh = statistics.median([lv[j - 1], lv[j + 1]])
            if abs(lv[j] - neigh) > 0.45 and abs(lv[j - 1] - lv[j + 1]) < 0.25:
                flagged.add(j)
    return flagged


def rolling_median(vals, w):
    n = len(vals)
    half = w // 2
    return [statistics.median(vals[max(0, i - half):min(n, i + half + 1)])
            for i in range(n)]


def med5(clv, j):
    return statistics.median(clv[j:min(len(clv), j + 5)])


def elevated_run(ct, clv, k0, pre_med):
    """Length and time span of the elevated run starting near k0."""
    n = len(clv)
    thr = pre_med + SHIFT
    j0 = None
    for j in range(k0, min(n, k0 + 6)):
        if med5(clv, j) > thr:
            j0 = j
            break
    if j0 is None:
        return 0, 0.0
    last = j0
    j = j0
    while j < n:
        if med5(clv, j) > thr:
            last = min(n - 1, j + 4)
            j += 1
        else:
            break
    return last - j0 + 1, ct[last] - ct[j0]


def refine_onset(ct, clv, k0, pre_level, post_level):
    """First reading whose 5-point median crosses the pre/post midpoint."""
    mid = (pre_level + post_level) / 2.0
    for j in range(k0, len(clv)):
        if med5(clv, j) > mid:
            return ct[j]
    return ct[k0]


def confirmed_split(at, t_on):
    """Readings and spans strictly before / at-or-after an onset time."""
    pre = [t for t in at if t < t_on]
    post = [t for t in at if t >= t_on]
    ok = (len(pre) >= 6 and (len(pre) <= 1 or pre[-1] - pre[0] >= 10)
          and len(post) >= 7 and (len(post) <= 1 or post[-1] - post[0] >= 14))
    return ok


def classify(ts, vs):
    act = floor_split(vs)
    at = [ts[i] for i in act]
    av = [vs[i] for i in act]
    if len(act) < 15:
        return "insufficient_data", None
    if at[-1] - at[0] < 14:
        return "insufficient_data", None

    act_lv = [math.log(v) for v in av]
    gl = flag_glitches(act_lv)
    clean = [j for j in range(len(act)) if j not in gl]
    ct = [at[j] for j in clean]
    clv = [act_lv[j] for j in clean]
    f = rolling_median(clv, 9)
    f3 = rolling_median(clv, 3)
    n = len(clv)
    onset = None
    k = PRE_W
    while k <= n - POST_W:
        pre = statistics.median(clv[k - PRE_W:k])
        # --- short-spike path: sharp 3-median peak, >= 2 days, then recovery
        peak3 = max(f3[k:min(n, k + POST_W)])
        if peak3 - pre > SPIKE_PEAK:
            run_end = k - 1
            j = k
            while j < n and f3[j] > pre + math.log(1.15):
                run_end = j
                j += 1
            run_span = ct[run_end] - ct[k] if run_end >= k else 0.0
            rec = f3[run_end + 1:min(n, run_end + 8)]
            hist = f3[max(0, k - 30):k] if k > 0 else [clv[0]]
            if (run_span >= 2.0 and rec and statistics.median(rec) < pre + math.log(1.2)
                    and peak3 - max(hist) > NOVEL):
                # a spike candidate: confirm it, else keep scanning from k + 1
                if confirmed_split(at, ct[k]):
                    onset = refine_onset(ct, clv, k, pre, peak3)
                    break
                k += 1
                continue
            # spike conditions not met: fall through to the main shift test at k
        post7 = statistics.median(clv[k:k + POST_W])
        if post7 - pre <= SHIFT:
            k += 1
            continue
        # novelty: the new level must beat every sustained recent level
        hist = f[max(0, k - 30):k] if k > 0 else [clv[0]]
        if post7 - max(hist) <= NOVEL:
            k += 1
            continue
        post14 = statistics.median(clv[k:min(n, k + POST_L)])
        spike_bypass = False
        if post14 - pre <= SHIFT:
            # short spike: sharp peak that recovers within the next week
            peak5 = max(f3[k:min(n, k + POST_W)])
            rec = clv[k + POST_W:min(n, k + 2 * POST_W)]
            if (peak5 - pre > SPIKE_PEAK and len(rec) >= 3
                    and statistics.median(rec) < pre + math.log(1.2)):
                spike_bypass = True
            else:
                k += 1
                continue
        run_n, run_span = elevated_run(ct, clv, k, pre)
        if (confirmed_split(at, ct[k]) and (run_n >= 7 or run_span >= 2.0)):
            post_level = (statistics.median(clv[k:min(n, k + POST_W)])
                          if spike_bypass else post14)
            onset = refine_onset(ct, clv, k, pre, post_level)
            break
        k += 1
    else:
        return tail_check(at, av)

    k0 = next(i for i in range(len(ct)) if ct[i] >= onset)
    pre_level = statistics.median(f[:k0]) if k0 > 0 else clv[0]
    post_f = f[k0:]
    peak = max(f3[k0:])
    tail_n = max(3, len(post_f) // 5)
    end_level = statistics.median(post_f[-tail_n:])
    early_post = statistics.median(post_f[:max(3, len(post_f) // 3)])
    late_post = statistics.median(post_f[-max(3, len(post_f) // 3):])
    if (peak - end_level) > 0.25 and (end_level - pre_level) < 0.6 * (peak - pre_level):
        return "spike_recovery", onset
    m = len(post_f)

    def qmed(a, b):
        lo = max(0, int(m * a))
        hi = max(lo + 1, int(m * b))
        return statistics.median(post_f[lo:hi])

    early_q, mid_q, late_q = qmed(0.10, 0.30), qmed(0.40, 0.60), qmed(0.75, 1.0)
    if late_post - early_post > math.log(1.3):
        return "sustained_rise", onset
    if (late_q - mid_q) > 0.15 and (late_q - early_q) > 0.2:
        return "sustained_rise", onset
    return "step_stable", onset


def tail_check(at, av):
    """Rule C: a clear upward departure only at the very end."""
    lv = [math.log(v) for v in av]
    base = statistics.median([lv[j] for j in range(len(at)) if at[j] <= at[0] + 10]
                             or lv[:6])
    thr = base + 0.16
    last_base = -1
    for j in range(len(lv)):
        if lv[j] <= thr:
            last_base = j
    tail_elev = sum(1 for j in range(last_base + 1, len(lv)) if lv[j] > thr)
    if 2 <= tail_elev <= 5 and last_base >= 0:
        mid = (at[last_base] + at[last_base + 1]) / 2.0
        if at[-1] - mid < 7:
            return "insufficient_data", None
    return "no_change", None


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    for name in sorted(os.listdir(in_dir)):
        if not name.endswith(".in"):
            continue
        with open(os.path.join(in_dir, name), encoding="utf-8") as fh:
            case = json.loads(fh.readline())
        label, onset = classify(case["timestamps"], case["values"])
        out_name = name[:-3] + ".out"
        with open(os.path.join(out_dir, out_name), "w", encoding="utf-8") as fh:
            fh.write(json.dumps({"label": label, "onset_time": onset},
                                separators=(",", ":")) + "\n")


if __name__ == "__main__":
    main()

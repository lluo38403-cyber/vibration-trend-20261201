[![Bounty](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![Rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/lluo38403-cyber/vibration-trend-20261201/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![Reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/lluo38403-cyber/vibration-trend-20261201/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

# Vibration Trend Classification and Onset Estimation

Entry for the [make.fun bounty](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08): given a series of vibration amplitudes over elapsed days, decide whether the baseline shows a sustained rise, a step to a stable plateau, a spike that recovers, no change, or insufficient data — and, for a change, estimate when it began.

## Run

```sh
python3 main.py
```

`main.py` reads one JSON line per `.in` file from `MAKEFUN_INPUT_DIR`
(default `/input`) and writes one JSON line per matching `.out` file to
`MAKEFUN_OUTPUT_DIR` (default `/output`). Input keys are `timestamps`
and `values`; output keys are exactly `label` and `onset_time`
(`onset_time` is a number for a change, `null` otherwise).
Pure Python standard library, deterministic, no network.

## How it works

All comparisons run in log amplitude, where ratios become differences.

1. **Floor split.** Inactive periods log tiny floor readings. The largest
   log gap below the median separates them, kept only when the low
   cluster sits under half the high cluster's median — the rest of the
   analysis uses active readings only.
2. **Glitch removal.** An isolated single-point spike is dropped when it
   sits far from both neighbours while the neighbours agree with each
   other (two passes).
3. **Insufficient data.** Fewer than 15 active readings, or an active
   span under 14 days, is `insufficient_data` before any shape is
   considered.
4. **Change detection.** Scanning with an asymmetric window: the median
   of the next 7 readings must rise at least 15% over the median of the
   previous 20, the new level must be genuinely new (above the recent
   30 readings' 9-point rolling-median maximum, so alternating
   operating levels cannot fake a change), and the median of the next
   14 readings must also rise (averaging out those levels). A short
   spike may bypass the 14-reading test when it peaks sharply and
   recovers. A separate check catches spikes the 7-reading median would
   dilute: a sharp 3-point-median peak lasting at least 2 days that
   then returns near baseline and is new against recent peaks (a
   repeating weekly cycle fails the novelty test).
5. **Confirmation.** A firing counts only with at least 6 readings
   spanning 10 days before onset and 7 readings spanning 14 days from
   onset, and only if the elevation persists (7+ readings or a 2+ day
   run), so restart transients and lone glitches never count.
6. **Classification.** `spike_recovery` when the peak stands well above
   the ending level while the ending level has not risen most of the
   way to the peak; `sustained_rise` when the post-onset level keeps
   climbing (late vs early post median, or quartile medians);
   otherwise `step_stable`.
7. **Tail rule C.** With no firing, a clear upward departure only at
   the very end — 2 to 5 elevated readings, with the gap from the
   departure midpoint under 7 days — is `insufficient_data`;
   otherwise `no_change`.

Onset is refined by walking forward from the firing point to the first
reading whose 5-point median crosses the midpoint between the
pre-change and post-change levels.

## Local verification

- Public examples: **8/8 labels, 8/8 onsets** (all within the checker's
  4-day tolerance; worst onset error 2.07 days on dev-1).
- 17 synthetic stress cases covering rule-C tails, 20%/40% steps,
  ramps, 4x rises, two-stage rises, full and partial spike recovery,
  15% drift, 30% weekly cycles, alternating operating levels, restart
  transients, sparse data, short spans, level-masked rises and
  end-of-series bursts: **17/17**.
- Performance: 30,000 readings classify in **0.09 s** (cap 1.2 s).

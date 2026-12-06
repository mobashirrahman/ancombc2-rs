# Benchmark report: campaign `20261205T124925Z-662156d-smoke`

- certified: **False** (protocol >= 7 repeats after >= 2 warm-ups: False; clean tree: False; quiet host: False -- 0 run(s) started at 1-min load > 4)
- host: 8 physical / 16 logical cores, cgroup memory.max: max
- git 662156d9c136ccf3b89ac5a4029168a1c683ba31; candidate identity 4ffbaaaec468712c

| case | valid | complete call | kernel | after kernel | VmHWM cand/orig |
| --- | --- | --- | --- | --- | --- |
| bm1-w1 | yes | 2.91x [2.84, 2.98] (0.265s / 0.091s) | 3.44x [3.39, 3.50] (0.244s / 0.071s) | -- | 0.91 |
| bm1-defaults | yes | 4.40x [4.40, 4.40] (1.433s / 0.326s) | 3.49x [3.46, 3.52] (0.218s / 0.062s) | 5.02x [5.00, 5.04] (1.188s / 0.236s) | 0.95 |
| bm2-w1 | yes | 2.65x [2.64, 2.67] (0.827s / 0.311s) | 3.23x [3.22, 3.25] (0.744s / 0.230s) | -- | 0.88 |
| bm2-w8 | yes | 1.08x [1.05, 1.10] (3.631s / 3.373s) | 1.08x [1.06, 1.11] (3.301s / 3.047s) | 1.01x [1.00, 1.02] (0.066s / 0.066s) | 1.03 |

Speedup = median(original)/median(candidate) [paired bootstrap 95% CI] (original median / candidate median).

## Gates

- **P1** (>= 3x bm5 one-worker kernel): not-measured
- **P2** (>= 2x one-worker complete call on bm4, bm5, bm6): not-measured
- **P3** (>= 5x bm6 sensitivity stage at 16 workers): blocked (ENV-1)
- **P4** (<= 70% of original peak cgroup memory on bm5 at 1 and 16 workers): blocked (ENV-2: no cgroup v2 delegation)
- **P5** (T(1)/(16 T(16)) >= 0.70 on bm5 and bm6): blocked (ENV-1)

Complete-call regressions over 5% (upper CI bound < 0.95): none

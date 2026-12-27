# Erdős #1138 — exact ratio extremes in max-gap prime intervals, extended from x=10^9 to x=10^11

Problem: for x/2 < y < x, C > 1 and d = max_{p_n<x}(p_{n+1}−p_n), is π(y+Cd) − π(y) ~ Cd/log y? Under the uniform-in-y reading this is disproved (Sunder–Kumrawat–Cheri, 2026). This repository does **not** solve or re-disprove anything and claims no prize. It extends the exact finite table of David Balsa (erdos-1138-max-gap-ratio-extremes-1e9, x ≤ 10^9) by two decades.

## Results (exact; integer y only)

For x = 10^k (k = 3..11), C ∈ {3/2, 2, 3, 4}: d(x), its first occurrence, π(x), and the exact minimum and maximum over integers y, x/2 < y < x, of R = (π(y+Cd) − π(y)) / (Cd / ln y), with argmin (smallest y), argmax (largest y) and the prime counts, are in `data/results1138_to_1e11.txt`. Rows for k ≤ 9 are identical to Balsa's table. New:

| x | d(x) | first at | π(x) | C | min R | at y | count | max R | at y | count |
|---|---|---|---|---|---|---|---|---|---|---|
| 10^10 | 354 | 4,302,407,359 | 455,052,511 | 1.5 | 0.129964 | 9,781,048,177 | 3 | 2.007681 | 7,094,049,282 | 47 |
| | | | | 2 | 0.253858 | 5,715,239,441 | 8 | 1.821666 | 6,710,965,558 | 57 |
| | | | | 3 | 0.363687 | 7,362,853,037 | 17 | 1.697199 | 6,092,441,230 | 80 |
| | | | | 4 | 0.479624 | 6,786,838,523 | 30 | 1.575379 | 7,685,695,948 | 98 |
| 10^11 | 464 | 42,652,618,343 | 4,118,054,813 | 1.5 | 0.179633 | 72,362,889,077 | 5 | 2.023560 | 83,653,910,046 | 56 |
| | | | | 2 | 0.272513 | 96,155,165,867 | 10 | 1.886639 | 72,834,099,426 | 70 |
| | | | | 3 | 0.394484 | 69,187,013,549 | 22 | 1.712212 | 78,661,388,862 | 95 |
| | | | | 4 | 0.480808 | 58,269,530,051 | 36 | 1.562660 | 89,721,551,848 | 115 |

The maximal gaps d(10^10) = 354 and d(10^11) = 464 agree with OEIS A053303 (known, not new). Observation (not a proof): for C = 1.5 the minimum rose from 0.1300 at 10^10 to 0.1796 at 10^11, so the minima are not monotone in x; the maxima stay near 2.

## Method

`src/g1138.c` (C, OpenMP). Mode `gaps K`: segmented sieve in blocks of 2^22, per-block prime counts and maximal gaps merged in order (d is taken over gaps whose first prime is < x; the straddling gap is checked separately and equals the printed value in all cases). Mode `ratio X D`: sieve of y in (X/2, X) with window (y, y+Cd] and sliding prime counts; for each count value c the first and last y with that count are kept, and since ln y increases the minimum of R for a count is at its first y and the maximum at its last, so min/max over all y are exact (R computed in double precision from the integer count and L=Cd). Ties between equal R at different y are not an issue in the data (argmin = smallest y, argmax = largest y within a count). `./g1138 gaps 11` takes about 4 min on 4 cores, `./g1138 ratio 100000000000 464` about 8 min. `src/g1138_window.c` has the same code with an optional y-range `A B`.

## Verification

- All rows with x ≤ 10^9 reproduce the original submission (values, argmin/argmax, counts).
- A separate Claude instance, given only the definition, wrote its own numpy program (validated against trial-division brute force) and reproduced exactly, on two windows of 10^6 integers y (x=10^10 near 7·10^9 and x=10^11 near 8·10^10), the minimum, maximum, argmin, argmax and counts for all four C: 16 of 16 rows (review/blind_results.txt, data/windows_reference.txt).
- Not independently checked: the full-range extremes for 10^10 and 10^11 (they rest on my program; the windows cover 0.02% and 0.002% of the range).

## Authorship

backlands420. Programs and text by Claude (Anthropic, via Claude Code); the submitter did not check the mathematics personally. No human referee. Not a priority claim: Balsa's table above is the previous one.

## Second check before publishing

A second Claude session wrote review/check2_1138.py from the definition (plain Python). Output: review/check2_1138_output.txt.
- **Full recomputation for x = 10^3 to 10^6, all four C:** d, the minimum and maximum of R, argmin, argmax and counts all match (16 rows).
- **x = 10^7 to 10^11:** at every listed argmin and argmax (40 points), the primes in (y, y+Cd] were recounted with a deterministic Miller–Rabin test and R recomputed. All counts and all R values match.
- This confirms the listed values at the listed y. That no other y beats them over the full range for x >= 10^7 still rests on src/g1138.c (plus the blind windows).

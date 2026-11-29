# Fejér-shaped searches at N = 420 and 480

| Run | Ban | Question | Size |
|---|---|---|---|
| 1. Deepening, N = 420 | 1 2 3 4 5 6 8 9 11 13 17 (shared with N = 440) | G_F(19), G_F(20), …: does the excess over the gap sum start to grow? | one process |
| 2. Gap sets, N = 420 | same | do 21 marks fit in length ≤ 419? (gap bound 21) | 4 gap sets, 1,520 jobs |
| 3. Gap sets, N = 480 | 1 2 3 4 5 6 8 10 12 14 17 (shared with N = 460) | do 23 marks fit in length ≤ 479? (gap bound 23) | 1 gap set with zero slack, 9,240 jobs |
| 4. Lower bound, N = 480 | same | is there a 22-mark ruler of length ≤ 479? | every length from 479 down to 446, the gap sum |

## Already known (sandbox, 10 Nov 2026)

- **420/440 ban.** G_F is exact through 18 marks: G_F(17) = 299 and G_F(18) = 327, both equal to the gap sum. The only excess is 2 at 3 marks, because 7 + 10 = 17 is banned. Output: `sandbox_420.txt`. Its `-s 18:327` line restates the gap sum, so it assumes nothing.
- **460/480 ban.** G_F is exact through 17 marks, with no excess anywhere. Output: `sandbox_480.txt`.
- **h_F(420) ≥ 20.** A 20-mark ruler of length 419: 0 7 19 29 49 82 119 146 160 191 217 249 267 283 311 335 350 371 396 419.
- **h_F(480) ≥ 21.** A 21-mark ruler of length 479: 0 7 16 27 40 55 76 105 135 157 191 214 249 275 313 345 376 417 442 461 479.
- **No 22-mark ruler of length ≤ 479 found yet** for the 480 ban. A deterministic search at length 479 ran about 10 CPU-minutes without finishing. That is why run 4 exists.

## What the outcomes mean

- **N = 420.** One FOUND gives h_F(420) = 21: loss 2, meeting the gap bound. Every job NONE or SKIP gives h_F(420) = 20: loss 3, one below the bound. That would be the fourth shortfall, after N = 300, 380 and 400.
- **N = 480.** One FOUND gives h_F(480) = 23: loss 1, meeting the bound. The small loss is a step artifact, since h jumps from 24 to 25 at N = 481.
- **N = 480, all NONE.** Every job NONE or SKIP shows only h_F(480) ≤ 22.
  - With a ruler from run 4, it is exactly 22: loss 2, one below the bound.
  - If run 4 ends with every length from 446 to 479 NONE, h_F(480) = 21: loss 3, two below the bound. Run 4 is itself the proof. `fixedlen` is exhaustive at each length, and no 22-mark ruler can be shorter than the gap sum, 446.

## Build (VS Code terminal)

With MinGW-w64 gcc (check with `gcc --version`):

    gcc -O3 -march=native -o gapperm.exe gapperm.c
    gcc -O3 -march=native -o bitforbid2.exe bitforbid2.c
    gcc -O3 -march=native -o fixedlen.exe fixedlen.c

With MSVC, open a Developer PowerShell for VS (or start VS Code from one), then run `cl /O2 gapperm.c`, `cl /O2 bitforbid2.c` and `cl /O2 fixedlen.c`.

`gapperm.c` and `bitforbid2.c` are unchanged from the 380/400 runs, so you can copy the .exe files you already have into this folder instead. Python 3 is needed, with no extra packages. The commands below say `python`; use `python3` if that is what your PATH has.

## Self-tests (about two minutes)

    python settle_fejer2.py selftest-ban 1         # must end "every one NONE or SKIP" (the ban reaches gapperm)
    python settle_fejer2.py selftest420-found 1    # must print FOUND within seconds
    python settle_fejer2.py selftest480-found 1    # must print FOUND within seconds
    python settle_fejer2.py selftest-none 4        # must end "every one NONE or SKIP" (380 ban: G_F(17) > 283)
    python find_lower.py 21 479 476 480 1          # must print "Verified: 21 marks fit in length 479"

The sandbox ran each of these and they passed. selftest-none took 73 s on one core. To rerun a self-test, delete its `results_selftest*.jsonl` or `lower_21_479.*` files first.

## Run 1: N = 420 deepening

    .\bitforbid2.exe 420 1 2 3 4 5 6 8 9 11 13 17 > fejer_420.txt

To watch it, run `Get-Content fejer_420.txt -Wait -Tail 5` in a second terminal.

- **Expected time.** It passes 18 marks in a few minutes; the sandbox took 190 s. At 19 marks, a zero-slack length of the 380 ban took 3,739 s on your machine, and each further length costs about 1.7 times the one before. 20 marks costs roughly 3.5 times more per length, and 21 marks is impractical.
- **Stopping.** Stop it whenever you like with Ctrl-C. Every printed `G(r) = L` line is proven. The last progress line, `searching G(r) at length L`, means every length below L is exhausted for r marks.
- **Resuming.** Use a new file name, so the old output stays:

      .\bitforbid2.exe 420 1 2 3 4 5 6 8 9 11 13 17 -s 18:327 -s 19:L > fejer_420b.txt

- **Encoding.** Windows PowerShell's `>` writes UTF-16; `settle_fejer2.py --gfile` reads that or UTF-8.

## Run 2: N = 420 gap sets

    python settle_fejer2.py 420 6 --gfile fejer_420.txt     # workers = cores - 2 while run 1 is going
    python settle_fejer2.py status 420

- **Pruning.** `--gfile` is optional. It adds G_F(19) and G_F(20) for pruning once run 1 has printed them.
- **Restarting.** Restarting with a newer `fejer_420.txt` is safe: finished jobs are skipped, and the rest use the larger table.
- **Interruptions.** Results go to `results_420.jsonl`, one line per job. After sleep, a reboot or Ctrl-C, rerun the same command. A job cut off midway restarts from its beginning. Keep the machine awake with `powercfg /change standby-timeout-ac 0`.
- **Expected cost.** Three sampled jobs finished in 37–63 CPU-seconds each, at 2.2–3.8×10⁸ nodes. With 1,444 jobs to run, that is roughly 20–30 CPU-hours, a few hours on 6–7 workers, and about twice N = 400. Three samples are few, so check `status` after the first hour.

## Run 3: N = 480 gap sets

    python settle_fejer2.py 480 [workers] [--gfile fejer_480.txt]
    python settle_fejer2.py status 480

- **Expected cost.** The sandbox couldn't bound this from above. Of five sampled two-gap prefixes, one closed at once; the other four were still running after 90–280 CPU-seconds.
- **Jobs.** Each two-gap prefix is split into about 20 three-gap jobs, so the total is at least about 30 CPU-hours and probably several times that. That means one to several days on 7 workers. The three-gap split keeps each job short, so sleep loses little.
- **Order.** I'd run it after N = 420.
- **Optional extra pruning.** Run `.\bitforbid2.exe 480 1 2 3 4 5 6 8 10 12 14 17 > fejer_480.txt` and pass it with `--gfile`. It also gives that ban's excess sequence.

## Run 4: N = 480 lower bound

    python find_lower.py 22 479 446 480 3      # 3 workers alongside run 2 or 3; status: add "status" instead of 3

This runs `fixedlen` at lengths 479, 478, … in parallel. Each process searches exhaustively at its own length. The first ruler found is re-checked and written to `lower_22_479.txt`, and the other processes are stopped. Finished lengths are logged, so a restart skips them.

- **Why 446.** 446 is the gap sum for 22 marks, so no 22-mark ruler is shorter. If every length from 479 down to 446 ends NONE, no 22-mark ruler fits in length ≤ 479 at all, and h_F(480) = 21.
- **If you started with 460.** Rerun with 446. The log is keyed to 479, so lengths already finished are skipped.
- **Cost.** A FOUND ends the run early. An all-NONE means a full 22-mark search at each of the 34 lengths, which would be expensive.

## How the gap-set search works

- **Gap sets.** A ruler's consecutive gaps are themselves differences, so they are distinct allowed values summing to the length. `settle_fejer2.py` lists every such set and has `gapperm` search all orderings of each.
- **Jobs.** Each search is split by its first two gaps (N = 420) or three gaps (N = 480).
- **Skipped jobs.** Jobs whose first gap is the largest in the set are logged as `SKIP`. That is sound: gapperm accepts a ruler only if its first gap is smaller than its last, and the mirror image of any ruler is searched in another job.
- **Pruning.** It passes G_F(r) only for windows shorter than the full ruler, never the full ruler's own bound, which is the question. Built-in values are exact sandbox results. `--gfile` accepts only `G(r) = L : ruler` lines from a file whose header ban matches, and it re-checks every ruler: r marks, length L, distinct differences, none banned. Any mismatch or disagreement with a built-in value stops the run.

## What to send back

`fejer_420.txt`, `results_420.jsonl`, `results_480.jsonl` and `lower_22_479.jsonl` (plus `.txt` if found). The output of the two `status` commands is enough for a progress check.

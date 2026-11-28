# Competitor benchmarks

sporos against MUMmer4, copMEM2, mumemto, BWA (`fastmap` SMEMs), ropebwt3 (`mem` SMEMs), simd-minimizers,
minimap2's `mm_sketch` and seed lookups, and strobealign's seed lookups, on one Linux box. Raw results are TSVs in [`results/`](results/); the tables
below come from `python3 -I tables.py`.

## Reproduce

The benchmark box needs `pixi`, `cargo`, `gcc`, `git` and `curl`. From the dev machine, mirror the checkout
(the repo is private, the box has no GitHub credentials), then run everything there:

```sh
rsync -az --exclude .pixi --exclude build ./ xaros.tail2f508.ts.net:sporos/
ssh xaros.tail2f508.ts.net
cd ~/sporos
bash benchmarks/competitors/setup_xaros.sh   # idempotent; tools, harnesses, sporos builds, data, versions.tsv
bash benchmarks/competitors/run_seeds.sh     # ~4 min
bash benchmarks/competitors/run_mems.sh      # ~1 h 45 min; PAIRS="ecoli chr21" for the ~25 min subset
bash benchmarks/competitors/run_lookups.sh   # ~10 min: seed-index lookups (sporos, minimap2, strobealign)
bash benchmarks/competitors/run_capped.sh    # ~25 min: frequency-capped MEMs against Mumemto -f/-F
bash benchmarks/competitors/run_smems.sh     # ~40 min: SMEMs and f-SMEMs against minibwa, bwa fastmap, ropebwt3
python3 -I benchmarks/competitors/tables.py  # markdown tables from results/*.tsv
```

Or all of it in order, `bash benchmarks/competitors/run_all.sh` (about 3 h). After a change to sporos alone,
`SPOROS_ONLY=1 bash benchmarks/competitors/run_all.sh` (about 20 min) times sporos again and keeps every other
tool's rows from the last full run: each runner skips the other tools (`cached`, in `lib.sh`) and checks sporos
against the outputs that run kept in `~/sporos-bench/out` (the sorted MEM sets, Mumemto's `.mems`, minibwa's
and bwa's SMEMs). Run the full suite again when a tool's version, the machine or the data changes.

`setup_xaros.sh` puts everything under `~/sporos-bench`: a pixi env with bioconda `mummer4`, `mumemto`, `bwa`
and `ropebwt3` (bioconda has no linux-64 `e-mem`, so E-MEM is skipped); copMEM2, minimap2 and simd-minimizers
at pinned commits, built with `-O3 -march=native` / `target-cpu=native`; the two seed harnesses in
[`harness/`](harness/); and snapshots of `build/sporos`, `bench_seeds` and
[`bench_seeds_fasta`](bench_seeds_fasta.mojo) for `SPOROS_LANES=8` and `16` in `~/sporos-bench/bin`, so a
rebuild of the checkout cannot change binaries mid-run.

Data (`~/sporos-bench/data`):

| pair | reference | query |
|---|---|---|
| ecoli | E. coli K-12 MG1655 `NC_000913.3` (4.6 Mbp) | E. coli O157:H7 Sakai `NC_002695.2` (5.5 Mbp) |
| chr21 | hg38 chr21 (46.7 Mbp, 6.6 Mbp N) | chimpanzee Clint_PTRv2 chr21 `NC_036900.1` (33.2 Mbp) |
| chr1 | hg38 chr1 (248.9 Mbp, 18.5 Mbp N) | T2T CHM13v2.0 chr1 (248.4 Mbp) |

CHM13 chr1 is also the input for the seed benchmarks.

## Method

- **Timing** (`lib.sh: measure`): `/usr/bin/time -v`; best wall time of 3 runs, with the user/system time of
  that run and the largest max RSS. A run longer than 60 s is not repeated (`reps` column), which only affects
  the chr1 pair. Before every measurement the script samples `/proc/stat` for 0.5 s and waits while other jobs
  keep more than 1.5 CPUs busy; the busy-CPU sample and the 1-minute load average are stored with each row
  (`busy_cpus`, `load1`). The box idles at about 0.5-1 busy CPU (desktop session), and `load1` includes
  the previous benchmark's own threads.
- **MEMs** (`run_mems.sh`), for L = 50 and 100, forward strand:
  - `sporos mem -maxmatch|-mum|-mumreference -l L -n -t T ref query`, T = 1 and 10.
  - `mummer -maxmatch|-mum|-mumreference -n -l L ref query`, single-threaded: in MUMmer 4.0.1 `-qthreads`
    only splits work across query records (no gain with one query; checked) and `-k >1 -threads` aborts
    (`terminate called after throwing an instance of 'char const*'`, empty output).
  - `copmem2 -q [-mf] -t T -l L -o out ref query` (all MEMs; copMEM2 has no MUM modes).
  - `mumemto -l L -o prefix ref query`: strict multi-MUMs, which mumemto computes over **both strands**
    (a match must be unique among both strands of both inputs), single-threaded, building its PFP/SA index
    every run. Not the same set as MUMmer's `-mum`; compared for information only. Capped at
    `MUMEMTO_TIMEOUT` (300 s) and reported as DNF beyond that. (In the recorded run the chr1 cap was
    applied by an external watchdog: the L=50 run was killed at 300 s and the L=100 run skipped.)
  - `bwa fastmap -l L idx query` (SMEMs, both strands, positions for up to 20 hits) and
    `ropebwt3 mem -t T -l L idx query` (SMEMs, both strands, no positions) from prebuilt indexes; the
    index builds (`bwa index`, `ropebwt3 build -t T -do`) are timed separately. SMEMs are a different match
    class, so these rows are context, not like-for-like.
  - Every tool writes its matches to a file (that I/O is in the timing). The sorted match sets stay in
    `~/sporos-bench/out/<pair>/` for re-checking (about 15 GB for chr1; the recorded run deleted them).
- **Correctness**: each output is reduced to the set of (query, strand, ref pos, query pos, length) and
  sorted (`LC_ALL=C sort -u`). Checks: sporos `-t 1` vs MUMmer for each mode; sporos `-t 10` vs `-t 1`;
  sporos `-maxmatch` vs copMEM2 (default and `-mf`, `-t 1` and `-t 10`); mumemto's forward-strand MUMs vs
  MUMmer `-mum` (info).
- **Seeds** (`run_seeds.sh`): kernel throughput, no FASTA parsing or output. sporos runs on 1-byte 2-bit
  codes (`CodeBuffer`), simd-minimizers on its packed 2-bit `PackedSeqVec`, `mm_sketch` on ASCII
  (and supports k ≤ 28, so its k=31 row is k=28). Single thread: best of 7 runs (sporos on chr1 and
  `mm_sketch`: 5), thread CPU time for sporos and wall time for the others; 10 threads: best wall time, with
  simd-minimizers fed 40 overlapping chunks by 10 scoped threads and `mm_sketch` 10 chunks (one per
  thread). The random inputs differ per tool (each harness draws its own uniform ACGT). Closed syncmers
  use simd-minimizers' parameterisation (s = k, window w). Output counts differ slightly between tools
  because hash functions differ.
- **CLI**: `sporos minimizers -k 21 -w 11 -t T chm13_chr1.fa > /dev/null`, end to end.

## Results (xaros: sporos 2026-11-28, other tools 2026-10-21)

**Machine**: Intel Core i9-7900X (10 cores, SMT off so 10 hardware threads, AVX-512), 91 GB RAM, Ubuntu, gcc 15.2.0.
The sporos rows are a `SPOROS_ONLY=1` run on 2026-11-28 (kernel 7.0.0-44) after the move to Mojo 1.3; every other
tool's rows are from the full run of 2026-10-21 (kernel 7.0.0-38). Shared desktop box: it idles at about 0.5-1 busy
CPU; each row's busy CPUs and load are in the TSVs. `run_seeds.sh`, `run_smems.sh` and `run_mems.sh` were run a second
time on the quiet machine because a few multi-threaded rows of the first pass ran alongside other work.

**Versions** ([`results/versions.tsv`](results/versions.tsv)):

| tool | version |
|---|---|
| sporos | `ed888c5`, Mojo 1.3.0.dev2026112705 |
| MUMmer | 4.0.1 (bioconda `mummer4`) |
| copMEM2 | git `8040165`, g++ -O3 -march=native -funroll-loops |
| mumemto | 1.4.2 (bioconda) |
| bwa | 0.7.19-r1273 (bioconda) |
| ropebwt3 | 3.10-r281 (bioconda) |
| simd-minimizers | git `a173cbe`, rustc 1.93.1, `-C target-cpu=native` |
| minimap2 (`mm_sketch`) | git `3c28777`, gcc -O3 -march=native |

### Summary

- **Correctness**: sporos equals MUMmer as a set in all 18 mode/L/pair combinations (up to 65.6 M MEMs on
  chr1 L=50), `-t 10` equals `-t 1` everywhere, and sporos `-maxmatch` equals copMEM2 (default and `-mf`,
  1 and 10 threads) in all 24 comparisons: 60/60 PASS. mumemto's forward-strand MUMs are a near-subset of
  MUMmer `-mum` (it also requires uniqueness against the reverse strands): 21887 of 21942 on ecoli L=50.
- **MEMs vs MUMmer**: 21-50x faster single-threaded on ecoli/chr21, 4.5x (`-mum` L=50) to 25.9x
  (`-maxmatch` L=100) on chr1; sporos' 10 threads add another 1.6-5.1x (MUMmer has no working threads).
- **MEMs vs copMEM2** (the strongest competitor): single-threaded 3.1-6.2x on chr21, 11-32x on ecoli
  (copMEM2 spends 0.5-1 s of system time on its fixed 1-2 GB tables), and 2.2-2.6x on chr1. copMEM2's
  `-t 10` gives no speedup on any pair (each query is a single record), so at 10 threads sporos leads
  9.3-12.4x on chr1.
- **Minimizers/syncmers**: one thread, sporos (16 lanes) is 2.0-2.7x faster than simd-minimizers on random
  and chr1 input, and 8 lanes (AVX2 width) 1.4-1.9x faster on chr1; with 10 threads sporos leads 1.15-1.59x.
  `mm_sketch` is about 18x slower than sporos on one thread.

### Where competitors win or sporos is weak

- **Multi-threaded seeds: the closest race.** On chr1 with 10 threads sporos leads by 1.15x on closed
  (w=11) syncmers (0.169 vs 0.194 ns/bp), 1.3-1.6x elsewhere; these runs last about 40 ms and vary by
  about 15% from run to run. sporos scales 5.2-6.5x from 1 to 10 threads, simd-minimizers 8.8-10.5x. (Its harness keeps each thread's positions in a private vector and
  only counts them; sporos returns one merged, ordered position list.) Until 2026-10-21 simd-minimizers
  won here; the ordered-output chain changed that.
- **`-mum` against MUMmer on repeat-dense input: the smallest margin.** On chr1 L=50, where 65.6 M MEMs
  filter down to 232,880 MUMs, sporos `-mum` takes 19.3 s single-threaded against MUMmer's 87.5 s (4.5x;
  MUMmer's `-mum` skips the work of finding every MEM), 4.2 s with 10 threads.
- **Memory on chr1 at L=50**: sporos peaks at 2.4-3.6 GB (MUMmer 6.2 GB, copMEM2 2.8 GB, `-mf` 1.8 GB).
  At L=100 it needs 1.2 GB, less than copMEM2 `-mf` (1.7 GB); on ecoli/chr21 it uses less than MUMmer and
  far less than copMEM2.
- **Threads on small inputs**: sporos `-t 10` gains 2.9x on chr21 at L=50 (0.63 vs 0.22 s) and 1.6-1.7x
  on E. coli; input reading and other fixed costs dominate at that size.
- Other notes: MUMmer 4.0.1's `-threads` needs `-k > 1`, which aborts; mumemto takes 13 s on E. coli,
  165-168 s on chr21 and did not finish chr1 within 300 s (DNF; killed); `ropebwt3 mem -t 10` and copMEM2
  `-t 10` do not speed up a single query record; `bwa fastmap` (SMEMs) is 2.9x slower than sporos
  `-maxmatch -t 1` on chr1 L=50 and needs a 216 s index build first (sporos's own SMEMs of reads come
  from its FM-index; see the main README).

The `sporos -t 10` vs `-t 1` ratios and all ratios in the tables compare at equal thread counts.

### Seed-index lookups

hg38 chr21 index, 1 M simulated 150 bp reads, one thread, reads in memory, best of 3; harnesses in
[`harness/lookup`](harness/lookup/). sporos and minimap2 index the same (w, k)-minimizers (different
hashes, near-identical density) and skip seeds with more than 20 hits; strobealign indexes randstrobes
with its defaults for 150 bp reads and its own frequency cutoff.

| | Mbp/s | hits per read | index build (1 / 8 threads) |
|---|---|---|---|
| sporos `lookup_batch`, k=19 w=12 | **151** | 27.7 | 0.29 / 0.06 s |
| sporos `lookup` (one read per call), k=19 w=12 | 52 | 27.7 | |
| minimap2 `mm_sketch` + `mm_idx_get`, k=19 w=12 | 34.6 | 27.6 | 1.64 / 1.22 s |
| sporos `lookup_batch`, k=21 w=11 | **143** | 29.0 | 0.31 / 0.06 s |
| minimap2, k=21 w=11 | 32.6 | 29.2 | 1.66 / 1.25 s |
| strobealign `find_hits` (one hit per seed) | 14.7 | 51.0 | 1.78 / 1.33 s |
| strobealign `find_hits` + every position | 13.1 | 97.2 | |

- sporos `lookup_batch` on 8 threads: 608 Mbp/s.
- strobealign does more per seed (both orientations, partial-strobe lookups, rescue), so its row is a
  reference point rather than the same work.
- minimap2 and strobealign build times include reading the FASTA; sporos's do not (about 0.03 s here).
- The harness is a lighter path than minimap2's own seeding (`mm_collect_matches` also sorts and filters).
- One-read `lookup` calls were 37 Mbp/s before short reads skipped the SIMD lanes (whose warm-up dominates
  on 150 bp): about the same as minimap2's per-read loop.

### MEMs and MUMs

**ecoli, L=50** (best wall s; user s; max RSS MB)

| tool | T | -maxmatch | -mum | -mumreference | other | max RSS MB |
|---|---:|---:|---:|---:|---|---:|
| mummer | 1 | 1.97 (1.92u) = 24.6x sporos | 1.71 (1.68u) = 21.4x sporos | 1.69 (1.65u) = 21.1x sporos |  | 72 |
| copmem2 | 1 | 1.65 (0.73u) = 20.6x sporos |  |  |  | 2095 |
| copmem2 -mf | 1 | 0.89 (0.42u) = 11.1x sporos |  |  |  | 1071 |
| copmem2 | 10 | 1.65 (0.73u) = 33.0x sporos |  |  |  | 2094 |
| copmem2 -mf | 10 | 0.89 (0.43u) = 17.8x sporos |  |  |  | 1071 |
| mumemto | 1 |  |  |  | mum (both strands): 13.17 (12.92u) | 348 |
| bwa fastmap | 1 |  |  |  | SMEM (fwd+rc): 1.29 (1.27u) | 15 |
| ropebwt3 mem | 1 |  |  |  | SMEM (fwd+rc, no pos): 2.12 (2.11u) | 22 |
| ropebwt3 mem | 10 |  |  |  | SMEM (fwd+rc, no pos): 2.11 (2.10u) | 22 |
| sporos | 1 | 0.08 (0.06u) | 0.08 (0.06u) | 0.08 (0.06u) |  | 60 |
| sporos | 10 | 0.05 (0.09u) | 0.05 (0.10u) | 0.05 (0.09u) |  | 87 |

**ecoli, L=100** (best wall s; user s; max RSS MB)

| tool | T | -maxmatch | -mum | -mumreference | other | max RSS MB |
|---|---:|---:|---:|---:|---|---:|
| mummer | 1 | 1.90 (1.87u) = 38.0x sporos | 1.70 (1.66u) = 34.0x sporos | 1.68 (1.64u) = 33.6x sporos |  | 72 |
| copmem2 | 1 | 1.58 (0.68u) = 31.6x sporos |  |  |  | 2092 |
| copmem2 -mf | 1 | 0.81 (0.35u) = 16.2x sporos |  |  |  | 1068 |
| copmem2 | 10 | 1.57 (0.68u) = 52.3x sporos |  |  |  | 2092 |
| copmem2 -mf | 10 | 0.81 (0.35u) = 27.0x sporos |  |  |  | 1068 |
| mumemto | 1 |  |  |  | mum (both strands): 12.94 (12.72u) | 348 |
| bwa fastmap | 1 |  |  |  | SMEM (fwd+rc): 1.28 (1.25u) | 15 |
| ropebwt3 mem | 1 |  |  |  | SMEM (fwd+rc, no pos): 1.65 (1.64u) | 21 |
| ropebwt3 mem | 10 |  |  |  | SMEM (fwd+rc, no pos): 1.65 (1.64u) | 21 |
| sporos | 1 | 0.05 (0.03u) | 0.05 (0.04u) | 0.05 (0.03u) |  | 43 |
| sporos | 10 | 0.03 (0.04u) | 0.03 (0.05u) | 0.03 (0.05u) |  | 55 |

Index builds: bwa index -t1 1.75 s (49 MB); ropebwt3 build -t1 0.77 s (51 MB); ropebwt3 build -t10 0.54 s (51 MB)

**chr21, L=50** (best wall s; user s; max RSS MB)

| tool | T | -maxmatch | -mum | -mumreference | other | max RSS MB |
|---|---:|---:|---:|---:|---|---:|
| mummer | 1 | 17.47 (17.07u) = 27.7x sporos | 14.61 (14.21u) = 23.2x sporos | 14.55 (14.14u) = 23.5x sporos |  | 610 |
| copmem2 | 1 | 2.74 (1.74u) = 4.3x sporos |  |  |  | 2203 |
| copmem2 -mf | 1 | 1.95 (1.41u) = 3.1x sporos |  |  |  | 1169 |
| copmem2 | 10 | 2.74 (1.71u) = 12.5x sporos |  |  |  | 2203 |
| copmem2 -mf | 10 | 1.95 (1.41u) = 8.9x sporos |  |  |  | 1169 |
| mumemto | 1 |  |  |  | mum (both strands): 168.40 (165.78u) | 3130 |
| bwa fastmap | 1 |  |  |  | SMEM (fwd+rc): 11.53 (11.42u) | 101 |
| ropebwt3 mem | 1 |  |  |  | SMEM (fwd+rc, no pos): 25.01 (24.92u) | 130 |
| ropebwt3 mem | 10 |  |  |  | SMEM (fwd+rc, no pos): 24.99 (24.90u) | 130 |
| sporos | 1 | 0.63 (0.54u) | 0.63 (0.55u) | 0.62 (0.52u) |  | 234 |
| sporos | 10 | 0.22 (0.85u) | 0.23 (0.93u) | 0.22 (0.90u) |  | 303 |

**chr21, L=100** (best wall s; user s; max RSS MB)

| tool | T | -maxmatch | -mum | -mumreference | other | max RSS MB |
|---|---:|---:|---:|---:|---|---:|
| mummer | 1 | 16.50 (16.12u) = 50.0x sporos | 14.53 (14.15u) = 42.7x sporos | 14.54 (14.14u) = 44.1x sporos |  | 610 |
| copmem2 | 1 | 2.05 (1.10u) = 6.2x sporos |  |  |  | 2158 |
| copmem2 -mf | 1 | 1.25 (0.76u) = 3.8x sporos |  |  |  | 1132 |
| copmem2 | 10 | 2.06 (1.08u) = 13.7x sporos |  |  |  | 2158 |
| copmem2 -mf | 10 | 1.26 (0.76u) = 8.4x sporos |  |  |  | 1132 |
| mumemto | 1 |  |  |  | mum (both strands): 165.48 (163.15u) | 3130 |
| bwa fastmap | 1 |  |  |  | SMEM (fwd+rc): 10.99 (10.90u) | 101 |
| ropebwt3 mem | 1 |  |  |  | SMEM (fwd+rc, no pos): 17.85 (17.77u) | 118 |
| ropebwt3 mem | 10 |  |  |  | SMEM (fwd+rc, no pos): 17.84 (17.78u) | 118 |
| sporos | 1 | 0.33 (0.26u) | 0.34 (0.27u) | 0.33 (0.26u) |  | 149 |
| sporos | 10 | 0.15 (0.48u) | 0.16 (0.51u) | 0.15 (0.44u) |  | 170 |

Index builds: bwa index -t1 33.32 s (74 MB); ropebwt3 build -t1 8.33 s (493 MB); ropebwt3 build -t10 6.60 s (493 MB)

**chr1, L=50** (best wall s; user s; max RSS MB)

| tool | T | -maxmatch | -mum | -mumreference | other | max RSS MB |
|---|---:|---:|---:|---:|---|---:|
| mummer | 1 | 158.85 (153.42u) = 8.8x sporos | 87.54 (85.61u) = 4.5x sporos | 87.62 (85.68u) = 5.2x sporos |  | 6246 |
| copmem2 | 1 | 47.04 (45.03u) = 2.6x sporos |  |  |  | 2794 |
| copmem2 -mf | 1 | 46.26 (44.77u) = 2.6x sporos |  |  |  | 1758 |
| copmem2 | 10 | 46.79 (44.85u) = 12.5x sporos |  |  |  | 2794 |
| copmem2 -mf | 10 | 46.43 (44.92u) = 12.4x sporos |  |  |  | 1758 |
| mumemto | 1 |  |  |  | mum (both strands): DNF (timeout 300 s) |  |
| bwa fastmap | 1 |  |  |  | SMEM (fwd+rc): 52.06 (51.62u) | 596 |
| ropebwt3 mem | 1 |  |  |  | SMEM (fwd+rc, no pos): 183.53 (183.07u) | 771 |
| ropebwt3 mem | 10 |  |  |  | SMEM (fwd+rc, no pos): 183.75 (183.30u) | 771 |
| sporos | 1 | 18.12 (16.18u) | 19.25 (17.30u) | 16.92 (15.15u) |  | 3083 |
| sporos | 10 | 3.75 (20.87u) | 4.18 (24.59u) | 3.31 (18.64u) |  | 3589 |

**chr1, L=100** (best wall s; user s; max RSS MB)

| tool | T | -maxmatch | -mum | -mumreference | other | max RSS MB |
|---|---:|---:|---:|---:|---|---:|
| mummer | 1 | 125.77 (123.42u) = 25.9x sporos | 87.00 (85.13u) = 17.7x sporos | 87.41 (85.56u) = 18.2x sporos |  | 3123 |
| copmem2 | 1 | 10.96 (9.46u) = 2.3x sporos |  |  |  | 2723 |
| copmem2 -mf | 1 | 10.83 (9.84u) = 2.2x sporos |  |  |  | 1674 |
| copmem2 | 10 | 10.92 (9.45u) = 9.4x sporos |  |  |  | 2722 |
| copmem2 -mf | 10 | 10.82 (9.80u) = 9.3x sporos |  |  |  | 1674 |
| mumemto | 1 |  |  |  | mum (both strands): DNF (timeout 300 s) |  |
| bwa fastmap | 1 |  |  |  | SMEM (fwd+rc): 51.47 (51.05u) | 596 |
| ropebwt3 mem | 1 |  |  |  | SMEM (fwd+rc, no pos): 178.54 (178.05u) | 749 |
| ropebwt3 mem | 10 |  |  |  | SMEM (fwd+rc, no pos): 178.49 (178.03u) | 749 |
| sporos | 1 | 4.85 (4.36u) | 4.91 (4.46u) | 4.80 (4.34u) |  | 1172 |
| sporos | 10 | 1.16 (6.18u) | 1.22 (6.77u) | 1.10 (6.13u) |  | 1196 |

Index builds: bwa index -t1 216.29 s (359 MB); ropebwt3 build -t1 50.50 s (2614 MB); ropebwt3 build -t10 41.00 s (2614 MB)

### Correctness checks

| pair | L | check | n (a) | n (b) | only a | only b | result |
|---|---:|---|---:|---:|---:|---:|---|
| ecoli | 50 | sporos=mummer -maxmatch | 23008 | 23008 | 0 | 0 | PASS |
| ecoli | 50 | sporos -t10=-t1 -maxmatch | 23008 | 23008 | 0 | 0 | PASS |
| ecoli | 50 | sporos=mummer -mum | 21942 | 21942 | 0 | 0 | PASS |
| ecoli | 50 | sporos -t10=-t1 -mum | 21942 | 21942 | 0 | 0 | PASS |
| ecoli | 50 | sporos=mummer -mumreference | 22158 | 22158 | 0 | 0 | PASS |
| ecoli | 50 | sporos -t10=-t1 -mumreference | 22158 | 22158 | 0 | 0 | PASS |
| ecoli | 50 | sporos=copmem2 -t1 | 23008 | 23008 | 0 | 0 | PASS |
| ecoli | 50 | sporos=copmem2 -mf -t1 | 23008 | 23008 | 0 | 0 | PASS |
| ecoli | 50 | sporos=copmem2 -t10 | 23008 | 23008 | 0 | 0 | PASS |
| ecoli | 50 | sporos=copmem2 -mf -t10 | 23008 | 23008 | 0 | 0 | PASS |
| ecoli | 50 | mumemto(+,+) vs mummer -mum | 21887 | 21942 | 1 | 56 | info |
| ecoli | 100 | sporos=mummer -maxmatch | 12048 | 12048 | 0 | 0 | PASS |
| ecoli | 100 | sporos -t10=-t1 -maxmatch | 12048 | 12048 | 0 | 0 | PASS |
| ecoli | 100 | sporos=mummer -mum | 11497 | 11497 | 0 | 0 | PASS |
| ecoli | 100 | sporos -t10=-t1 -mum | 11497 | 11497 | 0 | 0 | PASS |
| ecoli | 100 | sporos=mummer -mumreference | 11609 | 11609 | 0 | 0 | PASS |
| ecoli | 100 | sporos -t10=-t1 -mumreference | 11609 | 11609 | 0 | 0 | PASS |
| ecoli | 100 | sporos=copmem2 -t1 | 12048 | 12048 | 0 | 0 | PASS |
| ecoli | 100 | sporos=copmem2 -mf -t1 | 12048 | 12048 | 0 | 0 | PASS |
| ecoli | 100 | sporos=copmem2 -t10 | 12048 | 12048 | 0 | 0 | PASS |
| ecoli | 100 | sporos=copmem2 -mf -t10 | 12048 | 12048 | 0 | 0 | PASS |
| ecoli | 100 | mumemto(+,+) vs mummer -mum | 11475 | 11497 | 1 | 23 | info |
| chr21 | 50 | sporos=mummer -maxmatch | 508649 | 508649 | 0 | 0 | PASS |
| chr21 | 50 | sporos -t10=-t1 -maxmatch | 508649 | 508649 | 0 | 0 | PASS |
| chr21 | 50 | sporos=mummer -mum | 220360 | 220360 | 0 | 0 | PASS |
| chr21 | 50 | sporos -t10=-t1 -mum | 220360 | 220360 | 0 | 0 | PASS |
| chr21 | 50 | sporos=mummer -mumreference | 230872 | 230872 | 0 | 0 | PASS |
| chr21 | 50 | sporos -t10=-t1 -mumreference | 230872 | 230872 | 0 | 0 | PASS |
| chr21 | 50 | sporos=copmem2 -t1 | 508649 | 508649 | 0 | 0 | PASS |
| chr21 | 50 | sporos=copmem2 -mf -t1 | 508649 | 508649 | 0 | 0 | PASS |
| chr21 | 50 | sporos=copmem2 -t10 | 508649 | 508649 | 0 | 0 | PASS |
| chr21 | 50 | sporos=copmem2 -mf -t10 | 508649 | 508649 | 0 | 0 | PASS |
| chr21 | 50 | mumemto(+,+) vs mummer -mum | 214881 | 220360 | 2 | 5481 | info |
| chr21 | 100 | sporos=mummer -maxmatch | 113188 | 113188 | 0 | 0 | PASS |
| chr21 | 100 | sporos -t10=-t1 -maxmatch | 113188 | 113188 | 0 | 0 | PASS |
| chr21 | 100 | sporos=mummer -mum | 103127 | 103127 | 0 | 0 | PASS |
| chr21 | 100 | sporos -t10=-t1 -mum | 103127 | 103127 | 0 | 0 | PASS |
| chr21 | 100 | sporos=mummer -mumreference | 103893 | 103893 | 0 | 0 | PASS |
| chr21 | 100 | sporos -t10=-t1 -mumreference | 103893 | 103893 | 0 | 0 | PASS |
| chr21 | 100 | sporos=copmem2 -t1 | 113188 | 113188 | 0 | 0 | PASS |
| chr21 | 100 | sporos=copmem2 -mf -t1 | 113188 | 113188 | 0 | 0 | PASS |
| chr21 | 100 | sporos=copmem2 -t10 | 113188 | 113188 | 0 | 0 | PASS |
| chr21 | 100 | sporos=copmem2 -mf -t10 | 113188 | 113188 | 0 | 0 | PASS |
| chr21 | 100 | mumemto(+,+) vs mummer -mum | 101765 | 103127 | 2 | 1364 | info |
| chr1 | 50 | sporos=mummer -maxmatch | 65640548 | 65640548 | 0 | 0 | PASS |
| chr1 | 50 | sporos -t10=-t1 -maxmatch | 65640548 | 65640548 | 0 | 0 | PASS |
| chr1 | 50 | sporos=mummer -mum | 232880 | 232880 | 0 | 0 | PASS |
| chr1 | 50 | sporos -t10=-t1 -mum | 232880 | 232880 | 0 | 0 | PASS |
| chr1 | 50 | sporos=mummer -mumreference | 431409 | 431409 | 0 | 0 | PASS |
| chr1 | 50 | sporos -t10=-t1 -mumreference | 431409 | 431409 | 0 | 0 | PASS |
| chr1 | 50 | sporos=copmem2 -t1 | 65640548 | 65640548 | 0 | 0 | PASS |
| chr1 | 50 | sporos=copmem2 -mf -t1 | 65640548 | 65640548 | 0 | 0 | PASS |
| chr1 | 50 | sporos=copmem2 -t10 | 65640548 | 65640548 | 0 | 0 | PASS |
| chr1 | 50 | sporos=copmem2 -mf -t10 | 65640548 | 65640548 | 0 | 0 | PASS |
| chr1 | 50 | mumemto(+,+) vs mummer -mum | NA | 232880 | NA | 232880 | DNF |
| chr1 | 100 | sporos=mummer -maxmatch | 7469747 | 7469747 | 0 | 0 | PASS |
| chr1 | 100 | sporos -t10=-t1 -maxmatch | 7469747 | 7469747 | 0 | 0 | PASS |
| chr1 | 100 | sporos=mummer -mum | 202839 | 202839 | 0 | 0 | PASS |
| chr1 | 100 | sporos -t10=-t1 -mum | 202839 | 202839 | 0 | 0 | PASS |
| chr1 | 100 | sporos=mummer -mumreference | 334935 | 334935 | 0 | 0 | PASS |
| chr1 | 100 | sporos -t10=-t1 -mumreference | 334935 | 334935 | 0 | 0 | PASS |
| chr1 | 100 | sporos=copmem2 -t1 | 7469747 | 7469747 | 0 | 0 | PASS |
| chr1 | 100 | sporos=copmem2 -mf -t1 | 7469747 | 7469747 | 0 | 0 | PASS |
| chr1 | 100 | sporos=copmem2 -t10 | 7469747 | 7469747 | 0 | 0 | PASS |
| chr1 | 100 | sporos=copmem2 -mf -t10 | 7469747 | 7469747 | 0 | 0 | PASS |
| chr1 | 100 | mumemto(+,+) vs mummer -mum | NA | 202839 | NA | 202839 | DNF |

### Minimizers and syncmers

**random100M, 1 thread** (ns/bp, lower is better)

| mode | k | w | simd-minimizers | minimap2 mm_sketch | sporos (lanes=8) | sporos (lanes=16) |
|---|---:|---:|---:|---:|---:|---:|
| fwd | 21 | 11 | 1.8630 |  | 1.1308 | 0.9096 |
| can | 21 | 11 | 2.1550 | 18.3030 | 1.2332 | 0.9644 |
| closed-fwd | 21 | 11 | 2.0590 |  | 1.2120 | 0.9449 |
| closed-can | 21 | 11 | 2.5840 |  | 1.2958 | 0.9839 |
| fwd | 31 | 19 | 1.7940 |  | 1.0355 | 0.8017 |
| can | 31 | 19 | 1.9120 |  | 1.1381 | 0.8686 |
| closed-fwd | 31 | 19 | 1.9610 |  | 1.1207 | 0.8073 |
| closed-can | 31 | 19 | 2.3450 |  | 1.1926 | 0.8581 |
| open-fwd | 16 | 5 | 1.9960 |  | 1.1967 | 0.9904 |
| open-can | 15 | 5 | 2.5430 |  |  |  |
| can | 28 | 19 |  | 15.9330 |  |  |
| fwd | 15 | 10 |  |  | 1.1481 | 0.9250 |
| fwd-ascii | 15 | 10 |  |  | 1.1966 | 0.8745 |
| can | 15 | 10 |  |  | 1.2332 | 0.9767 |
| can-ascii | 15 | 10 |  |  | 1.2934 | 1.0789 |
| closed-fwd | 15 | 10 |  |  | 1.2235 | 0.9647 |
| closed-can | 15 | 10 |  |  | 1.3209 | 1.0062 |
| fwd-ascii | 21 | 11 |  |  | 1.1890 | 0.9265 |
| can-ascii | 21 | 11 |  |  | 1.2860 | 0.9898 |
| fwd-ascii | 31 | 19 |  |  | 1.0910 | 0.7646 |
| can-ascii | 31 | 19 |  |  | 1.1923 | 0.8904 |
| open-can | 16 | 5 |  |  | 1.2842 | 0.9696 |
| open-set-fwd | 16 | 5 |  |  | 1.6606 | 1.4035 |
| open-set-can | 16 | 5 |  |  | 1.7378 | 1.4190 |

**chm13_chr1, 1 thread** (ns/bp, lower is better)

| mode | k | w | simd-minimizers | minimap2 mm_sketch | sporos (lanes=8) | sporos (lanes=16) |
|---|---:|---:|---:|---:|---:|---:|
| fwd | 21 | 11 | 1.8340 |  | 1.1375 | 0.8275 |
| can | 21 | 11 | 2.1370 | 17.1110 | 1.4375 | 0.9625 |
| closed-fwd | 21 | 11 | 2.0300 |  | 1.1993 | 0.9447 |
| closed-can | 21 | 11 | 2.5460 |  | 1.3095 | 0.9995 |
| fwd | 31 | 19 | 1.6270 |  | 1.0425 | 0.7343 |
| can | 31 | 19 | 1.9100 |  | 1.3443 | 0.8688 |
| closed-fwd | 31 | 19 | 1.7950 |  | 1.0811 | 0.8100 |
| closed-can | 31 | 19 | 2.3230 |  | 1.2129 | 0.8793 |
| open-fwd | 16 | 5 | 1.9820 |  |  |  |
| open-can | 15 | 5 | 2.5140 |  |  |  |
| can | 28 | 19 |  | 15.2860 |  |  |

**chm13_chr1, 10 threads** (ns/bp, lower is better)

| mode | k | w | simd-minimizers | minimap2 mm_sketch | sporos (lanes=16) |
|---|---:|---:|---:|---:|---:|
| fwd | 21 | 11 | 0.2080 |  | 0.1589 |
| can | 21 | 11 | 0.2070 | 1.9760 | 0.1615 |
| closed-fwd | 21 | 11 | 0.1940 |  | 0.1689 |
| closed-can | 21 | 11 | 0.2480 |  | 0.1670 |
| fwd | 31 | 19 | 0.1560 |  | 0.1123 |
| can | 31 | 19 | 0.1890 |  | 0.1358 |
| closed-fwd | 31 | 19 | 0.1720 |  | 0.1246 |
| closed-can | 31 | 19 | 0.2240 |  | 0.1407 |
| open-fwd | 16 | 5 | 0.1920 |  |  |
| open-can | 15 | 5 | 0.2450 |  |  |
| can | 28 | 19 |  | 1.9150 |  |

**sporos minimizers CLI, CHM13 chr1** (`-k 21 -w 11`, output to /dev/null)

| threads | wall s | user s | max RSS MB |
|---:|---:|---:|---:|
| 1 | 0.75 | 0.52 | 570 |
| 10 | 0.26 | 0.93 | 489 |

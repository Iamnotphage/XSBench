# XSBench — MT-3000 backend

An MT-3000 (Matrix-3000) port of the XSBench macroscopic cross-section lookup
kernel. This directory is the only addition this fork makes to upstream
[ANL-CESAR/XSBench](https://github.com/ANL-CESAR/XSBench) (base commit
`ba08e52`).

## Why MT-3000 is a distinct target

MT-3000 pairs 16 general-purpose CPU cores (the GP zone, running Linux) with
four autonomous acceleration clusters. Each cluster holds 24 acceleration
arrays, and each array is one control core plus 16 acceleration cores driven in
lock-step by a single instruction stream.

The part that matters for this benchmark is the memory hierarchy: it is
**software managed**, with no hardware cache backing the acceleration cores.

| Level  | Capacity        | Scope                     |
|--------|-----------------|---------------------------|
| SM/CM  | 64 KB/array     | control core, private     |
| AM     | 768 KB/array    | 16 acceleration cores     |
| GSM    | 6 MB/cluster    | shared within cluster     |
| HBSM   | 48 MB/cluster   | shared within cluster     |
| DDR    | 32 GB/cluster   | shared within cluster     |

Moving data between levels requires explicit DMA. A kernel that simply
dereferences host-supplied pointers — as this baseline does — runs entirely out
of DDR, which makes the cross-section lookup a demanding memory-access
optimization target: its access pattern is binary-search driven and irregular,
so it neither streams nor tiles trivially.

## Building

Requires the MT-3000 programming environment. The paths at the top of the
`Makefile` assume the Tianhe layout:

```
/thfs3/software/programming_env/mt3000_programming_env
```

```bash
make          # builds ./xsbench (host) and ./xsbench.dev.dat (device image)
make clean
```

The host program is compiled with `gcc`; the device kernel with `MT-3000-gcc`,
linked by `MT-3000-ld`, and packed into a `.dev.dat` image by
`MT-3000-makedat`. `-ffp-contract=off` is set for the device so its
floating-point rounding matches the host reference (see *Verification* below).

## Running

Command-line options mirror the upstream backends, so a given invocation means
the same thing here as it does under `openmp-threading/`:

```bash
./xsbench -s small -g 200 -G unionized -l 100000
```

| Option | Meaning | Default |
|--------|---------|---------|
| `-s <size>`   | H-M benchmark size: `small`, `large`, `XL`, `XXL` | `large` |
| `-g <n>`      | Gridpoints per nuclide (overrides the `-s` default) | 11303 |
| `-G <type>`   | Grid search type: `unionized`, `nuclide`, `hash` | `unionized` |
| `-l <n>`      | Total number of cross-section lookups | 17000000 |
| `-h <n>`      | Hash bins (only with `-G hash`) | 10000 |
| `-t <n>`      | hthreads device threads | 24 |
| `-c <0-3>`    | Acceleration cluster id — **MT-3000 specific** | 0 |

Two deliberate differences from upstream:

- Only the **event-based** simulation method is implemented. `-m history` is
  rejected with an error rather than silently ignored.
- `-b` (binary mode) and `-k` (kernel id) are not accepted.

Problem size is a run-time option, not a compile-time macro, so one build
covers every configuration.

### Memory footprint

The nuclide grid dominates, at `n_isotopes × n_gridpoints × 48` bytes. It is
allocated in DDR via `hthread_malloc`, and the host prints the total at startup.

| Configuration            | Nuclide grid |
|--------------------------|--------------|
| `-s small -g 200`        | 0.65 MB      |
| `-s small -g 1000`       | 3.3 MB       |
| `-s small` (g=11303)     | 37 MB        |
| `-s large` (default)     | 193 MB       |

## Verification

Every run recomputes the whole lookup set on the GP CPU and checks the DSP
result against it. Two things are reported:

- **Per-lookup comparison** — how many of the `-l` lookups disagree. The
  compared value is an integer channel index, so this localizes failures. A
  nonzero exit status is returned if any lookup differs, which means a broken
  kernel cannot be mistaken for a fast one in a batch run.
- **Checksum** — the sum of channel indices modulo 999983, matching upstream's
  reduction in `openmp-threading/Main.c`. This is directly comparable against
  the other backends and against published XSBench numbers.

The port's CPU reference has been cross-checked against upstream across all
three grid types and both H-M sizes; checksums agree exactly.

## Files

| File | Purpose |
|------|---------|
| `xsbench.hos.c`     | Host: data generation, kernel launch, CPU reference, verification |
| `xsbench.dev.c`     | Device: `xs_lookup_kernel`, a transliteration of upstream `Simulation.c` |
| `io.c`              | Command-line parsing, mirroring upstream `io.c` |
| `XSbench_header.h`  | Shared data structures and run-time inputs |
| `tools/`            | Host-side analysis programs; see *Analysis tools* |

The baseline kernel intentionally performs **no** memory optimization: no DMA
staging, no AM/SM residency, no vectorization. It reads DDR directly, matching
the style of the reference PolyBench MT-3000 port, so that optimization work
has an unoptimized starting point.

## Analysis tools

`tools/` holds host-only programs used to characterize the access pattern
before committing to an optimization strategy. They are not part of the
benchmark and do not need the MT-3000 toolchain — each carries its build
command in a header comment.

- `cache_sim.c` — replays XSBench's lookup address stream through a
  direct-mapped software cache sized for MT-3000's 64 KB SM, sweeping the
  cache geometry. Used to decide whether a software cache is viable here.
- `probe.c` — separates spatial hits (the two adjacent grid points every lookup
  reads) from genuine reuse. This distinction matters: aggregate hit rate
  overstates locality substantially, because one of the two reads per lookup
  almost always lands on a line just fetched.

## Citing

This port does not change the citation requirements. Please cite the original
XSBench paper:

> J. R. Tramm, A. R. Siegel, T. Islam, and M. Schulz, "XSBench - The
> Development and Verification of a Performance Abstraction for Monte Carlo
> Reactor Analysis," PHYSOR 2014, Kyoto.

See the repository root [`LICENSE`](../LICENSE) — unchanged from upstream, with
the Argonne National Laboratory copyright retained.

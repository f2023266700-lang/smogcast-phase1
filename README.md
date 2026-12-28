# CCP-1 SmogCast: serial implementation

## Overview

This repository contains a serial C implementation of the CCP-1 SmogCast
simulation. It advances a two-dimensional PM2.5 concentration field over a
48-hour period for an ensemble of independent members, then writes hourly
district statistics and the ensemble exceedance count.

The shared model parameters, forcing functions, ghost-cell conventions and
statistics are in `smog_common.h`. The time-stepping driver and stencil update
are in `smog_serial.c`.

## A1.1 — Model and implementation

The domain is a 120 km by 120 km square divided into `n × n` cells. Each
ensemble member starts at the background concentration. For every simulated
hour, the program updates wind, emissions and the ghost-cell boundaries, then
advances the concentration field using a stable time step.

At each cell and time step the program computes diffusion with a five-point
Laplacian, advection with upwind differences selected by the wind direction,
decay, and the emission source. It reads from the current concentration array
and writes to a second array; after each step, the array pointers are swapped.
This keeps each step's reads separate from its writes.

After each hour, the program records the nine district means and maxima,
population-weighted exposure, and exceedance counts. It tracks each cell's
maximum end-of-hour concentration over the 48 hours and uses those peaks for
the final ensemble probability count.

## A1.2 — Loop parallelism

| Loop | Independent iterations? | Why | OpenMP / MPI / CUDA use |
|---|---|---|---|
| Members `m` | Yes, apart from the final count reduction | Members evolve separate concentration and peak fields. | OpenMP parallel loop with reduction; MPI can assign members to ranks; CUDA can map members to separate blocks or grids. |
| Hours `h` | No, within one member | Each hour starts from the concentration field produced by the previous hour. | Keep hours sequential; parallelize members or the work within each hour instead. |
| Steps `s` | No | Each step reads the previous step's concentration field. | Keep steps sequential; parallelize cells within a step. |
| Cells `j, i` | Yes, within one step | Each cell reads the unchanged current field and writes only its own cell in the next field. | OpenMP parallel loops or tiles; MPI subdomains with halo exchange; CUDA threads over the 2-D grid. |

## Timing results

The following are five serial runs per tier. Times are seconds; “min” and
“median” are calculated across the five runs.

| Tier | Metric | Min | Median |
|---|---|---:|---:|
| S (`n=120`, `M=32`) | Total | 4.286 | 4.405 |
| S (`n=120`, `M=32`) | Stencil | 2.424 | 2.493 |
| S (`n=120`, `M=32`) | Host | 1.547 | 1.583 |
| S (`n=120`, `M=32`) | Stats | 0.314 | 0.330 |
| M (`n=480`, `M=4`) | Total | 25.386 | 25.479 |
| M (`n=480`, `M=4`) | Stencil | 21.675 | 21.702 |
| M (`n=480`, `M=4`) | Host | 3.098 | 3.141 |
| M (`n=480`, `M=4`) | Stats | 0.609 | 0.618 |

Host work is about 36% of S's median total time and 12% of M's. This is
consistent with host work being a much larger fraction of the smaller tier.

### Hardware and measurement context

- CPU reported by the VM: AMD EPYC 7763 64-Core Processor.
- VM-visible CPUs: 2 logical CPUs (1 reported core, 2 threads per core).
- Compiler: GCC 13.3.0.
- The recorded timings are for the serial program on a shared cloud VM.
  Compiler optimization flags were not recorded, so these numbers should be
  treated as measurements of that build and environment, not as hardware
  peak performance.
- The EPYC 7763's theoretical per-socket memory bandwidth is approximately
  204.8 GB/s; actual bandwidth available to this VM was not measured.

## A1.4 — Performance analysis

### Work and time per cell update

Work per member is `n² × steps`, where `steps` is the number of time steps in
the full 48-hour run:

| Tier | Steps/hour | Updates/member | Updates across tier |
|---|---:|---:|---:|
| S | 25 | 17,280,000 | 552,960,000 |
| M | 109 | 1,205,452,800 | 4,821,811,200 |

Dividing median total time by all updates gives approximately **7.97 ns per
update for S** and **5.28 ns per update for M**. Total time also includes host
and statistics work. For a like-for-like stencil comparison, dividing median
stencil time by all updates gives **4.51 ns/update for S** and
**4.50 ns/update for M**. The stencil rates therefore agree closely across
the tiers.

### Memory traffic estimate

Assuming a worst-case 56 bytes moved per cell update (five concentration
reads, one source read and one write, at 8 bytes each), estimated traffic
divided by median stencil time is about **12.4 GB/s for both tiers**. If cache
reuse reduces traffic to 16–24 bytes per update, the estimate is about
**3.5–5.3 GB/s**.

These are traffic-based estimates, not measured DRAM bandwidth. The worst-case
estimate is well below the CPU platform's theoretical bandwidth, which does
not by itself prove the program is bandwidth-bound. The VM's actual bandwidth
and cache behavior were not measured, so the bottleneck cannot be determined
conclusively from these timings alone.

### Prediction

**Prediction (not measured):** an OpenMP implementation using four threads on
the M tier will bring median stencil time below **10.9 seconds** (at least a
2× speedup from the serial median of 21.702 seconds). The VM exposes only two
logical CPUs, so I expect shared-VM scheduling and CPU availability to limit
scaling before memory bandwidth does.

## Build, run and verify

Build the serial executable:

```sh
gcc -O3 -std=c11 -Wall -Wextra smog_serial.c -lm -o smog_serial
```

Run either tier and compare its output with the supplied reference:

```sh
./smog_serial 120 32 mine_S.txt
python3 compare.py ref_S_n120_M32.txt mine_S.txt

./smog_serial 480 4 mine_M.txt
python3 compare.py ref_M_n480_M4.txt mine_M.txt
```

Both recorded output files passed `compare.py` against their supplied
references at the default relative tolerance of `1e-9`; the reported
`prob_sum` also matched for both tiers.

## AI assistance disclosure

An AI assistant helped organize the loop-parallelism explanation, calculate
the performance-analysis values, and draft this README. The implementation
outputs were checked against the supplied CCP reference files with
`compare.py`. The reported timing runs and hardware details are from the
provided run output and VM information.

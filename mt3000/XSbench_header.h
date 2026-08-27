#ifndef __XSBENCH_MT3000_HEADER_H__
#define __XSBENCH_MT3000_HEADER_H__

#include <stdint.h>

/* Grid types (mirrors upstream XSbench_header.h) */
#define UNIONIZED 0
#define NUCLIDE   1
#define HASH      2

/* Simulation types */
#define HISTORY_BASED 1
#define EVENT_BASED   2

#define STARTING_SEED 1070

/* Number of reaction channels produced per lookup */
#define N_XS_CHANNELS 5

/* Number of materials in the H-M reactor model */
#define N_MATS 12

/*
 * Cross-section data for one (nuclide, energy) grid point.
 * Layout is identical to upstream so a given seed produces the same grid and
 * the CPU reference agrees with the OpenMP version bit-for-bit.
 */
typedef struct {
    double energy;
    double total_xs;
    double elastic_xs;
    double absorbtion_xs;
    double fission_xs;
    double nu_fission_xs;
} NuclideGridPoint;

/*
 * Run-time inputs, same fields and same defaults as upstream Inputs.
 * The device kernel receives every size as a scalar argument, so nothing here
 * needs to be known at compile time.
 */
typedef struct {
    long n_isotopes;
    long n_gridpoints;
    int lookups;
    int particles;
    int grid_type;
    int hash_bins;
    int simulation_method;
    const char *HM;
    int nthreads;
    int cluster_id;
} Inputs;

/* Device image and kernel entry point */
#define DEV_PROGRAM "./xsbench.dev.dat"
#define KERNEL_NAME "xs_lookup_kernel"

/*
 * One hthreads device thread occupies a full acceleration array, and a cluster
 * exposes 24 of them, so this is the natural default (matches PolyBenchMT).
 */
#define DEFAULT_NTHREADS 24

/* io.c */
Inputs read_CLI(int argc, char *argv[]);
void print_CLI_error(void);
void print_inputs(Inputs in);

#endif /* __XSBENCH_MT3000_HEADER_H__ */

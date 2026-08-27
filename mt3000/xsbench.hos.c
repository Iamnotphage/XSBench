/*
 * MT-3000 host program for the XSBench cross-section lookup.
 *
 * Responsibilities, following the PolyBenchMT host/device split:
 *   1. generate the nuclide grid, unionized grid and material tables in
 *      DSP-visible memory (hthread_malloc instead of malloc),
 *   2. launch xs_lookup_kernel on one acceleration cluster,
 *   3. run the same lookup on the GP CPU and compare, so correctness is
 *      verified rather than assumed,
 *   4. report timing and the XSBench figure of merit.
 *
 * Data generation is a port of upstream GridInit.c / Materials.c and produces
 * an identical grid and identical per-lookup results to the upstream
 * event-based kernel for a given seed and problem size. The reported checksum
 * uses upstream's reduction (sum mod 999983), so it can be compared directly
 * against the other backends.
 */

#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/time.h>

#include "XSbench_header.h"
#include "hthread_host.h"

/* --- Host-side RNG (must match the device kernel bit-for-bit) --- */

static double LCG_random_double(uint64_t *seed) {
    const uint64_t m = 9223372036854775808ULL;
    const uint64_t a = 2806196910506780709ULL;
    const uint64_t c = 1ULL;
    *seed = (a * (*seed) + c) % m;
    return (double)(*seed) / (double)m;
}

static uint64_t fast_forward_LCG(uint64_t seed, uint64_t n) {
    const uint64_t m = 9223372036854775808ULL;
    uint64_t a = 2806196910506780709ULL;
    uint64_t c = 1ULL;

    n = n % m;
    uint64_t a_new = 1;
    uint64_t c_new = 0;

    while (n > 0) {
        if (n & 1) {
            a_new *= a;
            c_new = c_new * a + c;
        }
        c *= (a + 1);
        a *= a;
        n >>= 1;
    }

    return (a_new * seed + c_new) % m;
}

static int pick_mat(uint64_t *seed) {
    double dist[N_MATS] = {0.140, 0.052, 0.275, 0.134, 0.154, 0.064,
                           0.066, 0.055, 0.008, 0.015, 0.025, 0.013};
    double roll = LCG_random_double(seed);

    for (int i = 0; i < N_MATS; i++) {
        double running = 0;
        for (int j = i; j > 0; j--)
            running += dist[j];
        if (roll < running)
            return i;
    }
    return 0;
}

/* --- Timing --- */

static double get_time(void) {
    struct timeval tv;
    gettimeofday(&tv, NULL);
    return tv.tv_sec + tv.tv_usec * 1.0e-6;
}

/* --- Sorting helpers (upstream XSutils.c) --- */

static int NGP_compare(const void *a, const void *b) {
    const NuclideGridPoint *i = a;
    const NuclideGridPoint *j = b;
    if (i->energy > j->energy) return 1;
    if (i->energy < j->energy) return -1;
    return 0;
}

static int double_compare(const void *a, const void *b) {
    const double *i = a;
    const double *j = b;
    if (*i > *j) return 1;
    if (*i < *j) return -1;
    return 0;
}

/* --- Simulation data, all resident in DSP-visible memory --- */

typedef struct {
    int *num_nucs;
    double *concs;
    int *mats;
    double *unionized_energy_array;
    int *index_grid;
    NuclideGridPoint *nuclide_grid;
    int *verification;

    long length_nuclide_grid;
    long length_unionized_energy_array;
    long length_index_grid;
    int max_num_nucs;
    size_t nbytes;
} SimulationData;

static void load_num_nucs(long n_isotopes, int *num_nucs) {
    num_nucs[0] = (n_isotopes == 68) ? 34 : 321;
    num_nucs[1] = 5;
    num_nucs[2] = 4;
    num_nucs[3] = 4;
    num_nucs[4] = 27;
    num_nucs[5] = 21;
    num_nucs[6] = 21;
    num_nucs[7] = 21;
    num_nucs[8] = 21;
    num_nucs[9] = 21;
    num_nucs[10] = 9;
    num_nucs[11] = 9;
}

/* Nuclide composition of each material, verbatim from upstream Materials.c. */
static void load_mats(const int *num_nucs, long n_isotopes, int max_num_nucs, int *mats) {
    int mats0_Sml[] = {58, 59, 60, 61, 40, 42, 43, 44, 45, 46, 1, 2, 3, 7,
                       8, 9, 10, 29, 57, 47, 48, 0, 62, 15, 33, 34, 52, 53,
                       54, 55, 56, 18, 23, 41};
    int mats0_Lrg[321] = {58, 59, 60, 61, 40, 42, 43, 44, 45, 46, 1, 2, 3, 7,
                          8, 9, 10, 29, 57, 47, 48, 0, 62, 15, 33, 34, 52, 53,
                          54, 55, 56, 18, 23, 41};
    for (int i = 0; i < 321 - 34; i++)
        mats0_Lrg[34 + i] = 68 + i;

    int mats1[] = {63, 64, 65, 66, 67};
    int mats2[] = {24, 41, 4, 5};
    int mats3[] = {24, 41, 4, 5};
    int mats4[] = {19, 20, 21, 22, 35, 36, 37, 38, 39, 25, 27, 28, 29,
                   30, 31, 32, 26, 49, 50, 51, 11, 12, 13, 14, 6, 16, 17};
    int mats5[] = {24, 41, 4, 5, 19, 20, 21, 22, 35, 36, 37, 38, 39, 25,
                   49, 50, 51, 11, 12, 13, 14};
    int mats10[] = {24, 41, 4, 5, 63, 64, 65, 66, 67};

    if (n_isotopes == 68)
        memcpy(mats, mats0_Sml, num_nucs[0] * sizeof(int));
    else
        memcpy(mats, mats0_Lrg, num_nucs[0] * sizeof(int));

    memcpy(mats + max_num_nucs * 1, mats1, num_nucs[1] * sizeof(int));
    memcpy(mats + max_num_nucs * 2, mats2, num_nucs[2] * sizeof(int));
    memcpy(mats + max_num_nucs * 3, mats3, num_nucs[3] * sizeof(int));
    memcpy(mats + max_num_nucs * 4, mats4, num_nucs[4] * sizeof(int));
    /* Materials 5-9 share the same composition. */
    for (int m = 5; m <= 9; m++)
        memcpy(mats + max_num_nucs * m, mats5, num_nucs[m] * sizeof(int));
    memcpy(mats + max_num_nucs * 10, mats10, num_nucs[10] * sizeof(int));
    memcpy(mats + max_num_nucs * 11, mats10, num_nucs[11] * sizeof(int));
}

static SimulationData grid_init(long n_isotopes, long n_gridpoints, int lookups,
                                int grid_type, int hash_bins, int cluster) {
    SimulationData SD;
    memset(&SD, 0, sizeof(SD));
    uint64_t seed = 42;

    /*
     * Every array the kernel touches must be allocated with hthread_malloc so
     * it lands in memory the acceleration cores can address. HT_MEM_RO marks
     * inputs the kernel never writes; only `verification` is written.
     */

    printf("Initializing nuclide grids...\n");
    SD.length_nuclide_grid = n_isotopes * n_gridpoints;
    SD.nuclide_grid = hthread_malloc(cluster, SD.length_nuclide_grid * sizeof(NuclideGridPoint), HT_MEM_RO);
    if (!SD.nuclide_grid) {
        fprintf(stderr, "hthread_malloc failed for nuclide_grid\n");
        exit(1);
    }
    SD.nbytes += SD.length_nuclide_grid * sizeof(NuclideGridPoint);

    for (long i = 0; i < SD.length_nuclide_grid; i++) {
        SD.nuclide_grid[i].energy = LCG_random_double(&seed);
        SD.nuclide_grid[i].total_xs = LCG_random_double(&seed);
        SD.nuclide_grid[i].elastic_xs = LCG_random_double(&seed);
        SD.nuclide_grid[i].absorbtion_xs = LCG_random_double(&seed);
        SD.nuclide_grid[i].fission_xs = LCG_random_double(&seed);
        SD.nuclide_grid[i].nu_fission_xs = LCG_random_double(&seed);
    }

    /* Each nuclide's grid must be in ascending energy order for binary search. */
    for (long i = 0; i < n_isotopes; i++)
        qsort(&SD.nuclide_grid[i * n_gridpoints], n_gridpoints, sizeof(NuclideGridPoint), NGP_compare);

    if (grid_type == UNIONIZED) {
        printf("Initializing unionized grid...\n");
        SD.length_unionized_energy_array = n_isotopes * n_gridpoints;
        SD.unionized_energy_array = hthread_malloc(cluster, SD.length_unionized_energy_array * sizeof(double), HT_MEM_RO);
        if (!SD.unionized_energy_array) {
            fprintf(stderr, "hthread_malloc failed for unionized_energy_array\n");
            exit(1);
        }
        SD.nbytes += SD.length_unionized_energy_array * sizeof(double);

        for (long i = 0; i < SD.length_unionized_energy_array; i++)
            SD.unionized_energy_array[i] = SD.nuclide_grid[i].energy;
        qsort(SD.unionized_energy_array, SD.length_unionized_energy_array, sizeof(double), double_compare);

        SD.length_index_grid = SD.length_unionized_energy_array * n_isotopes;
        SD.index_grid = hthread_malloc(cluster, SD.length_index_grid * sizeof(int), HT_MEM_RO);
        if (!SD.index_grid) {
            fprintf(stderr, "hthread_malloc failed for index_grid (%ld entries)\n", SD.length_index_grid);
            exit(1);
        }
        SD.nbytes += SD.length_index_grid * sizeof(int);

        int *idx_low = calloc(n_isotopes, sizeof(int));
        double *energy_high = malloc(n_isotopes * sizeof(double));
        for (long i = 0; i < n_isotopes; i++)
            energy_high[i] = SD.nuclide_grid[i * n_gridpoints + 1].energy;

        for (long e = 0; e < SD.length_unionized_energy_array; e++) {
            double unionized_energy = SD.unionized_energy_array[e];
            for (long i = 0; i < n_isotopes; i++) {
                if (unionized_energy < energy_high[i])
                    SD.index_grid[e * n_isotopes + i] = idx_low[i];
                else if (idx_low[i] == n_gridpoints - 2)
                    SD.index_grid[e * n_isotopes + i] = idx_low[i];
                else {
                    idx_low[i]++;
                    SD.index_grid[e * n_isotopes + i] = idx_low[i];
                    energy_high[i] = SD.nuclide_grid[i * n_gridpoints + idx_low[i] + 1].energy;
                }
            }
        }
        free(idx_low);
        free(energy_high);
    } else if (grid_type == HASH) {
        printf("Initializing hash grid...\n");
        SD.length_index_grid = (long)hash_bins * n_isotopes;
        SD.index_grid = hthread_malloc(cluster, SD.length_index_grid * sizeof(int), HT_MEM_RO);
        if (!SD.index_grid) {
            fprintf(stderr, "hthread_malloc failed for index_grid\n");
            exit(1);
        }
        SD.nbytes += SD.length_index_grid * sizeof(int);

        double du = 1.0 / hash_bins;
        for (long e = 0; e < hash_bins; e++) {
            double energy = du * e;
            for (long i = 0; i < n_isotopes; i++) {
                /* Lower bound of this bin within nuclide i's grid. */
                long lower = 0, upper = n_gridpoints - 1;
                while (upper - lower > 1) {
                    long mid = lower + (upper - lower) / 2;
                    if (SD.nuclide_grid[i * n_gridpoints + mid].energy > energy)
                        upper = mid;
                    else
                        lower = mid;
                }
                SD.index_grid[e * n_isotopes + i] = (int)lower;
            }
        }
    }

    /* Material tables */
    printf("Initializing material data...\n");
    int num_nucs_host[N_MATS];
    load_num_nucs(n_isotopes, num_nucs_host);

    SD.max_num_nucs = 0;
    for (int m = 0; m < N_MATS; m++)
        if (num_nucs_host[m] > SD.max_num_nucs)
            SD.max_num_nucs = num_nucs_host[m];

    SD.num_nucs = hthread_malloc(cluster, N_MATS * sizeof(int), HT_MEM_RO);
    SD.mats = hthread_malloc(cluster, N_MATS * SD.max_num_nucs * sizeof(int), HT_MEM_RO);
    SD.concs = hthread_malloc(cluster, N_MATS * SD.max_num_nucs * sizeof(double), HT_MEM_RO);
    if (!SD.num_nucs || !SD.mats || !SD.concs) {
        fprintf(stderr, "hthread_malloc failed for material tables\n");
        exit(1);
    }
    SD.nbytes += N_MATS * sizeof(int) + N_MATS * SD.max_num_nucs * (sizeof(int) + sizeof(double));

    memcpy(SD.num_nucs, num_nucs_host, N_MATS * sizeof(int));
    memset(SD.mats, 0, N_MATS * SD.max_num_nucs * sizeof(int));
    load_mats(num_nucs_host, n_isotopes, SD.max_num_nucs, SD.mats);

    uint64_t conc_seed = (uint64_t)STARTING_SEED * STARTING_SEED;
    for (int i = 0; i < N_MATS; i++)
        for (int j = 0; j < num_nucs_host[i]; j++)
            SD.concs[i * SD.max_num_nucs + j] = LCG_random_double(&conc_seed);

    /* Per-lookup verification output, the only array the kernel writes. */
    SD.verification = hthread_malloc(cluster, (size_t)lookups * sizeof(int), HT_MEM_RW);
    if (!SD.verification) {
        fprintf(stderr, "hthread_malloc failed for verification\n");
        exit(1);
    }
    SD.nbytes += (size_t)lookups * sizeof(int);
    memset(SD.verification, 0, (size_t)lookups * sizeof(int));

    printf("Allocated %.2f MB of DSP-visible data\n", SD.nbytes / 1048576.0);
    return SD;
}

/* --- CPU reference, mirroring the device kernel exactly --- */

static long grid_search_cpu(long n, double quarry, double *A) {
    long lower = 0, upper = n - 1;
    while (upper - lower > 1) {
        long mid = lower + (upper - lower) / 2;
        if (A[mid] > quarry) upper = mid;
        else lower = mid;
    }
    return lower;
}

static long grid_search_nuclide_cpu(long n, double quarry, NuclideGridPoint *A, long low, long high) {
    long lower = low, upper = high;
    while (upper - lower > 1) {
        long mid = lower + (upper - lower) / 2;
        if (A[mid].energy > quarry) upper = mid;
        else lower = mid;
    }
    return lower;
}

static void calculate_micro_xs_cpu(double p_energy, int nuc, long n_isotopes, long n_gridpoints,
                                   double *egrid, int *index_data, NuclideGridPoint *nuclide_grids,
                                   long idx, double *xs_vector, int grid_type, int hash_bins) {
    NuclideGridPoint *low, *high;

    if (grid_type == NUCLIDE) {
        idx = grid_search_nuclide_cpu(n_gridpoints, p_energy,
                                      &nuclide_grids[nuc * n_gridpoints], 0, n_gridpoints - 1);
        low = &nuclide_grids[nuc * n_gridpoints + (idx == n_gridpoints - 1 ? idx - 1 : idx)];
    } else if (grid_type == UNIONIZED) {
        int gp = index_data[idx * n_isotopes + nuc];
        low = &nuclide_grids[nuc * n_gridpoints + (gp == n_gridpoints - 1 ? gp - 1 : gp)];
    } else {
        int u_low = index_data[idx * n_isotopes + nuc];
        int u_high = (idx == hash_bins - 1) ? (int)n_gridpoints - 1
                                            : index_data[(idx + 1) * n_isotopes + nuc] + 1;
        double e_low = nuclide_grids[nuc * n_gridpoints + u_low].energy;
        double e_high = nuclide_grids[nuc * n_gridpoints + u_high].energy;
        int lower;
        if (p_energy <= e_low) lower = 0;
        else if (p_energy >= e_high) lower = (int)n_gridpoints - 1;
        else lower = (int)grid_search_nuclide_cpu(n_gridpoints, p_energy,
                                                 &nuclide_grids[nuc * n_gridpoints], u_low, u_high);
        low = &nuclide_grids[nuc * n_gridpoints + (lower == n_gridpoints - 1 ? lower - 1 : lower)];
    }

    high = low + 1;
    double f = (high->energy - p_energy) / (high->energy - low->energy);
    xs_vector[0] = high->total_xs - f * (high->total_xs - low->total_xs);
    xs_vector[1] = high->elastic_xs - f * (high->elastic_xs - low->elastic_xs);
    xs_vector[2] = high->absorbtion_xs - f * (high->absorbtion_xs - low->absorbtion_xs);
    xs_vector[3] = high->fission_xs - f * (high->fission_xs - low->fission_xs);
    xs_vector[4] = high->nu_fission_xs - f * (high->nu_fission_xs - low->nu_fission_xs);
}

static void calculate_macro_xs_cpu(double p_energy, int mat, long n_isotopes, long n_gridpoints,
                                   int *num_nucs, double *concs, double *egrid, int *index_data,
                                   NuclideGridPoint *nuclide_grids, int *mats,
                                   double *macro_xs_vector, int grid_type, int hash_bins,
                                   int max_num_nucs) {
    long idx = -1;
    for (int k = 0; k < N_XS_CHANNELS; k++)
        macro_xs_vector[k] = 0;

    if (grid_type == UNIONIZED)
        idx = grid_search_cpu(n_isotopes * n_gridpoints, p_energy, egrid);
    else if (grid_type == HASH)
        idx = (long)(p_energy / (1.0 / hash_bins));

    for (int j = 0; j < num_nucs[mat]; j++) {
        double xs_vector[N_XS_CHANNELS];
        int p_nuc = mats[mat * max_num_nucs + j];
        double conc = concs[mat * max_num_nucs + j];
        calculate_micro_xs_cpu(p_energy, p_nuc, n_isotopes, n_gridpoints, egrid, index_data,
                               nuclide_grids, idx, xs_vector, grid_type, hash_bins);
        for (int k = 0; k < N_XS_CHANNELS; k++)
            macro_xs_vector[k] += xs_vector[k] * conc;
    }
}

static void run_cpu_reference(SimulationData SD, long n_isotopes, long n_gridpoints,
                              int lookups, int grid_type, int hash_bins, int *out) {
    for (int i = 0; i < lookups; i++) {
        uint64_t seed = fast_forward_LCG(STARTING_SEED, 2 * (uint64_t)i);
        double p_energy = LCG_random_double(&seed);
        int mat = pick_mat(&seed);

        double macro_xs_vector[N_XS_CHANNELS] = {0};
        calculate_macro_xs_cpu(p_energy, mat, n_isotopes, n_gridpoints, SD.num_nucs, SD.concs,
                               SD.unionized_energy_array, SD.index_grid, SD.nuclide_grid,
                               SD.mats, macro_xs_vector, grid_type, hash_bins, SD.max_num_nucs);

        double max = -1.0;
        int max_idx = 0;
        for (int k = 0; k < N_XS_CHANNELS; k++) {
            if (macro_xs_vector[k] > max) {
                max = macro_xs_vector[k];
                max_idx = k;
            }
        }
        out[i] = max_idx + 1;
    }
}

int main(int argc, char **argv) {
    Inputs in = read_CLI(argc, argv);
    print_inputs(in);

    long n_isotopes = in.n_isotopes;
    long n_gridpoints = in.n_gridpoints;
    int lookups = in.lookups;
    int grid_type = in.grid_type;
    int hash_bins = in.hash_bins;
    int clusterId = in.cluster_id;
    int nthreads = in.nthreads;

    int retc = hthread_dev_open(clusterId);
    if (retc != 0) {
        fprintf(stderr, "hthread_dev_open failed: %d\n", retc);
        return 1;
    }
    retc = hthread_dat_load(clusterId, DEV_PROGRAM);
    if (retc != 0) {
        fprintf(stderr, "hthread_dat_load(%s) failed: %d\n", DEV_PROGRAM, retc);
        hthread_dev_close(clusterId);
        return 1;
    }

    SimulationData SD = grid_init(n_isotopes, n_gridpoints, lookups, grid_type, hash_bins, clusterId);

    /*
     * Kernel arguments: 6 scalars then 7 pointers. hthread_group_exec is told
     * how many of each, so ordering here must match the kernel signature.
     */
    uint64_t args[13];
    args[0] = (uint64_t)n_isotopes;
    args[1] = (uint64_t)n_gridpoints;
    args[2] = (uint64_t)lookups;
    args[3] = (uint64_t)grid_type;
    args[4] = (uint64_t)hash_bins;
    args[5] = (uint64_t)SD.max_num_nucs;
    args[6] = (uint64_t)SD.num_nucs;
    args[7] = (uint64_t)SD.concs;
    args[8] = (uint64_t)SD.unionized_energy_array;
    args[9] = (uint64_t)SD.index_grid;
    args[10] = (uint64_t)SD.nuclide_grid;
    args[11] = (uint64_t)SD.mats;
    args[12] = (uint64_t)SD.verification;

    int groupId = hthread_group_create(clusterId, nthreads);
    if (groupId < 0) {
        fprintf(stderr, "hthread_group_create failed: %d\n", groupId);
        return 1;
    }

    printf("Running lookup kernel on DSP...\n");
    double t_dsp_start = get_time();
    int rect = hthread_group_exec(groupId, KERNEL_NAME, 6, 7, args);
    if (rect != 0) {
        fprintf(stderr, "hthread_group_exec(%s) failed: %d\n", KERNEL_NAME, rect);
        hthread_group_destroy(groupId);
        return 1;
    }
    hthread_group_wait(groupId);
    double t_dsp_end = get_time();
    hthread_group_destroy(groupId);

    /* Correctness: recompute on the GP CPU and compare element by element. */
    printf("Running CPU reference for verification...\n");
    int *cpu_verification = malloc((size_t)lookups * sizeof(int));
    double t_cpu_start = get_time();
    run_cpu_reference(SD, n_isotopes, n_gridpoints, lookups, grid_type, hash_bins, cpu_verification);
    double t_cpu_end = get_time();

    long mismatches = 0;
    for (int i = 0; i < lookups; i++)
        if (cpu_verification[i] != SD.verification[i])
            mismatches++;

    /*
     * Two independent checks:
     *
     *  - Per-lookup DSP-vs-CPU comparison. The compared value is an integer
     *    channel index, so a mismatch is a real disagreement rather than a
     *    rounding artefact, and it localizes which lookups went wrong. Note
     *    the index still derives from floating-point interpolation, so a
     *    near-tie between channels could in principle flip under different
     *    rounding; -ffp-contract=off in the Makefile keeps both sides from
     *    diverging that way.
     *
     *  - The upstream checksum (sum of channel indices, mod 999983), which is
     *    what openmp-threading/Main.c:109 reports. Printing it lets this
     *    backend be cross-checked directly against the other backends and
     *    against published XSBench numbers.
     */
    unsigned long long dsp_hash = 0, cpu_hash = 0;
    for (int i = 0; i < lookups; i++) {
        dsp_hash += (unsigned long long)SD.verification[i];
        cpu_hash += (unsigned long long)cpu_verification[i];
    }
    dsp_hash %= 999983;
    cpu_hash %= 999983;

    double dsp_time = t_dsp_end - t_dsp_start;
    double cpu_time = t_cpu_end - t_cpu_start;

    printf("-----------------------------------------------------------------\n");
    printf("Verification:    %s (%ld / %d lookups mismatched)\n",
           mismatches == 0 ? "PASS" : "FAIL", mismatches, lookups);
    printf("DSP checksum:    %llu\n", dsp_hash);
    printf("CPU checksum:    %llu%s\n", cpu_hash,
           dsp_hash == cpu_hash ? "" : "  <-- differs from DSP");
    printf("CPU time:        %.4f s\n", cpu_time);
    printf("DSP time:        %.4f s\n", dsp_time);
    if (dsp_time > 0.0) {
        printf("Speedup:         %.2fx\n", cpu_time / dsp_time);
        printf("DSP lookups/s:   %.0f\n", lookups / dsp_time);
    }
    printf("=================================================================\n");

    free(cpu_verification);
    hthread_free(SD.nuclide_grid);
    if (SD.unionized_energy_array) hthread_free(SD.unionized_energy_array);
    if (SD.index_grid) hthread_free(SD.index_grid);
    hthread_free(SD.num_nucs);
    hthread_free(SD.mats);
    hthread_free(SD.concs);
    hthread_free(SD.verification);

    hthread_dat_unload(clusterId);
    hthread_dev_close(clusterId);

    return mismatches == 0 ? 0 : 1;
}

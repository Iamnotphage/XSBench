/*
 * MT-3000 device-side cross-section lookup kernel.
 *
 * This is a direct transliteration of the upstream baseline lookup
 * (openmp-threading/Simulation.c: calculate_macro_xs / calculate_micro_xs /
 * grid_search / grid_search_nuclide), restructured only where the hthreads
 * execution model requires it:
 *
 *   - one hthreads device thread per acceleration array, each taking a
 *     contiguous slice of the lookup range (get_thread_id / get_group_size),
 *   - all data referenced straight from DDR through host-supplied pointers.
 *
 * No DMA staging, no AM/SM residency, no vectorization: this is the
 * unoptimized baseline that memory-access optimization work starts from.
 */

#include "XSbench_header.h"
#include "hthread_device.h"
#include <compiler/m3000.h>

/* --- RNG, byte-identical to upstream Simulation.c --- */

static double LCG_random_double(uint64_t *seed) {
    const uint64_t m = 9223372036854775808ULL; /* 2^63 */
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

/* Volume-fraction weighted material sampling (upstream pick_mat) */
static int pick_mat(uint64_t *seed) {
    double dist[N_MATS];
    dist[0] = 0.140;  /* fuel */
    dist[1] = 0.052;  /* cladding */
    dist[2] = 0.275;  /* cold, borated water */
    dist[3] = 0.134;  /* hot, borated water */
    dist[4] = 0.154;  /* RPV */
    dist[5] = 0.064;  /* lower, radial reflector */
    dist[6] = 0.066;  /* upper reflector / top plate */
    dist[7] = 0.055;  /* bottom plate */
    dist[8] = 0.008;  /* bottom nozzle */
    dist[9] = 0.015;  /* top nozzle */
    dist[10] = 0.025; /* top of fuel assemblies */
    dist[11] = 0.013; /* bottom of fuel assemblies */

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

/* --- Binary searches, unchanged from upstream --- */

static long grid_search(long n, double quarry, double *A) {
    long lowerLimit = 0;
    long upperLimit = n - 1;
    long examinationPoint;
    long length = upperLimit - lowerLimit;

    while (length > 1) {
        examinationPoint = lowerLimit + (length / 2);
        if (A[examinationPoint] > quarry)
            upperLimit = examinationPoint;
        else
            lowerLimit = examinationPoint;
        length = upperLimit - lowerLimit;
    }

    return lowerLimit;
}

static long grid_search_nuclide(long n, double quarry, NuclideGridPoint *A, long low, long high) {
    long lowerLimit = low;
    long upperLimit = high;
    long examinationPoint;
    long length = upperLimit - lowerLimit;

    while (length > 1) {
        examinationPoint = lowerLimit + (length / 2);
        if (A[examinationPoint].energy > quarry)
            upperLimit = examinationPoint;
        else
            lowerLimit = examinationPoint;
        length = upperLimit - lowerLimit;
    }

    return lowerLimit;
}

/* --- Microscopic cross section for one nuclide --- */

static void calculate_micro_xs(double p_energy, int nuc, long n_isotopes, long n_gridpoints,
                               double *egrid, int *index_data, NuclideGridPoint *nuclide_grids,
                               long idx, double *xs_vector, int grid_type, int hash_bins) {
    double f;
    NuclideGridPoint *low, *high;

    if (grid_type == NUCLIDE) {
        /* No index available: search this nuclide's own grid. */
        idx = grid_search_nuclide(n_gridpoints, p_energy,
                                  &nuclide_grids[nuc * n_gridpoints], 0, n_gridpoints - 1);
        if (idx == n_gridpoints - 1)
            low = &nuclide_grids[nuc * n_gridpoints + idx - 1];
        else
            low = &nuclide_grids[nuc * n_gridpoints + idx];
    } else if (grid_type == UNIONIZED) {
        /* Index already resolved by the unionized-grid search. */
        if (index_data[idx * n_isotopes + nuc] == n_gridpoints - 1)
            low = &nuclide_grids[nuc * n_gridpoints + index_data[idx * n_isotopes + nuc] - 1];
        else
            low = &nuclide_grids[nuc * n_gridpoints + index_data[idx * n_isotopes + nuc]];
    } else {
        /* Hash grid: index_data brackets the search range. */
        int u_low = index_data[idx * n_isotopes + nuc];

        int u_high;
        if (idx == hash_bins - 1)
            u_high = n_gridpoints - 1;
        else
            u_high = index_data[(idx + 1) * n_isotopes + nuc] + 1;

        double e_low = nuclide_grids[nuc * n_gridpoints + u_low].energy;
        double e_high = nuclide_grids[nuc * n_gridpoints + u_high].energy;

        int lower;
        if (p_energy <= e_low)
            lower = 0;
        else if (p_energy >= e_high)
            lower = n_gridpoints - 1;
        else
            lower = grid_search_nuclide(n_gridpoints, p_energy,
                                        &nuclide_grids[nuc * n_gridpoints], u_low, u_high);

        if (lower == n_gridpoints - 1)
            low = &nuclide_grids[nuc * n_gridpoints + lower - 1];
        else
            low = &nuclide_grids[nuc * n_gridpoints + lower];
    }

    high = low + 1;

    /* Linear interpolation between the two bracketing grid points. */
    f = (high->energy - p_energy) / (high->energy - low->energy);

    xs_vector[0] = high->total_xs - f * (high->total_xs - low->total_xs);
    xs_vector[1] = high->elastic_xs - f * (high->elastic_xs - low->elastic_xs);
    xs_vector[2] = high->absorbtion_xs - f * (high->absorbtion_xs - low->absorbtion_xs);
    xs_vector[3] = high->fission_xs - f * (high->fission_xs - low->fission_xs);
    xs_vector[4] = high->nu_fission_xs - f * (high->nu_fission_xs - low->nu_fission_xs);
}

/* --- Macroscopic cross section for one material --- */

static void calculate_macro_xs(double p_energy, int mat, long n_isotopes, long n_gridpoints,
                               int *num_nucs, double *concs, double *egrid, int *index_data,
                               NuclideGridPoint *nuclide_grids, int *mats,
                               double *macro_xs_vector, int grid_type, int hash_bins,
                               int max_num_nucs) {
    int p_nuc;
    long idx = -1;
    double conc;

    for (int k = 0; k < N_XS_CHANNELS; k++)
        macro_xs_vector[k] = 0;

    /* One search per macroscopic lookup for UEG; hash needs only arithmetic. */
    if (grid_type == UNIONIZED)
        idx = grid_search(n_isotopes * n_gridpoints, p_energy, egrid);
    else if (grid_type == HASH) {
        double du = 1.0 / hash_bins;
        idx = p_energy / du;
    }

    /* Accumulate each constituent nuclide's contribution, weighted by concentration. */
    for (int j = 0; j < num_nucs[mat]; j++) {
        double xs_vector[N_XS_CHANNELS];
        p_nuc = mats[mat * max_num_nucs + j];
        conc = concs[mat * max_num_nucs + j];
        calculate_micro_xs(p_energy, p_nuc, n_isotopes, n_gridpoints, egrid, index_data,
                           nuclide_grids, idx, xs_vector, grid_type, hash_bins);
        for (int k = 0; k < N_XS_CHANNELS; k++)
            macro_xs_vector[k] += xs_vector[k] * conc;
    }
}

/*
 * Event-based lookup kernel.
 *
 * Each device thread processes a contiguous slice of [0, lookups). Per lookup
 * it derives its own energy and material from the LCG (seeded by lookup index,
 * so results are independent of thread count), performs the macroscopic
 * lookup, and writes the index of the largest channel to verification[i].
 * Reducing that array is left to the host, matching how the CUDA backend
 * defers its reduction.
 */
__global__ void xs_lookup_kernel(long n_isotopes, long n_gridpoints, int lookups,
                                 int grid_type, int hash_bins, int max_num_nucs,
                                 int *num_nucs, double *concs, double *egrid,
                                 int *index_data, NuclideGridPoint *nuclide_grids,
                                 int *mats, int *verification) {
    int thread_id = get_thread_id();
    int group_size = get_group_size();

    int per_thread = lookups / group_size;
    int remainder = lookups % group_size;

    int start = thread_id * per_thread + (thread_id < remainder ? thread_id : remainder);
    int end = start + per_thread + (thread_id < remainder ? 1 : 0);

    for (int i = start; i < end; i++) {
        /* Two samples per lookup, so forward the stream by 2*i. */
        uint64_t seed = fast_forward_LCG(STARTING_SEED, 2 * (uint64_t)i);

        double p_energy = LCG_random_double(&seed);
        int mat = pick_mat(&seed);

        double macro_xs_vector[N_XS_CHANNELS] = {0};

        calculate_macro_xs(p_energy, mat, n_isotopes, n_gridpoints, num_nucs, concs,
                           egrid, index_data, nuclide_grids, mats, macro_xs_vector,
                           grid_type, hash_bins, max_num_nucs);

        /* Interrogate the result so the compiler cannot elide the work. */
        double max = -1.0;
        int max_idx = 0;
        for (int k = 0; k < N_XS_CHANNELS; k++) {
            if (macro_xs_vector[k] > max) {
                max = macro_xs_vector[k];
                max_idx = k;
            }
        }
        verification[i] = max_idx + 1;
    }
}

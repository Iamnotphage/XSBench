/*
 * Command line handling for the MT-3000 backend.
 *
 * Flags, defaults and validation mirror upstream openmp-threading/io.c so that
 * a given command line means the same thing on both backends and results can be
 * compared directly. Flags that only make sense for other backends (-b binary
 * mode, -k kernel id, -m history) are not accepted rather than silently ignored.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <strings.h>

#include "XSbench_header.h"

void print_CLI_error(void) {
    printf("Usage: ./xsbench <options>\n");
    printf("Options include:\n");
    printf("  -t <threads>      Number of hthreads device threads (default %d)\n", DEFAULT_NTHREADS);
    printf("  -c <cluster>      Acceleration cluster id, 0-3 (default 0)\n");
    printf("  -s <size>         Size of H-M benchmark to run (small, large, XL, XXL)\n");
    printf("  -g <gridpoints>   Number of gridpoints per nuclide (overrides -s default)\n");
    printf("  -G <grid type>    Grid search type (unionized, nuclide, hash). Defaults to unionized.\n");
    printf("  -l <lookups>      Total number of cross-section lookups\n");
    printf("  -h <hash bins>    Number of hash bins (only relevant with \"-G hash\")\n");
    printf("Default is equivalent to: -s large -l 17000000 -G unionized\n");
    printf("\n");
    printf("Note: this backend implements the event-based simulation method only.\n");
    exit(4);
}

Inputs read_CLI(int argc, char *argv[]) {
    Inputs input;

    /* Defaults follow upstream: H-M large, unionized grid. */
    input.n_isotopes = 355;
    input.n_gridpoints = 11303;
    input.particles = 500000;
    input.lookups = 34 * 500000; /* upstream default work: 34 lookups x 500k particles */
    input.grid_type = UNIONIZED;
    input.hash_bins = 10000;
    input.simulation_method = EVENT_BASED;
    input.HM = "large";
    input.nthreads = DEFAULT_NTHREADS;
    input.cluster_id = 0;

    int user_g = 0;

    for (int i = 1; i < argc; i++) {
        char *arg = argv[i];

        if (strcmp(arg, "-t") == 0) {
            if (++i < argc) input.nthreads = atoi(argv[i]);
            else print_CLI_error();
        } else if (strcmp(arg, "-c") == 0) {
            if (++i < argc) input.cluster_id = atoi(argv[i]);
            else print_CLI_error();
        } else if (strcmp(arg, "-g") == 0) {
            if (++i < argc) {
                user_g = 1;
                input.n_gridpoints = atol(argv[i]);
            } else print_CLI_error();
        } else if (strcmp(arg, "-l") == 0) {
            if (++i < argc) input.lookups = atoi(argv[i]);
            else print_CLI_error();
        } else if (strcmp(arg, "-h") == 0) {
            if (++i < argc) input.hash_bins = atoi(argv[i]);
            else print_CLI_error();
        } else if (strcmp(arg, "-s") == 0) {
            if (++i < argc) input.HM = argv[i];
            else print_CLI_error();
        } else if (strcmp(arg, "-G") == 0) {
            if (++i < argc) {
                if (strcasecmp(argv[i], "unionized") == 0) input.grid_type = UNIONIZED;
                else if (strcasecmp(argv[i], "nuclide") == 0) input.grid_type = NUCLIDE;
                else if (strcasecmp(argv[i], "hash") == 0) input.grid_type = HASH;
                else print_CLI_error();
            } else print_CLI_error();
        } else if (strcmp(arg, "-m") == 0) {
            /* Only event-based is implemented; reject rather than mislead. */
            if (++i < argc && strcasecmp(argv[i], "event") == 0) continue;
            printf("Error: this backend implements the event-based method only (-m event).\n\n");
            print_CLI_error();
        } else {
            printf("Error: unrecognized option \"%s\".\n\n", arg);
            print_CLI_error();
        }
    }

    /* Validate */
    if (input.nthreads < 1) print_CLI_error();
    if (input.cluster_id < 0 || input.cluster_id > 3) {
        printf("Error: cluster id must be in 0-3 (MT-3000 has four acceleration clusters).\n\n");
        print_CLI_error();
    }
    if (input.n_gridpoints < 1) print_CLI_error();
    if (input.lookups < 1) print_CLI_error();
    if (input.hash_bins < 1) print_CLI_error();

    if (strcasecmp(input.HM, "small") != 0 && strcasecmp(input.HM, "large") != 0 &&
        strcasecmp(input.HM, "XL") != 0 && strcasecmp(input.HM, "XXL") != 0)
        print_CLI_error();

    /* Size-specific parameters, matching upstream io.c. */
    if (strcasecmp(input.HM, "small") == 0)
        input.n_isotopes = 68;
    else if (strcasecmp(input.HM, "XL") == 0 && user_g == 0)
        input.n_gridpoints = 238847; /* sized to make 120 GB of XS data */
    else if (strcasecmp(input.HM, "XXL") == 0 && user_g == 0)
        input.n_gridpoints = 238847 * 2.1; /* sized to make 252 GB of XS data */

    return input;
}

void print_inputs(Inputs in) {
    size_t ngp_bytes = (size_t)in.n_isotopes * in.n_gridpoints * sizeof(NuclideGridPoint);

    printf("=================================================================\n");
    printf("XSBench - MT-3000 Backend\n");
    printf("=================================================================\n");
    printf("Simulation method:     Event Based\n");
    printf("Materials:             %d\n", N_MATS);
    printf("H-M size:              %s\n", in.HM);
    printf("Isotopes:              %ld\n", in.n_isotopes);
    printf("Gridpoints/isotope:    %ld\n", in.n_gridpoints);
    printf("Total XS lookups:      %d\n", in.lookups);
    printf("Grid search type:      %s\n", in.grid_type == UNIONIZED ? "Unionized"
                                        : in.grid_type == NUCLIDE ? "Nuclide" : "Hash");
    if (in.grid_type == HASH)
        printf("Hash bins:             %d\n", in.hash_bins);
    printf("Cluster id:            %d\n", in.cluster_id);
    printf("Device threads:        %d\n", in.nthreads);
    printf("Nuclide grid size:     %.2f MB\n", ngp_bytes / 1048576.0);
    printf("-----------------------------------------------------------------\n");
}

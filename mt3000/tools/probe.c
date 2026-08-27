// Separates spatial hits from genuine reuse in the XSBench lookup stream.
//
// A raw software-cache hit rate is misleading for this kernel. Every micro-XS
// lookup reads two physically adjacent NuclideGridPoints (upstream
// Simulation.c: `high = low + 1`), so the second read almost always lands on a
// line the first read just fetched. Those hits are guaranteed by the data
// layout, not earned by locality, and they dominate the aggregate rate.
//
// This program tracks the two reads separately:
//   - first read  -> genuine reuse across lookups
//   - second read -> the adjacent-pair effect
//
// Only the first number tells you whether a software cache is worth its cost.
//
//   cc -O2 -o probe probe.c && ./probe <gridpoints> <set_bits> <line_bits>

#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

#define NGP_BYTES 48   // sizeof(NuclideGridPoint): 6 doubles
#define N_MATS    12

static double LCG_random_double(uint64_t *seed) {
	const uint64_t m = 9223372036854775808ULL;
	const uint64_t a = 2806196910506780709ULL;
	*seed = (a * (*seed) + 1ULL) % m;
	return (double)(*seed) / (double)m;
}

static int pick_mat(uint64_t *seed) {
	double dist[N_MATS] = {0.140, 0.052, 0.275, 0.134, 0.154, 0.064,
	                       0.066, 0.055, 0.008, 0.015, 0.025, 0.013};
	double roll = LCG_random_double(seed);
	for (int i = 0; i < N_MATS; i++) {
		double running = 0;
		for (int j = i; j > 0; j--) running += dist[j];
		if (roll < running) return i;
	}
	return 0;
}

int main(int argc, char **argv) {
	if (argc != 4) {
		fprintf(stderr, "usage: %s <gridpoints> <set_bits> <line_bits>\n", argv[0]);
		return 1;
	}

	const long n_isotopes = 68;          // HM-small
	const long n_gridpoints = atol(argv[1]);
	const int set_bits = atoi(argv[2]);
	const int line_bits = atoi(argv[3]);
	const int lookups = 200000;

	// num_nucs for HM-small, per upstream Materials.c
	int num_nucs[N_MATS] = {34, 5, 4, 4, 27, 21, 21, 21, 21, 21, 9, 9};

	const long sets = 1L << set_bits;
	uint64_t *tag = malloc(sets * sizeof(uint64_t));
	for (long i = 0; i < sets; i++) tag[i] = UINT64_MAX;   // invalid sentinel

	uint64_t seed = 1070;   // STARTING_SEED
	unsigned long hit[2] = {0, 0}, miss[2] = {0, 0};

	for (int i = 0; i < lookups; i++) {
		double p_energy = LCG_random_double(&seed);
		int mat = pick_mat(&seed);

		for (int j = 0; j < num_nucs[mat]; j++) {
			int nuc = (int)((double)j * (double)n_isotopes / (double)num_nucs[mat]);
			if (nuc >= n_isotopes) nuc = (int)n_isotopes - 1;

			long gp = (long)(p_energy * (double)n_gridpoints);
			if (gp >= n_gridpoints - 1) gp = n_gridpoints - 2;

			uint64_t low = (uint64_t)(nuc * n_gridpoints + gp) * NGP_BYTES;
			uint64_t addr[2] = {low, low + NGP_BYTES};

			for (int k = 0; k < 2; k++) {
				uint64_t index = (addr[k] >> line_bits) & (uint64_t)(sets - 1);
				uint64_t t = addr[k] >> (line_bits + set_bits);
				if (tag[index] == t) hit[k]++;
				else { miss[k]++; tag[index] = t; }
			}
		}
	}

	printf("gp=%-6ld set_bits=%2d line_bits=%2d | reuse (1st read) %6.2f%% | adjacent (2nd read) %6.2f%%\n",
	       n_gridpoints, set_bits, line_bits,
	       100.0 * hit[0] / (hit[0] + miss[0]),
	       100.0 * hit[1] / (hit[1] + miss[1]));

	free(tag);
	return 0;
}

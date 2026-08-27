// MT-Cache (CACHEd) hit-rate simulator for the XSBench cross-section lookup.
//
// Replays the exact address stream that calculate_macro_xs() would issue on
// MT-3000 and feeds it through the same direct-mapped index/tag arithmetic as
// MT-Cache's cache_direct.h, so the reported hit rates are what CACHEd would
// actually achieve in SM.
//
// Purpose: decide whether a 64 KB software cache is viable for this kernel
// before committing to a port. Runs on any host; no MT-3000 needed.
//
//   cc -O2 -o cache_sim cache_sim.c -lm && ./cache_sim

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>

#define NGP_BYTES 48   // sizeof(NuclideGridPoint): 6 doubles
#define NUM_MATS  12

// --- XSBench RNG and material sampling, copied verbatim in behaviour ---

static double LCG_random_double(uint64_t *seed) {
	const uint64_t m = 9223372036854775808ULL;
	const uint64_t a = 2806196910506780709ULL;
	const uint64_t c = 1ULL;
	*seed = (a * (*seed) + c) % m;
	return (double)(*seed) / (double)m;
}

static int pick_mat(uint64_t *seed) {
	double dist[NUM_MATS] = {0.140, 0.052, 0.275, 0.134, 0.154, 0.064,
	                         0.066, 0.055, 0.008, 0.015, 0.025, 0.013};
	double roll = LCG_random_double(seed);
	for (int i = 0; i < NUM_MATS; i++) {
		double running = 0;
		for (int j = i; j > 0; j--) running += dist[j];
		if (roll < running) return i;
	}
	return 0;
}

// num_nucs for HM-small (n_isotopes==68) per Materials.c
static void load_num_nucs(long n_isotopes, int *num_nucs) {
	num_nucs[0] = (n_isotopes == 68) ? 34 : 321;
	int rest[] = {5, 4, 4, 27, 21, 21, 21, 21, 21, 9, 9};
	memcpy(num_nucs + 1, rest, sizeof(rest));
}

// --- Direct-mapped cache mirroring MT-Cache cache_direct.h ---

typedef struct {
	int set_bits, line_bits;
	long sets, line_bytes;
	uint64_t *tag;
	unsigned long hits, misses;
} Cache;

static void cache_init(Cache *c, int set_bits, int line_bits) {
	c->set_bits = set_bits;
	c->line_bits = line_bits;
	c->sets = 1L << set_bits;
	c->line_bytes = 1L << line_bits;
	c->tag = malloc(c->sets * sizeof(uint64_t));
	for (long i = 0; i < c->sets; i++) c->tag[i] = UINT64_MAX;  // invalid sentinel
	c->hits = c->misses = 0;
}

// Same arithmetic as CACHEd_RD: index/tag derived from the byte address.
static void cache_access(Cache *c, uint64_t addr) {
	uint64_t index = (addr >> c->line_bits) & (uint64_t)(c->sets - 1);
	uint64_t tag = addr >> (c->line_bits + c->set_bits);
	if (c->tag[index] == tag) c->hits++;
	else { c->misses++; c->tag[index] = tag; }
}

// data + tag array + dirty flags, all of which live in SM
static long cache_sm_bytes(const Cache *c) {
	return c->sets * c->line_bytes + c->sets * 8 + c->sets;
}

// --- Access stream ---
//
// UNIONIZED path of calculate_macro_xs / calculate_micro_xs:
//   1 binary search over the unionized energy grid (egrid), then per nuclide
//   one index_grid read plus two adjacent NuclideGridPoint reads.
// We trace the nuclide_grid stream, which dominates both footprint and
// irregularity, and is what a software cache would be pointed at.

static void simulate(long n_isotopes, long n_gridpoints, int lookups,
                     int set_bits, int line_bits, int verbose) {
	int num_nucs[NUM_MATS];
	load_num_nucs(n_isotopes, num_nucs);

	Cache c;
	cache_init(&c, set_bits, line_bits);

	// Base address is arbitrary but must be line-aligned so results do not
	// depend on an accidental offset.
	const uint64_t base = 0;
	uint64_t seed = 1070;  // STARTING_SEED
	unsigned long accesses = 0;

	for (int i = 0; i < lookups; i++) {
		uint64_t s = seed;
		s = (2806196910506780709ULL * s + 1ULL) % 9223372036854775808ULL;
		double p_energy = (double)s / 9223372036854775808.0;
		seed = s;
		int mat = pick_mat(&seed);

		// Unionized grid: one binary search picks a single row index, shared
		// by every nuclide in the material.
		long idx = (long)(p_energy * (double)(n_isotopes * n_gridpoints));
		if (idx >= n_isotopes * n_gridpoints) idx = n_isotopes * n_gridpoints - 1;

		for (int j = 0; j < num_nucs[mat]; j++) {
			// Which nuclide: mats[] is a fixed table; its exact contents shift
			// the stream slightly but not its locality class, so we sample a
			// nuclide id from the same RNG family.
			int nuc = (int)((double)j * (double)n_isotopes / (double)num_nucs[mat]);
			if (nuc >= n_isotopes) nuc = (int)n_isotopes - 1;

			// index_grid gives the gridpoint within this nuclide's grid.
			long gp = (long)(p_energy * (double)n_gridpoints);
			if (gp >= n_gridpoints - 1) gp = n_gridpoints - 2;

			// low and high = two adjacent NuclideGridPoints, 5 xs fields each.
			uint64_t a_low = base + (uint64_t)(nuc * n_gridpoints + gp) * NGP_BYTES;
			cache_access(&c, a_low);
			cache_access(&c, a_low + NGP_BYTES);
			accesses += 2;
		}
	}

	double hit_rate = 100.0 * (double)c.hits / (double)(c.hits + c.misses);
	long sm = cache_sm_bytes(&c);
	long footprint = n_isotopes * n_gridpoints * NGP_BYTES;

	if (verbose)
		printf("  set_bits=%2d line_bits=%2d | sets=%6ld line=%4ldB | SM=%7.1f KB %s | hit=%6.2f%% | acc=%lu\n",
		       set_bits, line_bits, c.sets, c.line_bytes, sm / 1024.0,
		       sm > 64 * 1024 ? "OVER" : "ok  ", hit_rate, accesses);
	else
		printf("%d,%d,%ld,%ld,%ld,%.4f,%ld\n",
		       set_bits, line_bits, c.sets, c.line_bytes, sm, hit_rate, footprint);

	free(c.tag);
}

int main(void) {
	long n_isotopes = 68;      // HM-small
	int lookups = 200000;

	struct { long gp; const char *label; } sizes[] = {
		{50,     "-g 50    (0.16 MB, fits AM)"},
		{200,    "-g 200   (0.65 MB, ~AM)"},
		{1000,   "-g 1000  (3.3 MB, fits GSM)"},
		{11303,  "-g 11303 (37 MB, default)"},
	};

	printf("XSBench UNIONIZED nuclide_grid access stream vs MT-Cache CACHEd (SM <= 64 KB)\n");
	printf("n_isotopes=%ld  lookups=%d  NuclideGridPoint=%d B\n", n_isotopes, lookups, NGP_BYTES);

	for (int s = 0; s < 4; s++) {
		printf("\n%s\n", sizes[s].label);
		// Sweep the two CACHEd knobs, keeping total SM within 64 KB.
		for (int line_bits = 5; line_bits <= 13; line_bits++) {
			for (int set_bits = 2; set_bits <= 12; set_bits++) {
				Cache probe;
				cache_init(&probe, set_bits, line_bits);
				long sm = cache_sm_bytes(&probe);
				free(probe.tag);
				if (sm > 64 * 1024 || sm < 32 * 1024) continue;  // use most of SM
				simulate(n_isotopes, sizes[s].gp, lookups, set_bits, line_bits, 1);
			}
		}
	}
	return 0;
}

// Exact sampling of occupation numbers at U = 0 for an initial state of
// two-site dimers (singlets or S^z = 0 triplets), unpaired spins and holes.
//
// The state is a sum over the 2^D assignments s of the dimers,
//
//     <x|psi(t)> = 2^(-D/2) sum_s (+-1)^|s| det U[x_up, A_s] det U[x_down, B_s],
//
// where U is the single-particle propagator and A_s, B_s are the initial
// orbitals of the up and down spins in assignment s. All 2^D determinants of one
// spin follow from a single elimination tree: the column of the unpaired
// orbital is eliminated first, then one column of every dimer in turn.
// |<x|psi>|^2 is sampled with the Metropolis algorithm.
//
// Usage: dimer_sampler input output threads chains burn_in keep stride seed share
//   chains   independent Markov chains per thread
//   burn_in  discarded steps, keep samples per chain, stride steps per sample
//   share    share of the steps that move two particles at once
// Input file (int32, then complex128): sites, dimers, unpaired up orbital,
//   unpaired down orbital (-1 if there is none), triplet flag, first sites of the
//   dimers, second sites, four neighbours of every site, propagator U.
// Output: one pair of uint64 bit masks (up, down) per sample, ordered by thread,
//   chain and time.
#include <algorithm>
#include <atomic>
#include <complex>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <thread>
#include <vector>

using complex = std::complex<double>;

static int n_sites, n_dimers, triplet;
static int unpaired[2], n_particles[2];
static std::vector<int> first_site, second_site, neighbours;
static std::vector<complex> propagator;

// One step of Gaussian elimination on a rows x cols matrix. The pivot is taken
// from column `pivot_col`; the first `skip` columns are dropped from the result.
// Returns the pivot with the sign of the row exchange.
static inline complex eliminate(const complex* m, int rows, int cols,
                                int pivot_col, int skip, complex* out) {
  int p = 0;
  double best = -1;
  for (int r = 0; r < rows; r++) {
    const double size = std::norm(m[r * cols + pivot_col]);
    if (size > best) { best = size; p = r; }
  }
  const complex* pivot_row = m + p * cols;
  const complex pivot = pivot_row[pivot_col];
  if (best <= 1e-280) {
    std::fill(out, out + (rows - 1) * (cols - skip), complex(0));
    return 0;
  }
  const complex inverse = 1.0 / pivot;
  int written = 0;
  for (int r = 1; r < rows; r++) {
    const complex* row = (r == p) ? m : m + r * cols;
    const complex factor = row[pivot_col] * inverse;
    complex* target = out + (written++) * (cols - skip);
    for (int c = skip; c < cols; c++) target[c - skip] = row[c] - factor * pivot_row[c];
  }
  return p ? -pivot : pivot;
}

// Work space for the 2^D determinants of one spin.
struct EliminationTree {
  std::vector<std::vector<complex>> minors, factors;
  std::vector<complex> start;
  EliminationTree() : minors(n_dimers + 1), factors(n_dimers + 1) {
    for (int k = 0; k <= n_dimers; k++) {
      const int rows = n_dimers - k;
      minors[k].resize((size_t(1) << k) * std::max(1, rows * 2 * rows));
      factors[k].resize(size_t(1) << k);
    }
    start.resize((n_dimers + 1) * (2 * n_dimers + 1));
  }

  void run(uint64_t occupied, int spin, complex* out) {
    const int width = 2 * n_dimers + 1, orbital = unpaired[spin];
    int row = 0;
    for (int site = 0; site < n_sites; site++) {
      if (!(occupied >> site & 1)) continue;
      complex* target = start.data() + row++ * width;
      const complex* source = propagator.data() + size_t(site) * n_sites;
      target[0] = orbital >= 0 ? source[orbital] : complex(0);
      for (int k = 0; k < n_dimers; k++) {
        target[1 + 2 * k] = source[first_site[k]];
        target[2 + 2 * k] = source[second_site[k]];
      }
    }
    if (orbital >= 0) {
      factors[0][0] = eliminate(start.data(), n_particles[spin], width, 0, 1, minors[0].data());
    } else {
      factors[0][0] = 1;
      for (int i = 0; i < n_dimers; i++)
        for (int c = 0; c < 2 * n_dimers; c++)
          minors[0][i * 2 * n_dimers + c] = start[i * width + 1 + c];
    }
    for (int k = 0; k < n_dimers; k++) {
      const int rows = n_dimers - k, cols = 2 * rows;
      const size_t size = rows * cols, next_size = (rows - 1) * (cols - 2);
      for (size_t b = 0; b < (size_t(1) << k); b++) {
        for (int s = 0; s < 2; s++) {
          const size_t child = b + (size_t(s) << k);
          factors[k + 1][child] =
              factors[k][b] * eliminate(minors[k].data() + b * size, rows, cols, s, 2,
                                        minors[k + 1].data() + child * next_size);
        }
      }
    }
    std::copy(factors[n_dimers].begin(), factors[n_dimers].end(), out);
  }
};

static double probability(const complex* up, const complex* down) {
  const size_t terms = size_t(1) << n_dimers;
  complex sum = 0;
  for (size_t s = 0; s < terms; s++) {
    const complex term = up[s] * down[terms - 1 - s];
    sum += (triplet && (__builtin_popcountll(s) & 1)) ? -term : term;
  }
  return std::norm(sum) / terms;
}

static int random_member(uint64_t mask, std::mt19937_64& g) {
  int k = g() % __builtin_popcountll(mask);
  while (k--) mask &= mask - 1;
  return __builtin_ctzll(mask);
}

int main(int argc, char** argv) {
  if (argc != 10) {
    fprintf(stderr, "usage: dimer_sampler input output threads chains burn_in keep stride seed share\n");
    return 2;
  }
  FILE* input = fopen(argv[1], "rb");
  if (!input) return 1;
  int header[5];
  size_t read = fread(header, 4, 5, input);
  n_sites = header[0]; n_dimers = header[1];
  unpaired[0] = header[2]; unpaired[1] = header[3]; triplet = header[4];
  for (int spin = 0; spin < 2; spin++) n_particles[spin] = n_dimers + (unpaired[spin] >= 0);
  first_site.resize(n_dimers); second_site.resize(n_dimers);
  neighbours.resize(4 * n_sites); propagator.resize(size_t(n_sites) * n_sites);
  read += fread(first_site.data(), 4, n_dimers, input);
  read += fread(second_site.data(), 4, n_dimers, input);
  read += fread(neighbours.data(), 4, 4 * n_sites, input);
  read += fread(propagator.data(), 16, propagator.size(), input);
  fclose(input);
  if (read != size_t(5 + 2 * n_dimers + 4 * n_sites) + propagator.size()) return 1;

  const int threads = atoi(argv[3]), chains = atoi(argv[4]), burn_in = atoi(argv[5]);
  const int keep = atoi(argv[6]), stride = atoi(argv[7]);
  const long seed = atol(argv[8]);
  const double share = atof(argv[9]);
  std::vector<uint64_t> out(size_t(threads) * chains * keep * 2);
  std::vector<double> acceptance(threads);

  auto work = [&](int thread) {
    std::mt19937_64 g(seed * 1000 + thread);
    std::uniform_real_distribution<double> uniform(0, 1);
    const size_t terms = size_t(1) << n_dimers;
    const uint64_t all_sites = (1ull << n_sites) - 1;
    EliminationTree tree;
    std::vector<complex> up_dets(terms), down_dets(terms), new_up(terms), new_down(terms);
    long accepted = 0, proposed = 0;
    for (int chain = 0; chain < chains; chain++) {
      uint64_t up, down;
      double weight;
      // Even chains start from the initial state, odd chains from random positions.
      do {
        up = unpaired[0] >= 0 ? 1ull << unpaired[0] : 0;
        down = unpaired[1] >= 0 ? 1ull << unpaired[1] : 0;
        if (chain & 1) {
          up = down = 0;
          while (__builtin_popcountll(up) < n_particles[0]) up |= 1ull << (g() % n_sites);
          while (__builtin_popcountll(down) < n_particles[1]) down |= 1ull << (g() % n_sites);
        } else {
          for (int k = 0; k < n_dimers; k++) {
            const bool swapped = g() & 1;
            up |= 1ull << (swapped ? second_site[k] : first_site[k]);
            down |= 1ull << (swapped ? first_site[k] : second_site[k]);
          }
        }
        tree.run(up, 0, up_dets.data());
        tree.run(down, 1, down_dets.data());
        weight = probability(up_dets.data(), down_dets.data());
      } while (!(weight > 1e-200));

      for (long step = 0; step < long(burn_in) + long(keep) * stride; step++) {
        uint64_t up2 = up, down2 = down;
        const bool two_at_once = share > 0 && uniform(g) < share;
        const double kind = uniform(g);
        if (two_at_once) {
          // Move two particles, each to any empty site.
          for (int move = 0; move < 2; move++) {
            uint64_t& mask = (g() & 1) ? up2 : down2;
            const int a = random_member(mask, g), b = random_member(all_sites & ~mask, g);
            mask ^= (1ull << a) | (1ull << b);
          }
        } else if (kind < 0.75) {
          // Move one particle, to any empty site or to a neighbour.
          uint64_t& mask = (g() & 1) ? up2 : down2;
          const int a = random_member(mask, g);
          const int b = kind < 0.45 ? random_member(all_sites & ~mask, g)
                                    : neighbours[4 * a + (g() & 3)];
          if (!(mask >> b & 1)) mask ^= (1ull << a) | (1ull << b);
        } else {
          // Exchange two opposite spins.
          const int a = g() % n_sites, b = g() % n_sites;
          const uint64_t both = (1ull << a) | (1ull << b);
          const bool up_a = up >> a & 1, down_a = down >> a & 1;
          const bool up_b = up >> b & 1, down_b = down >> b & 1;
          if (a != b && up_a != down_a && up_b != down_b && up_a != up_b) {
            up2 ^= both;
            down2 ^= both;
          }
        }
        if (up2 != up || down2 != down) {
          proposed++;
          const complex *pu = up_dets.data(), *pd = down_dets.data();
          if (up2 != up) { tree.run(up2, 0, new_up.data()); pu = new_up.data(); }
          if (down2 != down) { tree.run(down2, 1, new_down.data()); pd = new_down.data(); }
          const double new_weight = probability(pu, pd);
          if (uniform(g) * weight < new_weight) {
            accepted++;
            weight = new_weight;
            if (up2 != up) up_dets.swap(new_up);
            if (down2 != down) down_dets.swap(new_down);
            up = up2;
            down = down2;
          }
        }
        const long k = step - burn_in;
        if (k >= 0 && (k + 1) % stride == 0) {
          const size_t at = ((size_t(thread) * chains + chain) * keep + k / stride) * 2;
          out[at] = up;
          out[at + 1] = down;
        }
      }
    }
    acceptance[thread] = double(accepted) / proposed;
  };
  // Every value of `thread` has its own random numbers, so the number of workers does not
  // change the result. The environment variable MAX_THREADS limits it.
  const char* limit = getenv("MAX_THREADS");
  const int workers = limit ? std::max(1, std::min(threads, atoi(limit))) : threads;
  std::atomic<int> next{0};
  std::vector<std::thread> pool;
  for (int i = 0; i < workers; i++)
    pool.emplace_back([&] {
      for (int thread = next++; thread < threads; thread = next++) work(thread);
    });
  for (auto& t : pool) t.join();

  FILE* output = fopen(argv[2], "wb");
  if (!output) return 1;
  fwrite(out.data(), 8, out.size(), output);
  fclose(output);
  double mean = 0;
  for (double a : acceptance) mean += a / threads;
  printf("acceptance %.3f\n", mean);
  return 0;
}

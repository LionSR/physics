// Metropolis sampler of the random model
//
//     p(Z) ~ exp( sum_a h_a Z_a + sum_p J_p Z_a(p) Z_b(p) ),    Z = 1 - 2n,
//
// over the occupations n of 2N modes with a fixed number of particles for each
// spin. Modes 0..N-1 are the up spins, modes N..2N-1 the down spins.
//
// One move exchanges an occupied and an empty site of the same spin. One sweep
// proposes 2N moves and alternates between the two spins. Uniform numbers are
// built from the 64-bit generator by hand, so a seed gives the same samples
// with every compiler and standard library.
#include <cmath>
#include <cstdint>
#include <random>
#include <utility>
#include <vector>

extern "C" void sample_random_model(int n_sites, int n_up, int n_down,
                                    int n_pairs, const int* pairs,
                                    const double* field, const double* coupling,
                                    long n_samples, int sweeps_per_sample,
                                    int burn_in_sweeps, uint64_t seed,
                                    uint64_t* out) {
  const int n_modes = 2 * n_sites;
  std::vector<std::vector<std::pair<int, double>>> partners(n_modes);
  for (int p = 0; p < n_pairs; p++) {
    const int a = pairs[2 * p], b = pairs[2 * p + 1];
    partners[a].push_back({b, coupling[p]});
    partners[b].push_back({a, coupling[p]});
  }

  std::mt19937_64 generator(seed);
  auto uniform = [&] { return (generator() >> 11) * 0x1.0p-53; };

  // Random start: shuffle the sites of each spin and fill the first ones.
  std::vector<double> z(n_modes, 1);
  std::vector<int> occupied[2], empty[2];
  const int n_particles[2] = {n_up, n_down};
  for (int spin = 0; spin < 2; spin++) {
    std::vector<int> order(n_sites);
    for (int i = 0; i < n_sites; i++) order[i] = spin * n_sites + i;
    for (int i = n_sites - 1; i > 0; i--)
      std::swap(order[i], order[generator() % (i + 1)]);
    for (int i = 0; i < n_sites; i++) {
      if (i < n_particles[spin]) {
        occupied[spin].push_back(order[i]);
        z[order[i]] = -1;
      } else {
        empty[spin].push_back(order[i]);
      }
    }
  }

  auto sweep = [&] {
    for (int step = 0; step < n_modes; step++) {
      const int spin = step & 1;
      const int x = uniform() * occupied[spin].size();
      const int y = uniform() * empty[spin].size();
      const int a = occupied[spin][x], b = empty[spin][y];
      double force_a = field[a], force_b = field[b], coupling_ab = 0;
      for (const auto& [mode, value] : partners[a]) {
        force_a += value * z[mode];
        if (mode == b) coupling_ab += value;
      }
      for (const auto& [mode, value] : partners[b]) force_b += value * z[mode];
      // Change of the exponent when Z_a goes from -1 to 1 and Z_b from 1 to -1.
      const double change = 2 * force_a - 2 * force_b - 4 * coupling_ab;
      if (change >= 0 || uniform() < std::exp(change)) {
        z[a] = 1;
        z[b] = -1;
        occupied[spin][x] = b;
        empty[spin][y] = a;
      }
    }
  };

  for (int k = 0; k < burn_in_sweeps; k++) sweep();
  for (long r = 0; r < n_samples; r++) {
    for (int k = 0; k < sweeps_per_sample; k++) sweep();
    for (int spin = 0; spin < 2; spin++) {
      uint64_t mask = 0;
      for (int mode : occupied[spin]) mask |= 1ull << (mode - spin * n_sites);
      out[2 * r + spin] = mask;
    }
  }
}

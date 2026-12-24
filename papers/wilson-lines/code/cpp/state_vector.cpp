// Exact time evolution of a Hubbard cluster as a state vector, and sampling of
// its occupation numbers.
//
// The cluster has N sites, k up spins and N - k down spins. Other fillings are
// reached by a particle-hole transformation of the down spins (see the Python
// module `hdlines/state_vector.py`). The hopping is applied as one-body unitaries on four
// sites, the interaction as a phase.
//
// Usage: state_vector program initial_state threads output_prefix
// Program: a text file whose first line is N, followed by one operation per line:
//   G s p0 p1 p2 p3 w00.re w00.im w01.re ...  unitary w on the sites p for spin s
//                                             (0 = up, 1 = down), row by row
//   D theta                                   exp(-i theta sum_i n_up,i n_down,i)
//   S name count seed                         write `count` samples
// Initial state: records of (uint32 up, uint32 down, double re, double im).
// Output of S: <prefix>_<name>.smp with one pair of uint32 masks per sample,
//   sorted by basis state. A line with norm and mean doublon number is printed.
// Compile with -DREAL=float for single precision (used for the shipped data).
#include <algorithm>
#include <atomic>
#include <complex>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <numeric>
#include <random>
#include <sstream>
#include <string>
#include <thread>
#include <vector>
#ifndef REAL
#define REAL double
#endif

using real = REAL;
using amplitude = std::complex<real>;
using complex = std::complex<double>;

static int n_sites, n_threads;

template <class F>
void parallel_for(long n, F f) {
  std::atomic<long> next(0);
  const long chunk = std::max(1L, n / (n_threads * 16));
  std::vector<std::thread> pool;
  for (int t = 0; t < n_threads; t++)
    pool.emplace_back([&] {
      for (;;) {
        const long start = next.fetch_add(chunk);
        if (start >= n) return;
        for (long j = start; j < std::min(n, start + chunk); j++) f(j);
      }
    });
  for (auto& t : pool) t.join();
}

static int count_bits(uint32_t x) { return __builtin_popcount(x); }

// Occupation masks with a given particle number, and their positions.
struct Basis {
  std::vector<uint32_t> states;
  std::vector<int> position;
};
static std::vector<Basis> bases;

// Subsets of the four local sites, ordered by particle number.
static int subsets[5][6], n_subsets[5];

// Basis states that a four-site unitary mixes: the same occupation of all other
// sites, with n particles on the four sites. `sign` moves the local operators in
// front of the others and into the order of the sites.
struct Group {
  int size, particles, index[6];
  real sign[6];
};

static std::vector<Group> make_groups(int k, const int* sites) {
  uint32_t local = 0;
  for (int i = 0; i < 4; i++) local |= 1u << sites[i];
  std::vector<Group> groups;
  for (uint32_t rest = 0; rest < (1u << n_sites); rest++) {
    if (rest & local) continue;
    const int n = k - count_bits(rest);
    if (n < 0 || n > 4) continue;
    Group g;
    g.size = n_subsets[n];
    g.particles = n;
    for (int a = 0; a < g.size; a++) {
      const int subset = subsets[n][a];
      uint32_t full = rest;
      int crossings = 0;
      for (int i = 0; i < 4; i++)
        if (subset >> i & 1) {
          full |= 1u << sites[i];
          crossings += count_bits(rest & ((1u << sites[i]) - 1));
        }
      for (int i = 0; i < 4; i++)
        for (int j = i + 1; j < 4; j++)
          if ((subset >> i & 1) && (subset >> j & 1) && sites[i] > sites[j]) crossings++;
      g.index[a] = bases[k].position[full];
      g.sign[a] = (crossings & 1) ? -1 : 1;
    }
    groups.push_back(g);
  }
  return groups;
}

// Minor of the 4 x 4 matrix w with the rows and columns in the two subsets.
static complex minor_of(const complex* w, int row_set, int col_set) {
  int rows[4], cols[4], n = 0, m = 0;
  for (int i = 0; i < 4; i++) {
    if (row_set >> i & 1) rows[n++] = i;
    if (col_set >> i & 1) cols[m++] = i;
  }
  if (!n) return 1;
  std::vector<int> order(n);
  std::iota(order.begin(), order.end(), 0);
  complex sum = 0;
  do {
    int inversions = 0;
    for (int i = 0; i < n; i++)
      for (int j = i + 1; j < n; j++) inversions += order[i] > order[j];
    complex term = (inversions & 1) ? -1 : 1;
    for (int i = 0; i < n; i++) term *= w[rows[i] * 4 + cols[order[i]]];
    sum += term;
  } while (std::next_permutation(order.begin(), order.end()));
  return sum;
}

int main(int argc, char** argv) {
  if (argc != 5) {
    fprintf(stderr, "usage: state_vector program initial_state threads output_prefix\n");
    return 2;
  }
  std::ifstream program(argv[1]);
  n_threads = atoi(argv[3]);
  const std::string prefix = argv[4];
  for (int m = 0; m < 16; m++) {
    const int n = count_bits(m);
    subsets[n][n_subsets[n]++] = m;
  }

  std::string line;
  std::getline(program, line);
  n_sites = atoi(line.c_str());
  bases.resize(n_sites + 1);
  for (auto& b : bases) b.position.assign(1u << n_sites, -1);
  for (uint32_t x = 0; x < (1u << n_sites); x++) {
    Basis& b = bases[count_bits(x)];
    b.position[x] = b.states.size();
    b.states.push_back(x);
  }

  struct Record { uint32_t up, down; double re, im; };
  std::vector<Record> records;
  {
    std::ifstream file(argv[2], std::ios::binary);
    Record r;
    while (file.read((char*)&r, sizeof r)) records.push_back(r);
  }
  const int k_up = count_bits(records.at(0).up);
  const Basis &up_basis = bases[k_up], &down_basis = bases[n_sites - k_up];
  const long n_up = up_basis.states.size(), n_down = down_basis.states.size();
  std::vector<amplitude> psi(n_up * n_down, amplitude(0));
  for (const Record& r : records) {
    if (count_bits(r.up) != k_up || count_bits(r.down) != n_sites - k_up) {
      fprintf(stderr, "the initial state mixes particle numbers\n");
      return 2;
    }
    psi[long(up_basis.position[r.up]) * n_down + down_basis.position[r.down]] +=
        amplitude(complex(r.re, r.im));
  }

  while (std::getline(program, line)) {
    std::istringstream words(line);
    char operation;
    if (!(words >> operation)) continue;

    if (operation == 'G') {
      int spin, sites[4];
      words >> spin;
      for (int& x : sites) words >> x;
      complex w[16];
      for (complex& x : w) {
        double re, im;
        words >> re >> im;
        x = complex(re, im);
      }
      // Representation of w on n = 0..4 particles.
      amplitude matrix[5][36];
      for (int n = 0; n < 5; n++)
        for (int a = 0; a < n_subsets[n]; a++)
          for (int b = 0; b < n_subsets[n]; b++)
            matrix[n][a * n_subsets[n] + b] =
                amplitude(minor_of(w, subsets[n][a], subsets[n][b]));
      const std::vector<Group> groups = make_groups(spin ? n_sites - k_up : k_up, sites);

      if (!spin) {
        parallel_for(groups.size(), [&](long q) {
          const Group& g = groups[q];
          const amplitude* m = matrix[g.particles];
          constexpr int block = 512;
          amplitude result[6][block];
          for (long start = 0; start < n_down; start += block) {
            const int length = std::min<long>(block, n_down - start);
            for (int a = 0; a < g.size; a++) {
              real* out = (real*)result[a];
              std::fill(out, out + 2 * length, real(0));
              for (int b = 0; b < g.size; b++) {
                const amplitude z = m[a * g.size + b] * g.sign[a] * g.sign[b];
                const real zr = z.real(), zi = z.imag();
                if (zr == 0 && zi == 0) continue;
                const real* x = (const real*)(psi.data() + long(g.index[b]) * n_down + start);
                for (int i = 0; i < length; i++) {
                  const real xr = x[2 * i], xi = x[2 * i + 1];
                  out[2 * i] += zr * xr - zi * xi;
                  out[2 * i + 1] += zr * xi + zi * xr;
                }
              }
            }
            for (int a = 0; a < g.size; a++)
              memcpy((void*)(psi.data() + long(g.index[a]) * n_down + start), result[a],
                     length * sizeof(amplitude));
          }
        });
      } else {
        parallel_for(n_up, [&](long row) {
          amplitude* x = psi.data() + row * n_down;
          for (const Group& g : groups) {
            const amplitude* m = matrix[g.particles];
            amplitude in[6], out[6];
            for (int b = 0; b < g.size; b++) in[b] = x[g.index[b]] * g.sign[b];
            for (int a = 0; a < g.size; a++) {
              real re = 0, im = 0;
              for (int b = 0; b < g.size; b++) {
                const amplitude z = m[a * g.size + b];
                re += z.real() * in[b].real() - z.imag() * in[b].imag();
                im += z.real() * in[b].imag() + z.imag() * in[b].real();
              }
              out[a] = amplitude(re, im);
            }
            for (int a = 0; a < g.size; a++) x[g.index[a]] = out[a] * g.sign[a];
          }
        });
      }
    } else if (operation == 'D') {
      double theta;
      words >> theta;
      std::vector<amplitude> phase(n_sites + 1);
      for (int i = 0; i <= n_sites; i++) phase[i] = amplitude(std::polar(1., -theta * i));
      parallel_for(n_up, [&](long a) {
        const uint32_t up = up_basis.states[a];
        amplitude* x = psi.data() + a * n_down;
        for (long b = 0; b < n_down; b++) x[b] *= phase[count_bits(up & down_basis.states[b])];
      });
    } else if (operation == 'S') {
      std::string name;
      long count;
      unsigned seed;
      words >> name >> count >> seed;
      std::vector<double> weight(n_up), doublons(n_up);
      parallel_for(n_up, [&](long a) {
        const amplitude* v = psi.data() + a * n_down;
        double total = 0, pairs = 0;
        for (long b = 0; b < n_down; b++) {
          const double p = std::norm(v[b]);
          total += p;
          pairs += p * count_bits(up_basis.states[a] & down_basis.states[b]);
        }
        weight[a] = total;
        doublons[a] = pairs;
      });
      double norm = 0, mean_doublons = 0;
      for (long a = 0; a < n_up; a++) { norm += weight[a]; mean_doublons += doublons[a]; }

      // Inverse of the cumulative distribution at sorted uniform numbers.
      std::mt19937_64 generator(seed);
      std::uniform_real_distribution<double> uniform(0, norm);
      std::vector<double> r(count);
      for (double& x : r) x = uniform(generator);
      std::sort(r.begin(), r.end());
      std::vector<long> first(n_up + 1);
      std::vector<double> cumulative(n_up + 1, 0);
      for (long a = 0; a < n_up; a++) cumulative[a + 1] = cumulative[a] + weight[a];
      long j = 0;
      for (long a = 0; a < n_up; a++) {
        first[a] = j;
        while (j < count && (r[j] < cumulative[a + 1] || a == n_up - 1)) j++;
      }
      first[n_up] = count;
      std::vector<uint32_t> samples(2 * count);
      parallel_for(n_up, [&](long a) {
        long i = first[a];
        if (i == first[a + 1]) return;
        const amplitude* v = psi.data() + a * n_down;
        double x = cumulative[a];
        for (long b = 0; b < n_down && i < first[a + 1]; b++) {
          x += std::norm(v[b]);
          while (i < first[a + 1] && (r[i] < x || b == n_down - 1)) {
            samples[2 * i] = up_basis.states[a];
            samples[2 * i + 1] = down_basis.states[b];
            i++;
          }
        }
      });
      std::ofstream(prefix + "_" + name + ".smp", std::ios::binary)
          .write((char*)samples.data(), 8 * count);
      printf("%s norm %.10f doublons %.10f\n", name.c_str(), norm, mean_doublons / norm);
      fflush(stdout);
    } else {
      fprintf(stderr, "unknown operation %c\n", operation);
      return 2;
    }
  }
  return 0;
}

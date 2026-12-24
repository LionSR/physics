// Exact evolution of one short open chain, for the windows of the coherent cores. Same circuit and
// tables as `exact` in circuit.py, in single precision and on one core.
//
// The amplitude of an occupation state is stored without the factor i^(sum of j n_j), which makes all
// hops real. Rows are the strings of spin up, columns those of spin down.
#include <cmath>
#include <utility>
#include <vector>

namespace {

struct Strings {
  std::vector<int> states;                             // occupations of one spin as bits
  std::vector<std::vector<std::pair<int, int>>> hops;  // for every bond: particle on its left and right site
  int start = 0;

  Strings(int sites, int initial) {
    const int number = __builtin_popcount(initial);
    std::vector<int> index(1 << sites, -1);
    for (int s = 0; s < 1 << sites; s++)
      if (__builtin_popcount(s) == number) {
        index[s] = states.size();
        states.push_back(s);
      }
    start = index[initial];
    for (int j = 0; j + 1 < sites; j++) {
      hops.emplace_back();
      for (int s : states)
        if ((s >> j & 3) == 1) hops.back().emplace_back(index[s], index[s ^ (3 << j)]);
    }
  }
};

inline void rotate(float &x, float &y, float c, float s) {
  const float a = x, b = y;
  x = a * c - b * s;
  y = a * s + b * c;
}

}  // namespace

// Writes <n_p n_q> after 0, 1, ..., steps steps to out[step][p][q], with modes ordered up, down at site 0, ...
extern "C" void evolve_window(int sites, int steps, double angle, const double *phases, double *out) {
  int odd = 0, even = 0;
  for (int j = 0; j < sites; j++) (j % 2 ? odd : even) |= 1 << j;
  const Strings up(sites, odd), down(sites, even);  // Neel state: up on odd sites, down on even sites
  const int rows = up.states.size(), columns = down.states.size(), modes = 2 * sites;
  std::vector<float> re(size_t(rows) * columns), im(re.size());
  re[size_t(up.start) * columns + down.start] = 1;
  const float c = std::cos(angle), s = std::sin(angle);

  auto hop = [&](int first) {  // spin up on the bonds first, first + 2, ..., spin down on the others
    for (int j = first; j + 1 < sites; j += 2)
      for (auto [left, right] : up.hops[j])
        for (std::vector<float> *part : {&re, &im}) {
          float *x = part->data() + size_t(left) * columns, *y = part->data() + size_t(right) * columns;
          for (int k = 0; k < columns; k++) rotate(x[k], y[k], c, s);
        }
    for (int i = 0; i < rows; i++)
      for (int j = 1 - first; j + 1 < sites; j += 2)
        for (auto [left, right] : down.hops[j]) {
          float *x = re.data() + size_t(i) * columns, *y = im.data() + size_t(i) * columns;
          rotate(x[left], x[right], c, s);
          rotate(y[left], y[right], c, s);
        }
  };

  auto interact = [&](double phase) {
    std::vector<float> cosine(sites + 1), sine(sites + 1);
    for (int k = 0; k <= sites; k++) {
      cosine[k] = std::cos(phase * k);
      sine[k] = -std::sin(phase * k);
    }
    for (int i = 0; i < rows; i++) {
      float *x = re.data() + size_t(i) * columns, *y = im.data() + size_t(i) * columns;
      for (int k = 0; k < columns; k++) {
        const int doubly = __builtin_popcount(up.states[i] & down.states[k]);
        const float a = x[k], b = y[k];
        x[k] = a * cosine[doubly] - b * sine[doubly];
        y[k] = a * sine[doubly] + b * cosine[doubly];
      }
    }
  };

  auto measure = [&](double *m) {
    std::vector<double> column(columns), weights(columns), n(sites);
    double norm = 0;
    for (int p = 0; p < modes * modes; p++) m[p] = 0;
    for (int i = 0; i < rows; i++) {
      const float *x = re.data() + size_t(i) * columns, *y = im.data() + size_t(i) * columns;
      double total = 0;
      for (int k = 0; k < columns; k++) weights[k] = double(x[k]) * x[k] + double(y[k]) * y[k];
      for (int k = 0; k < columns; k++) column[k] += weights[k];
      for (int q = 0; q < sites; q++) n[q] = 0;
      for (int k = 0; k < columns; k++) {
        total += weights[k];
        for (int bits = down.states[k]; bits; bits &= bits - 1) n[__builtin_ctz(bits)] += weights[k];
      }
      norm += total;
      for (int a = up.states[i]; a; a &= a - 1) {
        const int p = __builtin_ctz(a);
        for (int b = up.states[i]; b; b &= b - 1) m[2 * p * modes + 2 * __builtin_ctz(b)] += total;
        for (int q = 0; q < sites; q++) m[2 * p * modes + 2 * q + 1] += n[q];
      }
    }
    for (int k = 0; k < columns; k++)
      for (int a = down.states[k]; a; a &= a - 1)
        for (int b = down.states[k]; b; b &= b - 1) m[(2 * __builtin_ctz(a) + 1) * modes + 2 * __builtin_ctz(b) + 1] += column[k];
    for (int p = 0; p < sites; p++)
      for (int q = 0; q < sites; q++) m[(2 * q + 1) * modes + 2 * p] = m[2 * p * modes + 2 * q + 1];
    for (int p = 0; p < modes * modes; p++) m[p] /= norm;
  };

  measure(out);
  for (int t = 0; t < steps; t++) {
    hop(t % 2);
    interact(phases[t]);
    hop(1 - t % 2);
    measure(out + size_t(t + 1) * modes * modes);
  }
}

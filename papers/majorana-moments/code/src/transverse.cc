// Kernels for matrices with four parity blocks, used by transverse.py.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <vector>

extern "C" {
#ifdef USE_SCIPY
#define cblas_dgemm scipy_cblas_dgemm
#define dsyevd_ scipy_dsyevd_
#define dsyrk_ scipy_dsyrk_
#endif
void cblas_dgemm(int, int, int, int, int, int, double, const double *, int,
                 const double *, int, double, double *, int);
void dsyevd_(const char *, const char *, int *, double *, int *, double *,
             double *, int *, int *, int *, int *);
void dsyrk_(const char *, const char *, int *, int *, double *, const double *,
            int *, double *, double *, int *);
}
using V = std::vector<double>;
using Index = std::vector<int>;
using Sectors = std::array<Index, 4>;
Sectors indices(int n, const uint8_t *a) {
  Sectors r;
  for (int i = 0; i < n; ++i)
    r[a[i]].push_back(i);
  return r;
}
template <class T>
void gather(const double *x, int w, const Index &row, const Index &col, T *z) {
  for (auto a : row) {
    auto p = x + a * w;
    for (auto b : col)
      *z++ = p[b];
  }
}
template <class T>
void scatter(const T *z, int w, const Index &row, const Index &col, double *x) {
  for (auto a : row) {
    auto p = x + a * w;
    for (auto b : col)
      p[b] = *z++;
  }
}
extern "C" int store(int m, int n, const uint8_t *i, const uint8_t *j,
                      const double *x, float *data) {
  auto r = indices(m, i), c = indices(n, j);
  int h = 0;
  for (int q = 0; q < 4; q++) {
    gather(x, n, r[q], c[q], data + h);
    h += r[q].size() * c[q].size();
  }
  return h;
}
extern "C" void restore(int m, int n, const uint8_t *i, const uint8_t *j,
                         const float *data, double *x) {
  auto r = indices(m, i), c = indices(n, j);
  int h = 0;
  std::memset(x, 0, sizeof(double) * m * n);
  for (int q = 0; q < 4; q++) {
    scatter(data + h, n, r[q], c[q], x);
    h += r[q].size() * c[q].size();
  }
}
extern "C" void multiply(int m, int n, int k, const uint8_t *i,
                          const uint8_t *j, const uint8_t *shared,
                          const double *a, const double *b, double *x) {
  auto I = indices(m, i), J = indices(n, j), K = indices(k, shared);
  std::memset(x, 0, sizeof(double) * m * n);
  V A, B, X;
  for (int q = 0; q < 4; q++) {
    int r = I[q].size(), c = J[q].size(), t = K[q].size();
    if (!r || !c || !t)
      continue;
    A.resize(r * t);
    B.resize(t * c);
    X.resize(r * c);
    gather(a, k, I[q], K[q], A.data());
    gather(b, n, K[q], J[q], B.data());
    cblas_dgemm(101, 111, 111, r, c, t, 1., A.data(), t, B.data(), c, 0.,
                X.data(), c);
    scatter(X.data(), n, I[q], J[q], x);
  }
}
struct Entry {
  double s;
  int q, j;
  bool operator<(const Entry &b) const { return s > b.s; }
};
extern "C" int truncate(int m, int n, int cap, double tol, const uint8_t *i,
                     const uint8_t *j, const double *z, double *output,
                        uint8_t *outcharge) {
  auto I = indices(m, i), J = indices(n, j);
  std::array<V, 4> ev, a;
  std::vector<Entry> list;
  V work, vals;
  Index iw;
  for (int q = 0; q < 4; q++) {
    int r = I[q].size(), c = J[q].size();
    if (!r || !c)
      continue;
    a[q].resize(r * c);
    ev[q].resize(c * c);
    gather(z, n, I[q], J[q], a[q].data());
    double one = 1., zero = 0.;
    dsyrk_("U", "N", &c, &r, &one, a[q].data(), &c, &zero, ev[q].data(), &c);
    int lwork = 32 + 8 * c + 2 * c * c, liwork = 6 + 5 * c, info = 0;
    work.resize(lwork);
    iw.resize(liwork);
    vals.resize(c);
    dsyevd_("V", "U", &c, ev[q].data(), &c, vals.data(), work.data(), &lwork,
            iw.data(), &liwork, &info);
    if (info)
      return -1;
    for (int p = 0; p < c; p++)
      if (vals[p] > 0.)
        list.push_back({std::sqrt(vals[p]), q, p});
  }
  std::sort(list.begin(), list.end());
  const double cutoff = tol * std::max(1., list.size() ? list[0].s : 0.);
  int kept = 0;
  while (kept < cap && kept < int(list.size()) && list[kept].s > cutoff)
    kept++;
  std::memset(output, 0, sizeof(double) * m * kept);
  for (int q = 0; q < 4; q++) {
    int r = I[q].size(), c = J[q].size();
    Index pos;
    V v;
    for (int p = 0; p < kept; ++p)
      if (list[p].q == q) {
        outcharge[p] = q;
        pos.push_back(p);
        for (int t = 0; t < c; t++)
          v.push_back(ev[q][list[p].j * c + t] / list[p].s);
      }
    int d = pos.size();
    if (!d)
      continue;
    V out(r * d);
    cblas_dgemm(101, 111, 112, r, d, c, 1., a[q].data(), c, v.data(), c, 0.,
                out.data(), d);
    scatter(out.data(), kept, I[q], pos, output);
  }
  return kept;
}

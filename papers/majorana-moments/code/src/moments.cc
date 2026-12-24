// Evolution of Majorana moments of an open Hubbard chain as a tensor train with four parity sectors.
//
// The tensor train stores  w^|S| 2^d(S) <i^(|S|/2) prod_{a in S} gamma_a>  for every even set S of
// the 4L Majorana operators, where d(S) counts the modes with both operators in S. The local index
// is 0: identity, 1: gamma_1, 2: gamma_2, 3: i gamma_1 gamma_2 = 2n - 1.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <utility>
#include <vector>

#ifdef USE_SCIPY  // the OpenBLAS library shipped with SciPy prefixes its symbols
#define dgemm_ scipy_dgemm_
#define dgeqrf_ scipy_dgeqrf_
#define dorgqr_ scipy_dorgqr_
#define dpotrf_ scipy_dpotrf_
#define dtrsm_ scipy_dtrsm_
#define dsyrk_ scipy_dsyrk_
#endif
extern "C" {
void dgemm_(const char *, const char *, int *, int *, int *, double *, const double *, int *,
            const double *, int *, double *, double *, int *);
void dgeqrf_(int *, int *, double *, int *, double *, double *, int *, int *);
void dorgqr_(int *, int *, int *, double *, int *, double *, double *, int *, int *);
void dpotrf_(const char *, int *, double *, int *, int *);
void dtrsm_(const char *, const char *, const char *, const char *, int *, int *, double *,
            double *, int *, double *, int *);
void dsyrk_(const char *, const char *, int *, int *, double *, const double *, int *, double *,
            double *, int *);
}
using namespace std;

struct Matrix {  // column major
  int n, m;
  vector<double> x;
  Matrix(int n = 0, int m = 0, double v = 0.) : n(n), m(m), x(n * m, v) {}
  double &operator()(int i, int j) { return x[i + n * j]; }
  double operator()(int i, int j) const { return x[i + n * j]; }
  Matrix transpose() const {
    Matrix y(m, n);
    for (int j = 0; j < m; j++)
      for (int i = 0; i < n; i++) y(j, i) = (*this)(i, j);
    return y;
  }
  void add(int i0, int j0, const Matrix &b, double alpha = 1.) {
    if (i0 + b.n > n || j0 + b.m > m) throw runtime_error("block outside the matrix");
    for (int j = 0; j < b.m; j++)
      for (int i = 0; i < b.n; i++) (*this)(i0 + i, j0 + j) += b(i, j) * alpha;
  }
  Matrix sub(int i0, int n1, int j0, int m1) const {
    if (i0 + n1 > n || j0 + m1 > m) throw runtime_error("block outside the matrix");
    Matrix z(n1, m1);
    for (int j = 0; j < m1; j++)
      if (n1) copy_n(&x[i0 + (j0 + j) * n], n1, &z.x[j * n1]);
    return z;
  }
  Matrix dot(const Matrix &b, bool tl = false, bool tr = false) const {
    int a = tl ? m : n, u = tl ? n : m, c = tr ? b.n : b.m;
    if (u != (tr ? b.m : b.n)) throw runtime_error("shapes do not match");
    Matrix y(a, c);
    int l = n, r = b.n;
    double one = 1., zero = 0.;
    if (a && u && c)
      dgemm_(tl ? "T" : "N", tr ? "T" : "N", &a, &c, &u, &one, x.data(), &l, b.x.data(), &r, &zero,
             y.x.data(), &a);
    return y;
  }
  Matrix operator*(const Matrix &b) const { return dot(b); }

  // Replace the matrix by an orthonormal basis Q of its columns and return R. Cholesky QR of the
  // normalized Gram matrix where it is well conditioned, Householder QR otherwise.
  Matrix qr(bool need_r = true) {
    int k = min(n, m), info;
    if (k >= 5 && n >= m) {
      Matrix v(m, m);
      double one = 1., zero = 0.;
      dsyrk_("U", "T", &m, &n, &one, x.data(), &n, &zero, v.x.data(), &m);
      vector<double> scale(m);
      bool good = true;
      for (int i = 0; i < m; i++) {
        scale[i] = sqrt(v(i, i));
        if (!(scale[i] > 1e-100)) good = false;
      }
      if (good) {
        for (int j = 0; j < m; j++)
          for (int i = 0; i <= j; i++) v(i, j) /= (scale[i] * scale[j]);
        dpotrf_("U", &m, v.x.data(), &m, &info);
        if (info) good = false;
        for (int i = 0; i < m; i++)
          if (!(v(i, i) > 1e-3)) good = false;
      }
      if (good) {
        for (int j = 0; j < m; j++)
          for (int i = 0; i <= j; i++) v(i, j) *= scale[j];
        dtrsm_("R", "U", "N", "N", &n, &m, &one, v.x.data(), &m, x.data(), &n);
        return v;
      }
    }
    Matrix R(need_r ? k : 0, m);
    if (k) {
      int lwork = 64 * m + 16;
      vector<double> tau(k), work(lwork);
      dgeqrf_(&n, &m, x.data(), &n, tau.data(), work.data(), &lwork, &info);
      if (info) throw runtime_error("dgeqrf");
      if (need_r)
        for (int j = 0; j < m; j++)
          for (int i = 0; i < min(j + 1, k); i++) R(i, j) = (*this)(i, j);
      dorgqr_(&n, &k, &k, x.data(), &n, tau.data(), work.data(), &lwork, &info);
      if (info) throw runtime_error("dorgqr");
    }
    m = k;
    x.resize(n * m);
    return R;
  }
};

// Sectors: parities of the numbers of spin-up and spin-down Majorana operators left of a bond.
constexpr int S = 4;
using Dims = array<int, S>;
using Blocks = array<Matrix, S>;
constexpr int flow(int q, int p, int spin) { return q ^ ((p == 1 || p == 2) ? spin : 0); }

struct Tensor {
  int id;  // mode 2j + spin
  Dims l, r;
  array<Blocks, 4> a;  // a[p][q]: local index p, sector q of the left bond
  int spin() const { return 1 << (id & 1); }
  int after(int q, int p) const { return flow(q, p, spin()); }
  Matrix &at(int p, int q = 0) { return a[p][q]; }
  Tensor flip() const {
    Tensor b;
    b.id = id;
    b.l = r;
    b.r = l;
    for (int p = 0; p < 4; p++)
      for (int q = 0; q < S; q++) b.at(p, after(q, p)) = a[p][q].transpose();
    return b;
  }
};

struct Rows {  // position of the local index inside a sector of (bond, local index)
  int n = 0;
  Dims idx, dim;
  Rows(const Dims &d, int q, int spin) {
    for (int p = 0; p < 4; p++) {
      idx[p] = n;
      dim[p] = d[flow(q, p, spin)];
      n += dim[p];
    }
  }
};

void shift(Tensor &a, Tensor &b) {  // move the orthogonality center from a to b
  for (int q = 0; q < S; q++) {
    Rows r(a.l, q, a.spin());
    Matrix x(r.n, a.r[q]);
    for (int p = 0; p < 4; p++) x.add(r.idx[p], 0, a.at(p, a.after(q, p)));
    Matrix R = x.qr();
    a.r[q] = b.l[q] = x.m;
    for (int p = 0; p < 4; p++) {
      a.at(p, a.after(q, p)) = x.sub(r.idx[p], r.dim[p], 0, x.m);
      b.at(p, q) = R * b.at(p, q);
    }
  }
}

Matrix orth(const Matrix &x) {  // Gram-Schmidt, twice, dropping dependent columns
  Matrix y(x.n, x.m);
  int k = 0;
  for (int j = 0; j < x.m && k < x.n; j++) {
    for (int i = 0; i < x.n; i++) y(i, k) = x(i, j);
    for (int rep = 0; rep < 2; rep++)
      for (int t = 0; t < k; t++) {
        double u = 0.;
        for (int i = 0; i < x.n; i++) u += y(i, t) * y(i, k);
        for (int i = 0; i < x.n; i++) y(i, k) -= u * y(i, t);
      }
    double v = 0.;
    for (int i = 0; i < x.n; i++) v += y(i, k) * y(i, k);
    if (v > 1e-25) {
      double r = 1. / sqrt(v);
      for (int i = 0; i < x.n; i++) y(i, k) *= r;
      k++;
    }
  }
  y.m = k;
  y.x.resize(k * y.n);
  return y;
}

struct Gate {  // two-mode gate in the weighted basis, sparse by columns
  vector<pair<int, double>> mix[16];
  Gate(const double *t) {
    for (int i = 0; i < 16; i++)
      for (int j = 0; j < 16; j++)
        if (abs(t[i * 16 + j]) > 1e-16) mix[j].emplace_back(i, t[i * 16 + j]);
  }
};

// Contractions kept exactly: any operator on the mode next to the bond, identity on all modes beyond.
using Protected = array<vector<pair<int, Matrix>>, S>;
Protected expose(const Tensor &a, const Matrix &environment) {
  Protected rows;
  for (int p = 0; p < 4; p++) rows[a.after(0, p)].emplace_back(p, environment);
  return rows;
}

// Metric of the modes right of a bond: a product of Majorana operators whose farthest member is at
// distance d has the weight span^d.
Blocks metric(Tensor &a, const Matrix &environment, const Blocks &old, double span) {
  Blocks y;
  for (int q = 0; q < S; q++) {
    y[q] = Matrix(a.l[q], a.l[q]);
    for (int p = 0; p < 4; p++) {
      Matrix &op = a.at(p, q);
      y[q].add(0, 0, (op * old[a.after(q, p)]).dot(op, false, true), span);
    }
  }
  y[0].add(0, 0, environment.dot(environment, false, true), 1. - span);
  return y;
}

struct Sector {  // truncation of one parity sector of a two-mode block
  Rows x, y;
  Matrix z, p, u, map;
  vector<double> residual;
  int pivot = 0, k = 0;
  double maximum = 0.;
  Sector(const Tensor &a, const Tensor &b, int q, bool swap)
      : x(a.l, q, swap ? b.spin() : a.spin()), y(b.r, q, swap ? a.spin() : b.spin()), z(x.n, y.n) {}

  // p spans the protected directions; u is the weighted Gram matrix of the rest.
  void analyse(int q, const Protected &left, const Protected &right, const Blocks &weight, int spin) {
    p = Matrix(z.n, 0);
    if (!z.n || !z.m) return;
    int n = left[q].size(), m = right[q].size(), c = 0;
    Matrix h(z.n, n + m), g(z.m, m);
    for (auto &[j, v] : left[q]) h.add(x.idx[j], c++, v);
    c = 0;
    for (auto &[j, v] : right[q]) g.add(y.idx[j], c++, v);
    h.add(0, n, z * g);
    p = orth(h);
    Matrix v = z;
    if (p.m) v.add(0, 0, p * p.dot(z, true), -1.);
    Matrix scaled(z.n, z.m);
    for (int j = 0; j < 4; j++) {
      Matrix block = v.sub(0, z.n, y.idx[j], y.dim[j]);
      scaled.add(0, y.idx[j], block * weight[flow(q, j, spin)]);
    }
    u = scaled.dot(v, false, true);
    residual.resize(u.n);
    for (int i = 0; i < u.n; i++) residual[i] = u(i, i);
    next();
  }
  void next() {
    maximum = 0.;
    if (k + p.m >= z.n || !u.n) return;
    for (int i = 0; i < u.n; i++)
      if (residual[i] > maximum) {
        maximum = residual[i];
        pivot = i;
      }
  }
  void extend() {  // one step of the pivoted Cholesky factorization of u
    int n = u.n, j = k++;
    map.x.resize(n * k);
    double *v = map.x.data() + n * j;
    copy_n(&u.x[n * pivot], n, v);
    for (int r = 0; r < j; r++) {
      const double *q = map.x.data() + n * r;
      double alpha = q[pivot];
      for (int i = 0; i < n; i++) v[i] -= alpha * q[i];
    }
    const double inv = 1. / sqrt(maximum);
    for (int i = 0; i < n; i++) {
      v[i] *= inv;
      residual[i] -= v[i] * v[i];
    }
    residual[pivot] = 0.;
    next();
  }
  pair<Matrix, Matrix> basis() {
    if (k < 0) {  // no truncation needed
      if (z.n <= z.m) {
        Matrix one(z.n, z.n);
        for (int i = 0; i < z.n; i++) one(i, i) = 1.;
        return {move(one), move(z)};
      }
      Matrix r = z.qr();
      return {move(z), move(r)};
    }
    Matrix left(z.n, k + p.m);
    left.add(0, 0, p);
    if (k) {
      copy(map.x.begin(), map.x.end(), left.x.data() + p.m * z.n);
      left.qr(false);
    }
    return {left, left.dot(z, true)};
  }
};

void apply(Tensor &a, Tensor &b, const Gate &t, bool swap_modes, const Matrix &l, const Matrix &r,
           int chi, double odd_weight, const Blocks &weight) {
  vector<Sector> sectors;
  sectors.reserve(S);
  int exact = 0;
  for (int q = 0; q < S; q++) {
    sectors.emplace_back(a, b, q, swap_modes);
    exact += min(sectors.back().z.n, sectors.back().z.m);
  }
  int spin = swap_modes ? b.spin() : a.spin();
  for (int q = 0; q < S; q++)
    for (int i = 0; i < 4; i++) {
      int j = a.after(q, i);
      if (!a.l[q] || !a.r[j]) continue;
      for (int p = 0; p < 4; p++) {
        if (!b.r[b.after(j, p)]) continue;
        Matrix v = a.at(i, q) * b.at(p, j);
        for (auto [h, u] : t.mix[4 * i + p]) {
          Sector &s = sectors[flow(q, h / 4, spin)];
          s.z.add(s.x.idx[h / 4], s.y.idx[h % 4], v, u);
        }
      }
    }
  if (swap_modes) swap(a.id, b.id);

  if (exact <= chi) {
    for (auto &s : sectors) s.k = -1;
  } else {
    Protected left = expose(a, l), right = expose(b, r);
    int budget = chi;
    for (int q = 0; q < S; q++) {
      sectors[q].analyse(q, left, right, weight, b.spin());
      budget -= sectors[q].p.m;
    }
    if (budget < 0) throw runtime_error("rank too small");
    double floor = 1e-23;
    while (budget-- > 0) {  // largest remaining weight over all sectors
      int best = -1;
      double high = floor;
      for (int q = 0; q < S; q++) {
        double importance = sectors[q].maximum * (q == 3 ? odd_weight : 1.);
        if (importance > high) {
          high = importance;
          best = q;
        }
      }
      if (best < 0) break;
      floor = max(floor, high * 2e-15);
      sectors[best].extend();
    }
  }
  for (int q = 0; q < S; q++) {
    auto &s = sectors[q];
    auto [A, B] = s.basis();
    a.r[q] = b.l[q] = A.m;
    for (int p = 0; p < 4; p++) {
      a.at(p, a.after(q, p)) = A.sub(s.x.idx[p], s.x.dim[p], 0, A.m);
      b.at(p, q) = B.sub(0, B.n, s.y.idx[p], s.y.dim[p]);
    }
  }
}

// One layer of gates on every second pair of neighbours, starting at `first`; then turn the chain.
void sweep(vector<Tensor> &A, int first, const Gate &t, int chi, double odd_weight, double span) {
  int n = A.size();
  vector<Matrix> right(n + 1);
  right[n] = Matrix(1, 1, 1.);
  for (int i = n - 1; i >= 0; i--) right[i] = A[i].at(0) * right[i + 1];
  vector<Blocks> gram(n + 1);
  gram[n][0] = Matrix(1, 1, 1.);
  for (int i = n - 1; i >= first + 2; i--) {
    gram[i] = metric(A[i], right[i], gram[i + 1], span);
    if ((i + 1) % 2 != first) gram[i + 1] = Blocks{};
  }
  Matrix left(1, 1, 1.);
  for (int i = 0; i < n - 1; i++) {
    if (i % 2 == first) {
      apply(A[i], A[i + 1], t, !first, left, right[i + 2], chi, odd_weight, gram[i + 2]);
      gram[i + 2] = Blocks{};
    } else
      shift(A[i], A[i + 1]);
    left = A[i].at(0).dot(left, true);
  }
  reverse(A.begin(), A.end());
  for (auto &a : A) a = a.flip();
}

struct Segment {  // the modes joined by one gate of the last hopping layer, or a single end mode
  Matrix id, o[2], pair_op;
  int pos[2], s;
  Segment(Tensor &a, double v) : id(a.at(0)), s(1) {
    pos[0] = a.id;
    o[0] = a.at(3);
    for (auto &h : o[0].x) h *= v;
  }
  Segment(Tensor &a, Tensor &b, double v, const Gate &t) : s(2) {
    pos[0] = a.id;
    pos[1] = b.id;
    id = a.at(0) * b.at(0);
    pair_op = a.at(3) * b.at(3);
    for (auto &h : pair_op.x) h *= v * v;
    for (auto &h : o) h = Matrix(id.n, id.m);
    for (int k = 0; k < 16; k++)
      for (auto [h, u] : t.mix[k])
        if (h == 3 || h == 12)
          o[h == 3].add(0, 0, a.at(k / 4) * b.at(k % 4, a.after(0, k / 4)), u * v);
  }
};

// All <n_p n_q> after the last half of the hopping layer, which commutes with the pair operators.
double observe(vector<Tensor> &A, const Gate &t, double w, double *out) {
  double v = 1. / (w * w);
  int N = A.size();
  vector<Segment> blocks;
  blocks.reserve(N / 2 + 1);
  blocks.emplace_back(A.front(), v);
  for (int i = 1; i < N - 1; i += 2) blocks.emplace_back(A[i], A[i + 1], v, t);
  blocks.emplace_back(A.back(), v);
  int m = blocks.size();
  vector<Matrix> right(m + 1);
  right[m] = Matrix(1, 1, 1.);
  for (int i = m - 1; i >= 0; i--) right[i] = blocks[i].id * right[i + 1];
  double norm = right[0].x.at(0);
  Matrix left(1, 1, 1.);
  vector<int> seen;
  vector<double> z(N);
  for (int i = 0; i < m; i++) {
    auto &b = blocks[i];
    Matrix &r = right[i + 1];
    Matrix u = left.sub(0, 1, 0, left.m);
    Matrix grown(left.n + b.s, r.n);
    grown.add(0, 0, left * b.id);
    for (int j = 0; j < b.s; j++) {
      Matrix g = left * (b.o[j] * r);
      int p = b.pos[j];
      z[p] = g(0, 0) / norm;
      for (int k = 0; k < (int)seen.size(); k++)
        out[p * N + seen[k]] = out[seen[k] * N + p] = g(k + 1, 0) / norm;
      grown.add(left.n + j, 0, u * b.o[j]);
    }
    if (b.s == 2) {
      int p = b.pos[0], q = b.pos[1];
      out[p * N + q] = out[q * N + p] = (u * (b.pair_op * r))(0, 0) / norm;
    }
    for (int j = 0; j < b.s; j++) seen.push_back(b.pos[j]);
    left = move(grown);
  }
  for (int i = 0; i < N; i++)
    for (int j = 0; j < N; j++)
      out[i * N + j] = .25 * (1. + z[i] + z[j] + ((i == j) ? 1. : out[i * N + j]));
  return norm;
}

// occ: initial occupations of the 2L modes. gates: half hop, full hop, interaction (16 x 16 each).
// ranks: two caps per step. out: <n_p n_q> after every step. Returns nonzero on failure.
extern "C" int evolve(int L, int steps, const double *occ, const double *gates, double w,
                      double odd_weight, double span, const int *ranks, double *out, double *trace) {
  try {
    int N = 2 * L;
    vector<Tensor> A(N);
    for (int i = 0; i < N; i++) {
      auto &a = A[i];
      a.id = i ^ ((i / 2 + 1) % 2);  // the two spins alternate their order from site to site
      a.l = a.r = Dims{1, 0, 0, 0};
      for (int p = 0; p < 4; p++)
        for (int q = 0; q < S; q++) a.at(p, q) = Matrix(a.l[q], a.r[a.after(q, p)]);
      double v = pow(1. + w * w * w * w, .5 * ((!i) * N - 1));
      a.at(0)(0, 0) = v;
      a.at(3)(0, 0) = v * w * w * (2 * occ[a.id] - 1);
    }
    Gate half(gates), full(gates + 256), kick(gates + 512);
    for (int t = 0; t < steps; t++) {  // the last hop of a step is joined with the first of the next
      sweep(A, 1, t ? full : half, ranks[2 * t], odd_weight, span);
      sweep(A, 0, kick, ranks[2 * t + 1], odd_weight, span);
      trace[t] = observe(A, half, w, out + t * N * N);
    }
    return 0;
  } catch (const exception &e) {
    fprintf(stderr, "%s\n", e.what());
    return 1;
  }
}

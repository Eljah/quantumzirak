// Exact U(1) trajectory sampler for the four seed-10 circuits. See PHASE.md.
// Word bit k is the outcome of measurement k in chronological/qubit order.
// Configuration bit j is the value of qubit j. All amplitudes use double.
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <omp.h>
#include <random>
#include <unordered_map>
#include <vector>
using namespace std;
using Z = complex<double>;
#if LIMBS == 1
using Word = uint64_t;
#elif LIMBS == 2
using Word = __uint128_t;
#else
struct Word {
  uint64_t x[3] = {};
  Word(uint64_t n = 0) { x[0] = n; }
  Word operator<<(int k) const {
    Word y;
    y.x[k / 64] = x[0] << (k % 64);
    return y;
  }
  void operator|=(const Word &y) {
    for (int i = 0; i < 3; i++)
      x[i] |= y.x[i];
  }
  bool operator==(const Word &y) const { return equal(x, x + 3, y.x); }
  bool operator&(const Word &y) const {
    return (x[0] & y.x[0]) | (x[1] & y.x[1]) | (x[2] & y.x[2]);
  }
};
#endif
static_assert(sizeof(Word) == 8 * LIMBS);
struct Hash {
  size_t operator()(Word v) const {
    std::array<uint64_t, LIMBS> a;
    memcpy(a.data(), &v, sizeof(v));
    uint64_t h = 0;
    for (auto k : a)
      h ^= k;
    return h;
  }
};
string digits(Word v) {
  std::array<uint64_t, LIMBS> a;
  memcpy(a.data(), &v, sizeof(v));
  string s;
  do {
    __uint128_t x = 0;
    for (int i = LIMBS - 1; i >= 0; i--) {
      x = (x << 64) | a[i];
      a[i] = x / 10;
      x %= 10;
    }
    s.push_back(char('0' + x));
  } while (any_of(a.begin(), a.end(), [](uint64_t t) { return t != 0; }));
  reverse(s.begin(), s.end());
  return s;
}

constexpr int N = 1 << 18;
struct Op {
  int j, k;
  Z mat[6];
};
vector<Op> ops;
// Keep earlier streams for p=.2,.3. Larger trees at p=.4,.5 require
// dedicated seed ranges to avoid any reuse across charge sectors.
uint64_t offset(int q) {
  const int bits = ops.back().k + 1;
  return bits <= 88 ? 0 : (uint64_t(bits) * 100 + q) * 1000000;
}
struct Rec {
  Word x;
  double p;
};
struct Pair {
  int x;
  Z a;
};
struct Job {
  vector<Pair> state;
  int at, n, from;
  Word x;
};
struct Worker {
  Z v[N] = {};
  // A fixed sector has at most C(18,9)=48620 nonzero amplitudes.
  int active[50000], size = 0;
  mt19937_64 gen;
  vector<Rec> *rec;
  vector<Job> *jobs;
  bool forced;
  long long total = 0;
  void init(int q) {
    size = 0;
    for (int i = 0; i < N; i++)
      if (__builtin_popcount(i) == q)
        active[size++] = i;
    double r = 1 / sqrt(size);
    for (int i = 0; i < size; i++)
      v[active[i]] = r;
  }
  void clear() {
    for (int i = 0; i < size; i++)
      v[active[i]] = 0;
    size = 0;
  }
  void load(const vector<Pair> &s) {
    size = 0;
    for (auto &e : s) {
      active[size++] = e.x;
      v[e.x] = e.a;
    }
  }
  // A charge-preserving two-wire gate mixes only 01 and 10. Visit a
  // populated pair once. If its partner was absent, add the partner.
  void gate(const Op &op) {
    int n = size, j = op.j, m = 3 << j;
    total += n;
    const Z *a = op.mat;
    for (int i = 0; i < n; i++) {
      int x = active[i], t = x >> j & 3;
      if (t == 0) {
        v[x] *= a[0];
        continue;
      }
      if (t == 3) {
        v[x] *= a[5];
        continue;
      }
      // t=2 means |01>, t=1 means |10>
      int y = x ^ m;
      if (t == 1) {
        if (v[y] != Z(0))
          continue;
        active[size++] = y;
        v[y] = a[2] * v[x];
        v[x] *= a[4];
        continue;
      }
      Z u = v[x], w = v[y];
      if (w == Z(0))
        active[size++] = y;
      v[x] = a[1] * u + a[2] * w;
      v[y] = a[3] * u + a[4] * w;
    }
  }
  // All n records with this prefix share the same unnormalized state.
  // With forced=true, recompute P(x|other charge) by projecting specified
  // outcomes. Otherwise split the multiplicity with a binomial draw.
  void run(int at, int n, int from, Word x, bool split) {
    for (;; at++) {
      // Checkpoint at a fixed operation so task seeds do not depend on threads.
      if (split && at >= 30) {
        Job j{{}, at, n, from, x};
        j.state.reserve(size);
        for (int i = 0; i < size; i++) {
          int z = active[i];
          j.state.push_back({z, v[z]});
        }
        jobs->push_back(move(j));
        clear();
        return;
      }
      if (at == int(ops.size())) {
        double p = 0;
        for (int i = 0; i < size; i++)
          p += norm(v[active[i]]);
        for (int i = 0; i < n; i++) {
          if (forced)
            assert((*rec)[from + i].x == x);
          (*rec)[from + i] = {x, p};
        }
        clear();
        return;
      }
      auto &op = ops[at];
      if (op.k < 0) {
        gate(op);
        continue;
      }
      int j = op.j;
      Word bit = Word(1) << op.k;
      int n0 = 0;
      double p[2] = {};
      for (int i = 0; i < size; i++) {
        int z = active[i];
        p[z >> j & 1] += norm(v[z]);
      }
      if (p[0] + p[1] == 0) {
        assert(forced);
        for (int i = 0; i < n; i++)
          (*rec)[from + i].p = 0;
        clear();
        return;
      }
      if (!forced) {
        double prob = p[0] / (p[0] + p[1]);
        n0 = n == 1 ? (generate_canonical<double, 53>(gen) < prob)
                    : binomial_distribution<int>(n, prob)(gen);
      } else {
        auto b = rec->begin() + from;
        n0 =
            partition(b, b + n, [&](const Rec &r) { return !(r.x & bit); }) - b;
      }
      int keep = !n0, count = 0;
      vector<Pair> sibling;
      bool both = n0 && n0 < n;
      if (both)
        sibling.reserve(size / 2 + 1);
      for (int i = 0; i < size; i++) {
        int z = active[i];
        if ((z >> j & 1) == keep)
          active[count++] = z;
        else {
          if (both)
            sibling.push_back({z, v[z]});
          v[z] = 0;
        }
      }
      size = count;
      if (both) {
        run(at + 1, n0, from, x, split);
        load(sibling);
        from += n0;
        n -= n0;
        x |= bit;
      } else if (keep)
        x |= bit;
    }
  }
};
vector<Rec> compute(int q, int n, const vector<Rec> *tests) {
  vector<Job> jobs;
  vector<Rec> rec = tests ? *tests : vector<Rec>(n);
  auto w = new Worker;
  w->rec = &rec;
  w->jobs = &jobs;
  w->forced = tests != nullptr;
  w->gen.seed(offset(q) + 4213 + q);
  // split jobs even in forced mode
  w->init(q);
  w->run(0, n, 0, 0, true);
  assert(jobs.size() < (offset(q) ? 500000 : 10000));
  delete w;
  long long total = 0;
#pragma omp parallel reduction(+ : total)
  {
    auto z = new Worker;
    z->rec = &rec;
    z->jobs = &jobs;
    z->forced = tests != nullptr;
#pragma omp for schedule(dynamic)
    for (int k = 0; k < int(jobs.size()); k++) {
      auto &j = jobs[k];
      z->gen.seed(offset(q) + 13891 + k + 10000 * q);
      z->load(j.state);
      z->run(j.at, j.n, j.from, j.x, false);
    }
    total += z->total;
    delete z;
  }
  cerr << " updates=" << total << " jobs=" << jobs.size() << endl;
  return rec;
}
int main(int argc, char **argv) {
  if (argc != 3) {
    cerr << "Usage: sampler train_per_charge test_per_charge\n";
    return 2;
  }
  ifstream in("ops");
  char ch;
  int j;
  while (in >> ch >> j) {
    Op o{};
    o.j = j;
    o.k = -1;
    if (ch == 'm')
      in >> o.k;
    else
      for (Z &z : o.mat) {
        double r, i;
        in >> r >> i;
        z = {r, i};
      }
    ops.push_back(o);
  }
  assert(!ops.empty() && ops.back().k < 64 * LIMBS &&
         ops.back().k >= 64 * (LIMBS - 1));
  int train = stoi(argv[1]), test = stoi(argv[2]);
  vector<Rec> hold[2];
  for (int q : {9, 10}) {
    double t = omp_get_wtime();
    auto rec = compute(q, train + test, nullptr);
    cerr << "q=" << q << " elapsed=" << omp_get_wtime() - t << endl;
    mt19937_64 rng(offset(q) + 8729 + q);
    shuffle(rec.begin(), rec.end(), rng);
    ofstream out("s" + to_string(q) + ".bin", ios::binary);
    for (int i = 0; i < train; i++)
      out.write((char *)&rec[i].x, sizeof(Word));
    hold[q - 9].assign(rec.begin() + train, rec.end());
  }

  ofstream out("eval.csv");
  out << "sector,record,p9,p10\n" << setprecision(17);
  for (int q : {9, 10}) {
    double t = omp_get_wtime();
    auto &truth = hold[q - 9];
    auto other = compute(19 - q, test, &truth);
    unordered_map<Word, double, Hash> m;
    for (auto &v : other)
      m[v.x] = v.p;
    double correct = 0, posterior = 0;
    for (auto &v : truth) {
      assert(v.p > 0);
      double a = v.p, b = m.at(v.x);
      correct += a > b ? 1.0 : (a == b ? 0.5 : 0.);
      posterior += max(a, b) / (a + b);
      if (q == 10)
        swap(a, b);
      out << q << ',' << digits(v.x) << ',' << a << ',' << b << '\n';
    }
    cerr << "test q=" << q << " elapsed=" << omp_get_wtime() - t
         << " accuracy=" << correct / test << " post=" << posterior / test
         << endl;
  }
}

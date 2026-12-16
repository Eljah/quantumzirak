// Classical forced likelihoods for the *same* coherent measurement records.
// Two nonnegative transition models share every branch and active index.
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <omp.h>
#include <string>
#include <vector>
using namespace std;
struct Word {
  uint64_t d[3] = {};
  Word(const string &s) {
    for (char c : s) {
      assert(c >= '0' && c <= '9');
      __uint128_t carry = c - '0';
      for (auto &u : d) {
        auto y = __uint128_t(u) * 10 + carry;
        u = uint64_t(y);
        carry = y >> 64;
      }
      assert(!carry);
    }
  }
  bool bit(int k) const { return (d[k / 64] >> (k % 64)) & 1; }
};
struct Op {
  int j, k;
  double stay, swap;
};
struct Model {
  double e = 0, s = 0;
};
struct Cell {
  int z;
  Model m;
};
struct Job {
  int at, lo, hi;
  vector<Cell> cells;
};
vector<Op> ops;
vector<Word> record;
vector<int> perm;
vector<Job> jobs;
vector<Model> prob[2];
struct Worker {
  Model a[1 << 18];
  int active[50000], n = 0;
  void clear() {
    for (int i = 0; i < n; i++)
      a[active[i]] = {};
    n = 0;
  }
  void init(int q) {
    for (int i = 0; i < (1 << 18); i++)
      if (__builtin_popcount(i) == q)
        active[n++] = i;
    for (int i = 0; i < n; i++)
      a[active[i]] = {1. / n, 1. / n};
  }
  void load(const vector<Cell> &cells) {
    for (auto &c : cells) {
      active[n++] = c.z;
      a[c.z] = c.m;
    }
  }
  void gate(const Op &op) {
    int mask = 3 << op.j, last = n;
    for (int i = 0; i < last; i++) {
      int x = active[i], t = x >> op.j & 3;
      if (t == 0 || t == 3)
        continue;
      int y = x ^ mask;
      if (t == 1 && a[y].s != 0)
        continue;
      Model w = a[x], v = a[y];
      if (v.s == 0)
        active[n++] = y;
      double avg = .5 * (v.s + w.s);
      a[x] = {op.stay * w.e + op.swap * v.e, avg};
      a[y] = {op.stay * v.e + op.swap * w.e, avg};
    }
  }
  void recurse(int q, int at, int lo, int hi, bool split) {
    for (;; at++) {
      if (n == 0)
        return; // untouched output entries are zero
      if (split && at >= 30) {
        Job job{at, lo, hi, {}};
        job.cells.reserve(n);
        for (int i = 0; i < n; i++) {
          int x = active[i];
          job.cells.push_back({x, a[x]});
        }
        jobs.push_back(move(job));
        clear();
        return;
      }
      if (at == int(ops.size())) {
        Model total;
        for (int i = 0; i < n; i++) {
          auto w = a[active[i]];
          total.e += w.e;
          total.s += w.s;
        }
        for (int r = lo; r < hi; r++)
          prob[q - 9][perm[r]] = total;
        clear();
        return;
      }
      const auto &op = ops[at];
      if (op.k < 0) {
        gate(op);
        continue;
      }
      int mid = partition(perm.begin() + lo, perm.begin() + hi,
                          [&](int x) { return !record[x].bit(op.k); }) -
                perm.begin();
      bool both = mid > lo && mid < hi, keep = mid == lo;
      vector<Cell> sibling;
      int count = 0;
      for (int i = 0; i < n; i++) {
        int x = active[i];
        if (((x >> op.j) & 1) == keep)
          active[count++] = x;
        else {
          if (both)
            sibling.push_back({x, a[x]});
          a[x] = {};
        }
      }
      n = count;
      if (both) {
        recurse(q, at + 1, lo, mid, split);
        load(sibling);
        lo = mid;
      }
    }
  }
};
void compute(int q) {
  perm.resize(record.size());
  iota(perm.begin(), perm.end(), 0);
  prob[q - 9].resize(perm.size());
  jobs.clear();
  auto w = new Worker;
  w->init(q);
  w->recurse(q, 0, 0, perm.size(), true);
  delete w;
#pragma omp parallel
  {
    auto z = new Worker;
#pragma omp for schedule(dynamic)
    for (int i = 0; i < int(jobs.size()); i++) {
      auto &j = jobs[i];
      z->load(j.cells);
      z->recurse(q, j.at, j.lo, j.hi, false);
    }
    delete z;
  }
}
int choice(double x, double y) {
  assert(isfinite(x + y) && x + y > 0);
  return abs(x - y) <= 1e-10 * (x + y) ? 2 : int(y > x);
}
int main() {
  ifstream gates("ops");
  int j;
  char kind;
  while (gates >> kind >> j) {
    Op op{j, -1, 0, 0};
    if (kind == 'm')
      gates >> op.k;
    else {
      double z[12];
      for (auto &r : z)
        gates >> r;
      op.stay = z[2] * z[2] + z[3] * z[3];
      op.swap = z[4] * z[4] + z[5] * z[5];
      assert(abs(op.stay + op.swap - 1) < 1e-12 && op.swap > 0 && op.stay > 0);
    }
    ops.push_back(op);
  }
  assert(!ops.empty() && ops.back().k < 192);
  string line;
  ifstream csv("eval.csv");
  getline(csv, line);
  assert(line == "sector,record,p9,p10");
  while (getline(csv, line)) {
    auto i = line.find(',') + 1, j = line.find(',', i);
    record.emplace_back(line.substr(i, j - i));
  }
  assert(record.size() == 128000);
  for (int q : {9, 10})
    compute(q);
  ofstream out("erase.bin", ios::binary), sep("sep.bin", ios::binary);
  ofstream audit("likelihoods.csv");
  audit << "row,erase9,erase10,sep9,sep10\n" << setprecision(17);
  for (int i = 0; i < int(record.size()); i++) {
    auto u = prob[0][i], v = prob[1][i];
    out.put(choice(u.e, v.e));
    sep.put(choice(u.s, v.s));
    if (i % 32000 == 0)
      audit << i << ',' << u.e << ',' << v.e << ',' << u.s << ',' << v.s
            << '\n';
  }
  assert(out && sep && audit);
}

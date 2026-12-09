// Collapsed sampler for the enriched Hamming mixture model with shared centres
// (Model 1 of Leone's thesis, Algorithms 3.1-3.2), with split-merge moves.
//
// Model. Outer components: M - 1 ~ Poisson(LambdaM), weights Dirichlet(gammaM).
// Inside each outer component m: S_m - 1 ~ Poisson(LambdaS), weights
// Dirichlet(gammaS). Observation i in (m, s): independent Hamming kernels with
// centre c_m (shared by the inner components of m, uniform prior) and
// dispersions sigma_msj ~ HIG(v_j, w_j).
//
// Collapsed form. Weights, numbers of components, sigmas and centres are all
// integrated out, so the state is only the nested partition (outer clusters,
// inner groups inside each of them):
//   log p(Y, z, l) = log V_out(n, K) + sum_m [ log G(gM + N_m) - log G(gM) ]
//       + sum_m [ log V_in(N_m, K_m) + sum_{s in m} ( log G(gS + n_s) - log G(gS) ) ]
//       + sum_m sum_j log{ (1/m_j) sum_h prod_{s in m} I(v + a_sjh, w + n_s - a_sjh) / I(v, w) },
// where a_sjh counts the members of inner group s with y_ij = h. The last sum
// over h is the uniform prior on the shared centre c_mj; the ratio of I is the
// HIG marginal of one inner group (Argiento et al. 2025, Prop. 3). V_out and
// V_in are the mixture-of-finite-mixtures coefficients (Miller and Harrison 2018).
//
// Model 2 (hierarchical centres, argument tau > 0). Each inner group s has its own
// centre c_sj ~ Hamming(zeta_mj, tau) around the outer hypercentre zeta_mj ~ U{1..m_j}.
// Given zeta the inner centres are independent, so they are summed out too: in the
// formula above, for each value h of zeta, the factor R_s(h) = I(v + a_sjh, ...) / I(v, w)
// of inner group s becomes sum_t P(c = t | zeta = h) R_s(t) (function transform()).
// With tau <= 0 the kernel is a point mass at zeta and Model 1 is recovered.
//
// Moves per iteration: one Gibbs sweep over the observations (each observation
// goes to an existing inner group, a new inner group of an existing outer
// cluster, or a new outer cluster), then split-merge moves with sequential
// allocation (Jain and Neal 2004; Dahl 2005):
//   - inner moves: split an inner group or merge two inner groups of the same
//     outer cluster, moving observations;
//   - outer moves: split an outer cluster or merge two outer clusters, moving
//     whole inner groups, so that the inner partition is kept and each move
//     has an exact reverse.
// The functions log_I, log_V and the lookup tables come from hamming.h.
// [[Rcpp::plugins(cpp17)]]
#include <Rcpp.h>
#include <map>
#include <memory>
#include <numeric>
#include <tuple>
#include "hamming.h"
using namespace Rcpp;
using hamm::neg_inf;

namespace {

struct Feature {
  int m, off;
  double log_m;
  double lk0 = 0, lk1 = 0;   // Model 2: log P(c = zeta) and log P(c = h != zeta) under Hamming(zeta, tau)
  std::shared_ptr<const hamm::LogRTable> table;
  std::vector<int> y;
};

struct Context {
  int n, p, Q = 0;
  std::vector<Feature> features;
  hamm::LogVCache Vout, Vin;
  double gM, gS;
  bool flat;
  double tau;   // > 0: Model 2 (hierarchical centres); <= 0: Model 1 (shared centres)
  Context(IntegerMatrix Y, IntegerVector m, NumericVector v, NumericVector w,
          double LambdaM, double gammaM, double LambdaS, double gammaS, bool flat_, double tau_ = 0)
    : n(Y.nrow()), p(Y.ncol()),
      Vout{gammaM, LambdaM, std::vector<std::vector<double>>(Y.nrow() + 1)},
      Vin{gammaS, LambdaS, std::vector<std::vector<double>>(Y.nrow() + 1)},
      gM(gammaM), gS(gammaS), flat(flat_), tau(tau_) {
    if (m.size() != p || v.size() != p || w.size() != p) stop("m, v and w must have length p");
    std::map<std::tuple<int, double, double>, std::shared_ptr<const hamm::LogRTable>> tables;
    for (int j = 0; j < p; ++j) {
      auto& t = tables[{m[j], v[j], w[j]}];
      if (!t) t = std::make_shared<hamm::LogRTable>(m[j], v[j], w[j], std::max(1, n));
      Feature f{m[j], Q, std::log(double(m[j])), 0, 0, t, std::vector<int>(n)};
      if (tau > 0) {   // Hamming(zeta, tau): P(c = zeta) = 1 / (1 + (m - 1) e^{-1/tau})
        f.lk0 = -std::log1p((m[j] - 1) * std::exp(-1 / tau));
        f.lk1 = -1 / tau + f.lk0;
      }
      for (int i = 0; i < n; ++i) {
        if (Y(i, j) < 1 || Y(i, j) > m[j]) stop("Y outside 1..m");
        f.y[i] = Y(i, j) - 1;
      }
      features.push_back(std::move(f));
      Q += m[j];
    }
  }
};

struct Group {   // inner group
  bool alive = false;
  int outer = -1, size = 0;
  std::vector<int> cnt;      // a_sjh, indexed by category q = off_j + h
  std::vector<double> r;     // log I(v + a, w + size - a) - log I(v, w)
  std::vector<double> t;     // r transformed by the inner-centre prior (equal to r in Model 1)
};

struct Outer {   // outer cluster
  bool alive = false;
  int size = 0, ngroups = 0;
  std::vector<double> S;     // sum of t over its inner groups
  std::vector<double> marg;  // per feature: logsumexp_h S - log m_j
  double margsum = 0;
};

double uniform() { return R::unif_rand(); }

class State {
 public:
  Context* c;
  std::vector<int> grp;
  std::vector<Group> G;
  std::vector<Outer> O;
  int assigned = 0, K = 0, Gtot = 0;
  std::vector<double> buf, rbuf, tbuf;

  State(Context* ctx, IntegerVector z, IntegerVector l) : c(ctx), grp(ctx->n, -1) {
    buf.resize(64); rbuf.resize(64); tbuf.resize(64);
    std::map<int, int> outer_of;
    std::map<std::pair<int, int>, int> group_of;
    for (int i = 0; i < c->n; ++i) {
      auto it = outer_of.find(z[i]);
      int o = it == outer_of.end() ? (outer_of[z[i]] = new_outer()) : it->second;
      auto key = std::make_pair(z[i], l[i]);
      auto jt = group_of.find(key);
      int g = jt == group_of.end() ? (group_of[key] = new_group(o)) : jt->second;
      add(i, g);
    }
  }

  // Model 2: the inner centre c_s ~ Hamming(zeta, tau) is summed out, so for each value
  // zeta of the outer hypercentre  t(zeta) = log sum_h P(c = h | zeta) exp(r(h)).
  // Model 1 (tau <= 0): every inner centre equals zeta and t = r.
  void transform(const Feature& f, const double* r, double* t) const {
    if (c->tau <= 0) { for (int h = 0; h < f.m; ++h) t[h] = r[h]; return; }
    for (int z = 0; z < f.m; ++z) {
      double others = -INFINITY;
      for (int h = 0; h < f.m; ++h) if (h != z) others = hamm::logaddexp(others, r[h]);
      t[z] = hamm::logaddexp(f.lk0 + r[z], f.lk1 + others);
    }
  }

  int new_outer() {
    int o = -1;
    for (size_t k = 0; k < O.size(); ++k) if (!O[k].alive) { o = k; break; }
    if (o < 0) { o = O.size(); O.emplace_back(); }
    Outer& X = O[o];
    X.alive = true; X.size = 0; X.ngroups = 0;
    X.S.assign(c->Q, 0.0); X.marg.assign(c->p, 0.0); X.margsum = 0;
    for (int j = 0; j < c->p; ++j) X.marg[j] = 0.0;  // logsumexp of zeros minus log m = 0
    ++K;
    return o;
  }

  int new_group(int o) {
    int g = -1;
    for (size_t k = 0; k < G.size(); ++k) if (!G[k].alive) { g = k; break; }
    if (g < 0) { g = G.size(); G.emplace_back(); }
    Group& X = G[g];
    X.alive = true; X.outer = o; X.size = 0;
    X.cnt.assign(c->Q, 0); X.r.assign(c->Q, 0.0); X.t.assign(c->Q, 0.0);  // table(0, 0) = 0, and t = 0
    O[o].ngroups++;
    ++Gtot;
    return g;
  }

  void recompute_marg(int o) {
    Outer& X = O[o];
    X.margsum = 0;
    if (c->flat) { std::fill(X.marg.begin(), X.marg.end(), 0.0); return; }
    for (int j = 0; j < c->p; ++j) {
      const Feature& f = c->features[j];
      X.marg[j] = hamm::logsumexp(X.S.data() + f.off, f.m) - f.log_m;
      X.margsum += X.marg[j];
    }
  }

  // change the size of group g by delta (+1 or -1) for observation i
  void change(int i, int g, int delta) {
    Group& X = G[g];
    Outer& Y = O[X.outer];
    for (int j = 0; j < c->p; ++j) {
      const Feature& f = c->features[j];
      for (int h = 0; h < f.m; ++h) {
        const int q = f.off + h;
        const int a = X.cnt[q] + (h == f.y[i] ? delta : 0);
        X.r[q] = (*f.table)(X.size + delta, a);
        X.cnt[q] = a;
      }
      if ((int)tbuf.size() < f.m) tbuf.resize(f.m);
      transform(f, X.r.data() + f.off, tbuf.data());
      for (int h = 0; h < f.m; ++h) {
        const int q = f.off + h;
        Y.S[q] += tbuf[h] - X.t[q];
        X.t[q] = tbuf[h];
      }
    }
    X.size += delta;
    Y.size += delta;
    assigned += delta;
    recompute_marg(X.outer);
  }

  void add(int i, int g) { change(i, g, +1); grp[i] = g; }

  void remove(int i) {
    const int g = grp[i];
    change(i, g, -1);
    grp[i] = -1;
    if (G[g].size == 0) kill_group(g);
  }

  void kill_group(int g) {
    const int o = G[g].outer;
    G[g].alive = false;
    --Gtot;
    if (o >= 0) {
      O[o].ngroups--;
      if (O[o].ngroups == 0) { O[o].alive = false; --K; }
    }
  }

  // detach group g from its outer cluster (used inside outer split-merge moves)
  void detach(int g) {
    const int o = G[g].outer;
    Outer& Y = O[o];
    for (int q = 0; q < c->Q; ++q) Y.S[q] -= G[g].t[q];
    Y.size -= G[g].size; Y.ngroups--;
    G[g].outer = -1;
    if (Y.ngroups == 0) { Y.alive = false; --K; } else recompute_marg(o);
  }

  void attach(int g, int o) {
    Outer& Y = O[o];
    for (int q = 0; q < c->Q; ++q) Y.S[q] += G[g].t[q];
    Y.size += G[g].size; Y.ngroups++;
    G[g].outer = o;
    recompute_marg(o);
  }

  // log-likelihood change of outer o if observation i joined group g of o (g < 0: new group)
  double dlik_obs(int i, int o, int g) {
    if (c->flat) return 0.0;
    const Outer& Y = O[o];
    double tot = 0;
    for (int j = 0; j < c->p; ++j) {
      const Feature& f = c->features[j];
      if ((int)buf.size() < f.m) { buf.resize(f.m); rbuf.resize(f.m); tbuf.resize(f.m); }
      // r of the group with observation i added, then its transform t
      for (int h = 0; h < f.m; ++h) {
        const int d = (h == f.y[i]);
        rbuf[h] = g >= 0 ? (*f.table)(G[g].size + 1, G[g].cnt[f.off + h] + d) : (*f.table)(1, d);
      }
      transform(f, rbuf.data(), tbuf.data());
      for (int h = 0; h < f.m; ++h) {
        const int q = f.off + h;
        buf[h] = Y.S[q] - (g >= 0 ? G[g].t[q] : 0.0) + tbuf[h];
      }
      tot += hamm::logsumexp(buf.data(), f.m) - f.log_m;
    }
    return tot - Y.margsum;
  }

  // log-likelihood of observation i alone in a new outer cluster
  double lik_alone(int i) {
    if (c->flat) return 0.0;
    double tot = 0;
    for (int j = 0; j < c->p; ++j) {
      const Feature& f = c->features[j];
      if ((int)buf.size() < f.m) { buf.resize(f.m); rbuf.resize(f.m); }
      for (int h = 0; h < f.m; ++h) rbuf[h] = (*f.table)(1, h == f.y[i]);
      transform(f, rbuf.data(), buf.data());
      tot += hamm::logsumexp(buf.data(), f.m) - f.log_m;
    }
    return tot;
  }

  // score of outer cluster o without the outer V term:
  // log G(gM + N) + log V_in(N, K_m) + sum of its likelihood marginals
  double outer_part(int N, int k, double margsum) {
    return std::lgamma(c->gM + N) + c->Vin(N, k) + margsum;
  }

  // change of that score if group g were attached to o
  double dscore_attach(int g, int o) {
    const Outer& Y = O[o];
    double ms = 0;
    if (!c->flat) {
      for (int j = 0; j < c->p; ++j) {
        const Feature& f = c->features[j];
        if ((int)buf.size() < f.m) buf.resize(f.m);
        for (int h = 0; h < f.m; ++h) buf[h] = Y.S[f.off + h] + G[g].t[f.off + h];
        ms += hamm::logsumexp(buf.data(), f.m) - f.log_m;
      }
    }
    return outer_part(Y.size + G[g].size, Y.ngroups + 1, ms) - outer_part(Y.size, Y.ngroups, Y.margsum);
  }

  double log_joint() {
    double s = c->Vout(assigned, K);
    for (const Outer& Y : O) {
      if (!Y.alive) continue;
      s += std::lgamma(c->gM + Y.size) - std::lgamma(c->gM) + c->Vin(Y.size, Y.ngroups) + Y.margsum;
    }
    for (const Group& X : G) if (X.alive) s += std::lgamma(c->gS + X.size) - std::lgamma(c->gS);
    return s;
  }

  // rebuild r and S from the counts to remove rounding drift
  void refresh() {
    for (Outer& Y : O) if (Y.alive) std::fill(Y.S.begin(), Y.S.end(), 0.0);
    for (Group& X : G) {
      if (!X.alive) continue;
      for (int j = 0; j < c->p; ++j) {
        const Feature& f = c->features[j];
        for (int h = 0; h < f.m; ++h) X.r[f.off + h] = (*f.table)(X.size, X.cnt[f.off + h]);
        transform(f, X.r.data() + f.off, X.t.data() + f.off);
        for (int h = 0; h < f.m; ++h) O[X.outer].S[f.off + h] += X.t[f.off + h];
      }
    }
    for (size_t o = 0; o < O.size(); ++o) if (O[o].alive) recompute_marg(o);
  }

  // ---------------- Gibbs sweep ----------------
  void gibbs(std::vector<int>& order) {
    std::vector<double> score;
    std::vector<int> kind, target;  // kind 0: existing group, 1: new group in outer, 2: new outer
    for (int idx = c->n - 1; idx > 0; --idx) std::swap(order[idx], order[(int)(uniform() * (idx + 1))]);
    for (int i : order) {
      remove(i);
      score.clear(); kind.clear(); target.clear();
      const double vout_same = c->Vout(assigned + 1, K) - c->Vout(assigned, K);
      for (size_t g = 0; g < G.size(); ++g) {
        if (!G[g].alive) continue;
        const Outer& Y = O[G[g].outer];
        score.push_back(vout_same + std::log(c->gM + Y.size) + c->Vin(Y.size + 1, Y.ngroups) -
                        c->Vin(Y.size, Y.ngroups) + std::log(c->gS + G[g].size) +
                        dlik_obs(i, G[g].outer, g));
        kind.push_back(0); target.push_back(g);
      }
      for (size_t o = 0; o < O.size(); ++o) {
        if (!O[o].alive) continue;
        const Outer& Y = O[o];
        score.push_back(vout_same + std::log(c->gM + Y.size) + c->Vin(Y.size + 1, Y.ngroups + 1) -
                        c->Vin(Y.size, Y.ngroups) + std::log(c->gS) + dlik_obs(i, o, -1));
        kind.push_back(1); target.push_back(o);
      }
      score.push_back(c->Vout(assigned + 1, K + 1) - c->Vout(assigned, K) + std::log(c->gM) +
                      c->Vin(1, 1) + std::log(c->gS) + lik_alone(i));
      kind.push_back(2); target.push_back(-1);
      const int pick = categorical(score);
      if (kind[pick] == 0) add(i, target[pick]);
      else if (kind[pick] == 1) add(i, new_group(target[pick]));
      else add(i, new_group(new_outer()));
    }
  }

  static int categorical(const std::vector<double>& s) {
    double mx = *std::max_element(s.begin(), s.end());
    double tot = 0;
    for (double x : s) tot += std::exp(x - mx);
    double u = uniform() * tot;
    for (size_t k = 0; k < s.size(); ++k) { u -= std::exp(s[k] - mx); if (u <= 0) return k; }
    return s.size() - 1;
  }

  // ---------------- inner split-merge ----------------
  // returns 0 nothing, 1 split proposed, 2 split accepted, 3 merge proposed, 4 merge accepted
  int inner_sm() {
    const int i = (int)(uniform() * c->n);
    const int o = G[grp[i]].outer;
    std::vector<int> mem;
    for (int u = 0; u < c->n; ++u) if (u != i && G[grp[u]].outer == o) mem.push_back(u);
    if (mem.empty()) return 0;
    const int j = mem[(int)(uniform() * mem.size())];
    const int gi = grp[i], gj = grp[j];
    std::vector<int> rows;
    for (int u : mem) if (u != j && (grp[u] == gi || grp[u] == gj)) rows.push_back(u);
    for (int k = (int)rows.size() - 1; k > 0; --k) std::swap(rows[k], rows[(int)(uniform() * (k + 1))]);
    const double before = log_joint();
    State save = *this;
    double logq = 0;
    if (gi == gj) {  // split
      for (int u : rows) remove(u);
      remove(j);
      const int b = new_group(o);
      add(j, b);
      for (int u : rows) {
        const double sa = std::log((double)G[gi].size) + dlik_obs(u, o, gi);
        const double sb = std::log((double)G[b].size) + dlik_obs(u, o, b);
        const double lse = hamm::logaddexp(sa, sb);
        if (std::log(uniform()) < sa - lse) { add(u, gi); logq += sa - lse; }
        else { add(u, b); logq += sb - lse; }
      }
      const double after = log_joint();
      if (std::log(uniform()) < after - before - logq) return 2;
      *this = save; return 1;
    } else {         // merge: replay the reverse split to get its proposal probability
      std::vector<int> orig(rows.size());
      for (size_t k = 0; k < rows.size(); ++k) orig[k] = grp[rows[k]];
      for (int u : rows) remove(u);
      for (size_t k = 0; k < rows.size(); ++k) {
        const int u = rows[k];
        const double sa = std::log((double)G[gi].size) + dlik_obs(u, o, gi);
        const double sb = std::log((double)G[gj].size) + dlik_obs(u, o, gj);
        const double lse = hamm::logaddexp(sa, sb);
        logq += (orig[k] == gi ? sa : sb) - lse;
        add(u, orig[k]);
      }
      // merge gj into gi
      std::vector<int> moving;
      for (int u = 0; u < c->n; ++u) if (grp[u] == gj) moving.push_back(u);
      for (int u : moving) { remove(u); add(u, gi); }
      const double after = log_joint();
      if (std::log(uniform()) < after - before + logq) return 4;
      *this = save; return 3;
    }
  }

  // ---------------- outer split-merge (moves whole inner groups) ----------------
  int outer_sm() {
    const int i = (int)(uniform() * c->n);
    int j = (int)(uniform() * (c->n - 1));
    if (j >= i) ++j;
    const int gi = grp[i], gj = grp[j];
    if (gi == gj) return 0;
    const int oi = G[gi].outer, oj = G[gj].outer;
    std::vector<int> hs;
    for (size_t g = 0; g < G.size(); ++g)
      if (G[g].alive && (int)g != gi && (int)g != gj && (G[g].outer == oi || G[g].outer == oj)) hs.push_back(g);
    for (int k = (int)hs.size() - 1; k > 0; --k) std::swap(hs[k], hs[(int)(uniform() * (k + 1))]);
    const double before = log_joint();
    State save = *this;
    double logq = 0;
    if (oi == oj) {  // split oi: gi stays in A = oi, gj starts B
      for (int h : hs) detach(h);
      detach(gj);
      const int b = new_outer();
      attach(gj, b);
      for (int h : hs) {
        const double sa = dscore_attach(h, oi), sb = dscore_attach(h, b);
        const double lse = hamm::logaddexp(sa, sb);
        if (std::log(uniform()) < sa - lse) { attach(h, oi); logq += sa - lse; }
        else { attach(h, b); logq += sb - lse; }
      }
      const double after = log_joint();
      if (std::log(uniform()) < after - before - logq) return 2;
      *this = save; return 1;
    } else {         // merge oj into oi, replaying the reverse split
      std::vector<int> orig(hs.size());
      for (size_t k = 0; k < hs.size(); ++k) orig[k] = G[hs[k]].outer;
      for (int h : hs) detach(h);
      for (size_t k = 0; k < hs.size(); ++k) {
        const double sa = dscore_attach(hs[k], oi), sb = dscore_attach(hs[k], oj);
        const double lse = hamm::logaddexp(sa, sb);
        logq += (orig[k] == oi ? sa : sb) - lse;
        attach(hs[k], orig[k]);
      }
      std::vector<int> moving;
      for (size_t g = 0; g < G.size(); ++g) if (G[g].alive && G[g].outer == oj) moving.push_back(g);
      for (int g : moving) { detach(g); attach(g, oi); }
      const double after = log_joint();
      if (std::log(uniform()) < after - before + logq) return 4;
      *this = save; return 3;
    }
  }

  // canonical outer labels (1, 2, ... by first appearance) and inner labels within each outer
  void labels(IntegerMatrix::Row zr, IntegerMatrix::Row lr) {
    std::vector<int> co(O.size(), 0), cg(G.size(), 0), nextg(O.size(), 1);
    int next = 1;
    for (int i = 0; i < c->n; ++i) {
      const int g = grp[i], o = G[g].outer;
      if (!co[o]) co[o] = next++;
      if (!cg[g]) cg[g] = nextg[o]++;
      zr[i] = co[o]; lr[i] = cg[g];
    }
  }
};

}  // namespace

// [[Rcpp::export]]
List ehamm_collapsed(IntegerMatrix Y, IntegerVector m, NumericVector v, NumericVector w,
                     double LambdaM, double gammaM, double LambdaS, double gammaS,
                     IntegerVector z_init, IntegerVector l_init, int n_iter, int burnin,
                     int thin = 1, int n_sm_inner = 3, int n_sm_outer = 3,
                     bool flat_likelihood = false, bool keep_inner = false, double tau = 0) {
  Context ctx(Y, m, v, w, LambdaM, gammaM, LambdaS, gammaS, flat_likelihood, tau);
  State st(&ctx, z_init, l_init);
  std::vector<int> order(ctx.n);
  std::iota(order.begin(), order.end(), 0);
  const int saved = n_iter > burnin ? 1 + (n_iter - burnin - 1) / thin : 0;
  IntegerMatrix Z(saved, ctx.n), L(keep_inner ? saved : 1, ctx.n);
  IntegerVector Kout(saved), Gin(saved);
  NumericVector lp(saved);
  IntegerVector acc(8);  // inner split prop/acc, inner merge prop/acc, outer split prop/acc, outer merge prop/acc
  IntegerMatrix Lbuf(1, ctx.n);
  for (int it = 0; it < n_iter; ++it) {
    st.gibbs(order);
    for (int k = 0; k < n_sm_inner; ++k) {
      const int r = st.inner_sm();
      if (r == 1 || r == 2) { acc[0]++; if (r == 2) acc[1]++; }
      if (r == 3 || r == 4) { acc[2]++; if (r == 4) acc[3]++; }
    }
    for (int k = 0; k < n_sm_outer; ++k) {
      const int r = st.outer_sm();
      if (r == 1 || r == 2) { acc[4]++; if (r == 2) acc[5]++; }
      if (r == 3 || r == 4) { acc[6]++; if (r == 4) acc[7]++; }
    }
    st.refresh();
    if (it >= burnin && (it - burnin) % thin == 0) {
      const int row = (it - burnin) / thin;
      st.labels(Z(row, _), keep_inner ? L(row, _) : Lbuf(0, _));
      Kout[row] = st.K; Gin[row] = st.Gtot; lp[row] = st.log_joint();
    }
    if ((it & 15) == 0) checkUserInterrupt();
  }
  IntegerMatrix zl(2, ctx.n);
  st.labels(zl(0, _), zl(1, _));
  return List::create(_["z"] = Z, _["l"] = L, _["K"] = Kout, _["G"] = Gin, _["logpost"] = lp,
                      _["accept"] = acc, _["z_last"] = zl(0, _), _["l_last"] = zl(1, _));
}

// [[Rcpp::export]]
NumericVector ehamm_log_joint(IntegerMatrix Y, IntegerVector m, NumericVector v, NumericVector w,
                              double LambdaM, double gammaM, double LambdaS, double gammaS,
                              IntegerMatrix Z, IntegerMatrix L, double tau = 0) {
  Context ctx(Y, m, v, w, LambdaM, gammaM, LambdaS, gammaS, false, tau);
  NumericVector out(Z.nrow());
  for (int r = 0; r < Z.nrow(); ++r) {
    State st(&ctx, Z(r, _), L(r, _));
    out[r] = st.log_joint();
  }
  return out;
}

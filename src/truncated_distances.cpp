// Truncated all-pairs shortest paths.
//
// For every source vertex, run Dijkstra but never relax past `radius`. The
// search from s therefore touches only the ball B(s, radius), so the total
// cost is O(sum_s |B(s)| log |B(s)|) instead of O(n (n + m) log n), and the
// output holds only the pairs with d(s, t) < radius.

#include <Rcpp.h>
#include <functional>
#include <limits>
#include <queue>
#include <utility>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

using namespace Rcpp;

namespace {

struct Ball {
  std::vector<int> from;
  std::vector<int> to;
  std::vector<double> dist;
  std::vector<int> count;  // used when count_only
};

// One bounded Dijkstra. `dist` must be all-infinity on entry and is restored
// to all-infinity on exit by walking `touched`.
inline void bounded_dijkstra(int s, const int* p, const int* adj,
                             const double* len, double radius,
                             std::vector<double>& dist,
                             std::vector<int>& touched) {
  typedef std::pair<double, int> Item;
  std::priority_queue<Item, std::vector<Item>, std::greater<Item> > heap;
  touched.clear();
  dist[s] = 0.0;
  touched.push_back(s);
  heap.push(Item(0.0, s));
  while (!heap.empty()) {
    Item top = heap.top();
    heap.pop();
    const double d = top.first;
    const int v = top.second;
    if (d > dist[v]) continue;  // stale heap entry
    for (int e = p[v]; e < p[v + 1]; ++e) {
      const int w = adj[e];
      const double nd = d + len[e];
      if (nd < radius && nd < dist[w]) {
        if (dist[w] == std::numeric_limits<double>::infinity()) {
          touched.push_back(w);
        }
        dist[w] = nd;
        heap.push(Item(nd, w));
      }
    }
  }
}

}  // namespace

// [[Rcpp::export(name = ".truncated_distances_cpp")]]
List truncated_distances_cpp(const IntegerVector& p, const IntegerVector& adj,
                             const NumericVector& len, int n, double radius,
                             const IntegerVector& sources, bool count_only,
                             int n_threads) {
  // Raw pointers only inside the parallel region: no R API calls there.
  const int* pp = p.begin();
  const int* padj = adj.begin();
  const double* plen = len.begin();
  const int* psrc = sources.begin();
  const int n_src = sources.size();

  int threads = 1;
#ifdef _OPENMP
  threads = n_threads > 0 ? n_threads : 1;
  if (threads > omp_get_max_threads()) threads = omp_get_max_threads();
#endif

  std::vector<Ball> balls(threads);
  std::vector<int> counts(count_only ? n_src : 0, 0);

#ifdef _OPENMP
#pragma omp parallel num_threads(threads)
#endif
  {
    int tid = 0;
#ifdef _OPENMP
    tid = omp_get_thread_num();
#endif
    Ball& out = balls[tid];
    std::vector<double> dist(n, std::numeric_limits<double>::infinity());
    std::vector<int> touched;

#ifdef _OPENMP
#pragma omp for schedule(dynamic, 64)
#endif
    for (int k = 0; k < n_src; ++k) {
      const int s = psrc[k];
      bounded_dijkstra(s, pp, padj, plen, radius, dist, touched);
      if (count_only) {
        counts[k] = static_cast<int>(touched.size()) - 1;
      } else {
        for (std::size_t t = 0; t < touched.size(); ++t) {
          const int w = touched[t];
          if (w > s) {  // each unordered pair once
            out.from.push_back(s);
            out.to.push_back(w);
            out.dist.push_back(dist[w]);
          }
        }
      }
      for (std::size_t t = 0; t < touched.size(); ++t) {
        dist[touched[t]] = std::numeric_limits<double>::infinity();
      }
    }
  }

  if (count_only) {
    return List::create(_["count"] = IntegerVector(counts.begin(),
                                                   counts.end()));
  }

  R_xlen_t total = 0;
  for (int t = 0; t < threads; ++t) total += balls[t].from.size();
  if (total > std::numeric_limits<int>::max()) {
    stop("More than 2^31 - 1 near pairs. Use a smaller `max_dist`.");
  }
  IntegerVector from(total), to(total);
  NumericVector d(total);
  R_xlen_t pos = 0;
  for (int t = 0; t < threads; ++t) {
    const Ball& b = balls[t];
    for (std::size_t k = 0; k < b.from.size(); ++k, ++pos) {
      from[pos] = b.from[k] + 1;  // 1-based for R
      to[pos] = b.to[k] + 1;
      d[pos] = b.dist[k];
    }
  }
  return List::create(_["i"] = from, _["j"] = to, _["d"] = d,
                      _["threads"] = threads);
}

// [[Rcpp::export(name = ".has_openmp_cpp")]]
bool has_openmp_cpp() {
#ifdef _OPENMP
  return true;
#else
  return false;
#endif
}

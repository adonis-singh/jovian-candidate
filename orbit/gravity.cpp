#include <algorithm>
#include <cmath>
struct Vec {
  double x, y, z;
  Vec operator+(Vec b) const { return {x + b.x, y + b.y, z + b.z}; }
  Vec operator-(Vec b) const { return {x - b.x, y - b.y, z - b.z}; }
  Vec operator*(double m) const { return {x * m, y * m, z * m}; }
  double square() const { return x * x + y * y + z * z; }
  Vec gravity(double mu) const {
    double s = square();
    return *this * (mu / (s * sqrt(s)));
  }
};
struct State {
  Vec p, v;
  State operator+(State b) const { return {p + b.p, v + b.v}; }
  State operator*(double m) const { return {p * m, v * m}; }
};
constexpr double scale =
    86400. * 86400. / 149597870.7 / 149597870.7 / 149597870.7;
constexpr double jupiter = 126712764.1 * scale, sun = 132712440041.3 * scale,
                 saturn = 37940584.84 * scale;
struct Perturbers {
  Vec s, b;
  Perturbers operator+(Perturbers o) const { return {s + o.s, b + o.b}; }
  Perturbers operator*(double l) const { return {s * l, b * l}; }
  State slope(State a) const {
    auto f = a.p.gravity(-jupiter) + (s - a.p).gravity(sun) - s.gravity(sun) +
             (b - a.p).gravity(saturn) - b.gravity(saturn);
    return {a.v, f};
  }
};
Perturbers external(const Perturbers *table, double t) {
  int i = floor(t);
  return table[i] * (i + 1 - t) + table[i + 1] * (t - i);
}
State step(State x, double t, double h, const Perturbers *table) {
  auto b = external(table, t + h * .5);
  auto k1 = external(table, t).slope(x);
  auto k2 = b.slope(x + k1 * (h * .5));
  auto k3 = b.slope(x + k2 * (h * .5));
  auto k4 = external(table, t + h).slope(x + k3 * h);
  return x + (k1 + k2 * 2 + k3 * 2 + k4) * (h / 6);
}
extern "C" void propagate(const State *x, int n, double t0, const double *t,
                          int m, double size, const Perturbers *table,
                          State *result) {
  // One trajectory per input, evaluate target epochs sorted by increasing
  // distance on each side.
  int first = std::lower_bound(t, t + m, t0) - t;
  for (int k = 0; k < n; k++) {
    for (int dir : {-1, 1}) {
      auto a = x[k];
      double now = t0;
      for (int j = dir > 0 ? first : first - 1; j >= 0 && j < m; j += dir) {
        while ((t[j] - now) * dir > size) {
          a = step(a, now, dir * size, table);
          now += dir * size;
        }
        result[m * k + j] = step(a, now, t[j] - now, table);
      }
    }
  }
}

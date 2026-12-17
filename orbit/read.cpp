// Decode fixed-width MPC records from stdin. Save nightly groups and their
// original line offsets.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <vector>

struct Obs {
  double t, ra, dec;
  float mag;
  int line;
  char tag[15], band;
};
struct Night {
  double t, ra, dec;
  float mag, span, vx, vy, rms;
  int start, n;
  char station[4];
};
constexpr double rad = M_PI / 180, arc = 3600 / rad;
double number(const char *s, int width) {
  char field[16] = {};
  memcpy(field, s, width);
  return atof(field);
}
double day(int y, int m, double d) {
  if (m < 3) {
    m += 12;
    --y;
  }
  return int(365.25 * (y + 4716)) + int(30.6001 * (m + 1)) + d + 2 - y / 100 +
         y / 400 - 1524.5;
}
int main() {
  std::vector<Obs> obs;
  obs.reserve(9200000);
  int line = 0;
  for (char s[200]; fgets(s, sizeof s, stdin);) {
    ++line;
    if (!strchr("CB A", s[14]) || strlen(s) < 80)
      continue;
    Obs o{};
    int year = number(s + 15, 4);
    if (year < 1990)
      continue;
    o.t = day(year, number(s + 20, 2), number(s + 23, 9));
    o.ra = (number(s + 32, 2) + number(s + 35, 2) / 60 +
            number(s + 38, 6) / 3600) *
           15 * rad;
    o.dec = (number(s + 45, 2) + number(s + 48, 2) / 60 +
             number(s + 51, 5) / 3600) *
            (s[44] == '-' ? -rad : rad);
    o.mag = number(s + 65, 5);
    o.band = s[70];
    o.line = line;
    memcpy(o.tag, s, 12);
    memcpy(o.tag + 12, s + 77, 3);
    obs.push_back(o);
  }
  std::sort(obs.begin(), obs.end(), [](const Obs &a, const Obs &b) {
    int c = memcmp(&a.tag, &b.tag, 15);
    return c ? c < 0 : a.t < b.t;
  });
  FILE *f = fopen("cache/obs.bin", "wb");
  fwrite(obs.data(), sizeof(Obs), obs.size(), f);
  fclose(f);
  f = fopen("cache/night.bin", "wb");
  int count = 0;
  for (int i = 0, k; i < int(obs.size()); i = k) {
    auto &a = obs[i];
    k = i + 1;
    while (k < int(obs.size()) && !memcmp(a.tag, obs[k].tag, 15) &&
           obs[k].t - a.t <= 0.6)
      ++k;
    if (k - i < 2 || a.t == obs[k - 1].t)
      continue;
    Night r{};
    r.start = i;
    r.n = k - i;
    memcpy(r.station, a.tag + 12, 3);
    double mag = 0;
    int nm = 0;
    for (int j = i; j < k; j++) {
      auto &o = obs[j];
      r.t += o.t;
      r.ra += remainder(o.ra - a.ra, 2 * M_PI);
      r.dec += o.dec;
      if (o.mag > 0) {
        mag += o.mag;
        ++nm;
      }
    }
    r.t /= r.n;
    r.ra = r.ra / r.n + a.ra;
    r.dec /= r.n;
    r.mag = nm ? mag / nm : NAN;
    r.span = (obs[k - 1].t - a.t) * 24;
    double tt = 0, tx = 0, ty = 0, ss = 0;
    for (int j = i; j < k; j++) {
      auto &o = obs[j];
      double t = (o.t - r.t) * 24,
             x = remainder(o.ra - r.ra, 2 * M_PI) * arc * cos(r.dec),
             y = (o.dec - r.dec) * arc;
      tt += t * t;
      tx += t * x;
      ty += t * y;
      ss += x * x + y * y;
    }
    r.vx = tx / tt;
    r.vy = ty / tt;
    r.rms = sqrt(std::max(0., ss - (tx * tx + ty * ty) / tt) / r.n);
    fwrite(&r, sizeof r, 1, f);
    count++;
  }
  fclose(f);
  printf("%d input lines, %zu observations, %d tracks; record sizes %zu %zu\n",
         line, obs.size(), count, sizeof(Obs), sizeof(Night));
}

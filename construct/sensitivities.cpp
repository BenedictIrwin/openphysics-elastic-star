#include <algorithm>
#include <array>
#include <cmath>
#include <cstring>
constexpr int q = 23;
using V = std::array<double, q>;
struct D {
  double f;
  V j{};
  D(double x = 0) : f(x) {}
};
inline D operator+(const D &x, const D &y) {
  D z(x.f + y.f);
  for (int i = 0; i < q; i++)
    z.j[i] = x.j[i] + y.j[i];
  return z;
}
inline D operator-(const D &x, const D &y) {
  D z(x.f - y.f);
  for (int i = 0; i < q; i++)
    z.j[i] = x.j[i] - y.j[i];
  return z;
}
inline D operator*(const D &x, const D &y) {
  D z(x.f * y.f);
  for (int i = 0; i < q; i++)
    z.j[i] = x.j[i] * y.f + y.j[i] * x.f;
  return z;
}
inline D operator/(const D &x, const D &y) {
  double inv = 1 / y.f;
  D z(x.f * inv);
  for (int i = 0; i < q; i++)
    z.j[i] = (x.j[i] - z.f * y.j[i]) * inv;
  return z;
}
inline D scale(double x, const D &y) {
  D z(x * y.f);
  for (int i = 0; i < q; i++)
    z.j[i] = x * y.j[i];
  return z;
}
inline D expd(const D &x) {
  D z = scale(std::exp(x.f), x);
  z.f = std::exp(x.f);
  return z;
}
inline D sqrtd(const D &x) {
  double r = std::sqrt(x.f);
  D z = scale(.5 / r, x);
  z.f = r;
  return z;
}
inline D pow23(const D &x) {
  double s = std::cbrt(x.f), p = s * s;
  D z = scale(p * (2. / 3) / x.f, x);
  z.f = p;
  return z;
}
using Y = std::array<D, 6>;
struct Model {
  const double *B;
  double a[28][14];
  Model(const double *b, const double *x) : B(b) {
    for (int i = 0; i < 28; i++)
      for (int j = 0; j < 14; j++) {
        const double *row = B + (i * 14 + j) * 23;
        a[i][j] = row[0];
        for (int l = 1; l < 23; l++)
          a[i][j] += row[l] * x[l - 1];
      }
  }
  void law(const D &U, const D &V, D *out, int F) {
    double xu[7] = {1}, xv[7] = {1};
    double u = U.f - 1, v = V.f - 1;
    for (int i = 1; i <= 6; i++) {
      xu[i] = u * xu[i - 1];
      xv[i] = v * xv[i - 1];
    }
    double du[14] = {}, dv[14] = {};
    int k = 0;
    for (int i = 0; i <= 6; i++)
      for (int j = 0; i + j <= 6; j++, k++) {
        double h = xu[i] * xv[j], hd = i ? i * xu[i - 1] * xv[j] : 0,
               hv = j ? j * xu[i] * xv[j - 1] : 0;
        for (int l = 0; l < F; l++) {
          double c = a[k][l];
          out[l].f += h * c;
          du[l] += hd * c;
          dv[l] += hv * c;
          const double *b = B + (k * 14 + l) * 23 + 1;
          for (int p = 0; p < 22; p++)
            out[l].j[p] += h * b[p];
        }
      }
    for (int l = 0; l < F; l++)
      for (int p = 0; p < q; p++)
        out[l].j[p] += du[l] * U.j[p] + dv[l] * V.j[p];
  }
  Y rhs(D r, const Y &y) {
    D f[14], v = pow23(y[1]), n = y[0] / v, u = n * n;
    law(u, v, f, 7);
    D g = 1 - 2 * y[2] / r, S = sqrtd(g), H = f[0] + f[1], a = f[2] - f[1],
      md = f[3], e = f[4], l = (y[2] + r * r * r * f[1]) / (r * r * g);
    D dh = -3 * (y[1] - y[0] / S) / r, dp = 2 * a / r - H * l;
    D h = (f[5] - a) / r,
      W = 4 * h * h + md * ((2 * a - 6 * f[6]) / (r * r) - 4 * dp / r +
                            (6 * a / r - dp) * l - 2 * H * f[1] / g);
    D red = expd(3 * y[3]) / S;
    return {y[0] / md * (dp - e * dh / y[1]),
            dh,
            r * r * f[0],
            l,
            (-3 * (1 + e / md) * y[4] + y[5] / (red * md)) / r,
            3 * e * y[5] / (r * md) - red * r * W * y[4] / md};
  }
  Y step(D r, const Y &y, D h) {
    auto plus = [&](Y k, D a) {
      Y z;
      for (int j = 0; j < 6; j++)
        z[j] = y[j] + a * k[j];
      return z;
    };
    Y k1 = rhs(r, y), k2 = rhs(r + h / 2, plus(k1, h / 2)),
      k3 = rhs(r + h / 2, plus(k2, h / 2)), k4 = rhs(r + h, plus(k3, h));
    Y z;
    for (int j = 0; j < 6; j++)
      z[j] = y[j] + h / 6 * (k1[j] + 2 * k2[j] + 2 * k3[j] + k4[j]);
    return z;
  }
  void assess(const Y &y, D *o) {
    D v = pow23(y[1]), z = y[0] / v, u = z * z, f[14];
    law(u, v, f, 14);
    D f1 = f[7], f2 = f[8], a = -2 * u * f[9] / f1, b = -2 * v * f[11] / f2,
      h = 2 * sqrtd(u * v / (f1 * f2)), p = h * (f[10] + f[13]),
      m = -1 * h * f[10];
    auto eig = [&](D t) {
      if (t.f <= 0)
        return (a.f < b.f) ? a : b;
      return .5 * (a + b - sqrtd((a - b) * (a - b) + 4 * t * t));
    };
    o[0] = 1 + v * (f[11] - f[12]) / f2;
    o[1] = a;
    o[2] = b;
    o[3] = eig(p);
    o[4] = eig(m);
    o[5] = f[0] - f[2];
    o[6] = f[1];
    o[7] = f[2];
  }
};
void write(D a, double *o) {
  o[0] = a.f;
  for (int i = 0; i < q; i++)
    o[i + 1] = a.j[i];
}
extern "C" void integrate(const double *x, const double *B, int N,
                          double *out) {
  Model m(B, x);
  D f[14];
  m.law(1, 1, f, 7);
  D R = x[22];
  R.j[22] = 1;
  D d2 = -1 * ((f[0] + f[1]) * (f[0] / 3 + f[1]) + f[0] * f[4]) / (2 * f[3]);
  D h2 = (3 * d2 + f[0]) / 5, phi2 = (f[0] / 3 + f[1]) / 2,
    chi = 3 * (f[3] + f[4]);
  Y center = {1, 1, 0, 0, 1, chi};
  auto save = [&](const Y &y, int i) {
    D o[8];
    m.assess(y, o);
    for (int l = 0; l < 8; l++)
      write(o[l], out + (4 + i * 8 + l) * (q + 1));
  };
  save(center, 0);
  D r = (1. / N / 4096) * R;
  Y y = {1 + d2 * r * r,
         1 + h2 * r * r,
         r * r * r * f[0] / 3,
         phi2 * r * r,
         1.,
         chi};
  // Approach the first uniform node with steps proportional to radius at the
  // regular center.
  for (int k = 0; k < 24; k++) {
    D s = (std::pow(2., (k + 1) / 2. - 12) / N) * R;
    y = m.step(r, y, s - r);
    r = s;
  }
  save(y, 1);
  for (int k = 1; k < N; k++) {
    D s = (double(k + 1) / N) * R;
    y = m.step(r, y, s - r);
    r = s;
    save(y, k + 1);
  }
  D g[8];
  m.assess(y, g);
  write(y[2] / R, out);
  write(y[5] / (chi * y[4]), out + 24);
  write(g[6], out + 48);
  write(y[4], out + 72);
}

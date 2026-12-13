// Equal-height specialization of the supplied PhysicsEngine.cpp.
// Local coordinates, direct traps and one external square-wave clock.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <random>
constexpr double pi = 3.141592653589793;
struct Params {
  double a, eta, A, eps, kx, ky, alpha, beta, dt, feedback, h;
};
using Matrix = double[12][12];
bool factor(double *M, int n, int stride) {
  for (int i = 0; i < n; i++)
    for (int j = 0; j <= i; j++) {
      double s = M[i * stride + j];
      for (int k = 0; k < j; k++)
        s -= M[i * stride + k] * M[j * stride + k];
      if (i == j && !(s > 0))
        return false;
      M[i * stride + j] = i == j ? sqrt(s) : s / M[j * stride + j];
    }
  return true;
}
int mobility(Params p, const double *x, int n, int wall, Matrix M,
             double *drift = nullptr) {
  const double mu = 1 / (6 * pi * p.eta * p.a), v = 1 / (8 * pi * p.eta),
               h = p.h, b = h * h, r = p.a / h;
  const double par =
      wall ? mu * (1 - 9 * r / 16 + pow(r, 3) / 8 - pow(r, 5) / 16) : mu;
  double Z[6][6] = {}, B[12][6] = {};
  for (int i = 0; i < n; i++) {
    int u = 2 * i;
    M[u][u] = M[u + 1][u + 1] = par;
    M[u][u + 1] = M[u + 1][u] = 0;
    if (wall)
      Z[i][i] = mu * (1 - 9 * r / 8 + pow(r, 3) / 2 - pow(r, 5) / 8);
    for (int j = 0; j < i; j++) {
      int w = 2 * j;
      double dx = x[u] - x[w], dy = x[u + 1] - x[w + 1], s = dx * dx + dy * dy;
      if (!(s >= 16 * p.a * p.a))
        return -1;
      double a = 1 / sqrt(s), c = a / s;
      if (wall) {
        double d = 1 / sqrt(s + 4 * b), d3 = d * d * d, d5 = d3 * d * d;
        Z[i][j] = v * (a - d - 2 * b * d3 - 24 * b * b * d5);
        a -= d + 2 * b * d3;
        c += 6 * b * d5 - d3;
        double q = -12 * v * b * h * d5;
        B[u][j] = q * dx;
        B[w][i] = -q * dx;
        B[u + 1][j] = q * dy;
        B[w + 1][i] = -q * dy;
      }
      M[u][w] = M[w][u] = v * (a + c * dx * dx);
      M[u + 1][w + 1] = M[w + 1][u + 1] = v * (a + c * dy * dy);
      M[u][w + 1] = M[w + 1][u] = M[u + 1][w] = M[w][u + 1] = v * c * dx * dy;
    }
  }
  if (wall) {
    // Eliminate normal forces enforcing zero normal velocities.
    if (!factor(&Z[0][0], n, 6))
      return -2;
    for (int i = 0; i < 2 * n; i++) {
      for (int j = 0; j < n; j++) {
        for (int k = 0; k < j; k++)
          B[i][j] -= B[i][k] * Z[j][k];
        B[i][j] /= Z[j][j];
      }
      for (int j = 0; j <= i; j++) {
        double s = M[i][j];
        for (int k = 0; k < n; k++)
          s -= B[i][k] * B[j][k];
        M[i][j] = M[j][i] = s;
      }
    }
  }
  if (drift) {
    // U=B_original Z^{-1}. B currently contains B_original L^{-T}.
    // dM = [I,-U] dM_3D [I,-U]^T. For each pair contract
    // against e_(i,k)-e_(j,k), since it depends only on x_i-x_j.
    if (wall)
      for (int i = 0; i < 2 * n; i++)
        for (int j = n - 1; j >= 0; j--) {
          for (int k = j + 1; k < n; k++)
            B[i][j] -= B[i][k] * Z[k][j];
          B[i][j] /= Z[j][j];
        }
    double normal[6] = {};
    for (int i = 0; i < n; i++)
      for (int j = 0; j < i; j++) {
        int u = 2 * i, w = 2 * j;
        double y[] = {x[u] - x[w], x[u + 1] - x[w + 1]};
        double s = y[0] * y[0] + y[1] * y[1], a3 = 1 / (s * sqrt(s));
        if (!wall) {
          for (int k = 0; k < 2; k++) {
            drift[u + k] += v * a3 * y[k];
            drift[w + k] -= v * a3 * y[k];
          }
          continue;
        }
        double t = s + 4 * b, d3 = 1 / (t * sqrt(t)), d5 = d3 / t, d7 = d5 / t;
        double ga = -a3 + d3 + 6 * b * d5, c = a3 + 6 * b * d5 - d3,
               gc = -3 * a3 / s - 30 * b * d7 + 3 * d5;
        for (int k = 0; k < 2; k++) {
          double ni = B[w + k][i] - B[u + k][i], nj = B[w + k][j] - B[u + k][j];
          double gz = v * (ga + 120 * b * b * d7) * y[k];
          normal[i] += gz * nj;
          normal[j] += gz * ni;
          for (int l = 0; l < 2; l++) {
            double dm = v * (ga * y[k] * (k == l) + gc * y[k] * y[l] * y[k] +
                             c * ((k == l) * y[k] + y[l]));
            double db =
                -12 * v * b * h * (d5 * (k == l) - 5 * d7 * y[l] * y[k]);
            drift[u + l] += -dm + db * nj;
            drift[w + l] += dm - db * ni;
            if (k == l) {
              normal[i] += db;
              normal[j] += db;
            }
          }
        }
      }
    if (wall)
      for (int i = 0; i < 2 * n; i++)
        for (int j = 0; j < n; j++)
          drift[i] -= B[i][j] * normal[j];
  }
  return 0;
}
extern "C" int tensor(Params p, double *x, int wall, double *out) {
  Matrix M;
  int code = mobility(p, x, 6, wall, M, out + 144);
  if (code)
    return code;
  for (int i = 0; i < 12; i++)
    std::copy_n(M[i], 12, out + 12 * i);
  return 0;
}
double force(double x, double k, double a) {
  if (std::abs(x) < 1e-18)
    return 0;
  if (a == 2)
    return -2 * k * x;
  if (a == .5)
    return -std::copysign(.5 * k / sqrt(std::abs(x)), x);
  return -std::copysign(a * k * pow(std::abs(x), a - 1), x);
}
extern "C" int simulate(Params p, const double *g, int n, int wall, int sender,
                        double F, double f, double thermal, uint32_t seed,
                        const double *phase, int cycles, double *out,
                        int capacity) {
  if (n < 1 || n > 6 || sender < 0 || sender >= n || !(f > 0))
    return -4;
  std::mt19937_64 rng(seed), noise(seed + 10000000000ULL);
  std::normal_distribution<double> normal;
  double x[12], e[12], side[6], q[6], forces[12], step[12], dt = p.dt;
  bool armed[6];
  int count = 0, feedback = std::max(1, int(round(p.feedback / dt)));
  Matrix M;
  for (int i = 0; i < n; i++) {
    double t = g[3 * i + 2] * pi / 180;
    e[2 * i] = cos(t);
    e[2 * i + 1] = sin(t);
    q[i] = std::uniform_real_distribution<double>(-.5, .5)(rng) * p.A;
    side[i] = (rng() % 2) ? 1 : -1;
    armed[i] = side[i] > 0;
    for (int k = 0; k < 2; k++)
      x[2 * i + k] = g[3 * i + k] + q[i] * e[2 * i + k];
  }
  auto record = [&](double t, int i, double kind) {
    if (count >= capacity)
      return false;
    out[count * 3] = t * f;
    out[count * 3 + 1] = i;
    out[count * 3 + 2] = kind;
    count++;
    return true;
  };
  for (long long it = 0; it * dt * f < cycles; it++) {
    double t = it * dt, clock = t * f;
    double d[12] = {};
    int rc = mobility(p, x, n, wall, M, thermal > 0 ? d : nullptr);
    if (rc)
      return rc;
    double drive =
        cos(2 * pi * clock + phase[std::min(cycles - 1, int(clock))]) > 0 ? F
                                                                          : -F;
    for (int i = 0; i < n; i++) {
      int j = 2 * i;
      double y =
          (x[j + 1] - g[3 * i + 1]) * e[j] - (x[j] - g[3 * i]) * e[j + 1];
      double a = force(q[i] - side[i] * (p.A / 2 + p.eps), p.kx, p.alpha) +
                 (i == sender ? drive : 0);
      double b = force(y, p.ky, p.beta);
      forces[j] = a * e[j] - b * e[j + 1];
      forces[j + 1] = a * e[j + 1] + b * e[j];
    }
    for (int i = 0; i < 2 * n; i++) {
      double v = 0;
      for (int j = 0; j < 2 * n; j++)
        v += M[i][j] * forces[j];
      step[i] = v * dt;
    }
    if (thermal > 0) {
      double z[12];
      if (!factor(&M[0][0], 2 * n, 12))
        return -2;
      for (int i = 0; i < 2 * n; i++) {
        z[i] = normal(noise);
        double s = 0;
        for (int j = 0; j <= i; j++)
          s += M[i][j] * z[j];
        step[i] += thermal * dt * d[i] + sqrt(2 * thermal * dt) * s;
      }
    }
    for (int i = 0; i < n; i++) {
      int j = 2 * i;
      x[j] += step[j];
      x[j + 1] += step[j + 1];
      double next =
          (x[j] - g[3 * i]) * e[j] + (x[j + 1] - g[3 * i + 1]) * e[j + 1];
      if (!std::isfinite(next))
        return -2;
      if (armed[i] && q[i] < 0 && next >= 0) {
        if (!record(t - dt * q[i] / (next - q[i]), i, 0))
          return -3;
        armed[i] = false;
      }
      q[i] = next;
      if ((it + 1) % feedback == 0 && q[i] * side[i] > p.A / 2) {
        side[i] *= -1;
        armed[i] = side[i] > 0;
        if (!record(t + dt, i, side[i]))
          return -3;
      }
    }
  }
  return count;
}

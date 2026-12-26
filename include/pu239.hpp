#pragma once

#include <cmath>
#include <complex>
#include <random>
#include <string>
#include <vector>
#include <algorithm>
#include <numeric>

namespace pu239 {

constexpr double PI = 3.14159265358979323846;

struct NuclearProperties {
    int Z = 94;                 // Protons
    int N = 145;                // Neutrons
    int A = 239;                // Mass number (Z + N)
    double atomic_mass_u = 239.0521634;
    double half_life_years = 24110.0;
    double spin_parity = 0.5;   // 1/2+

    // Nuclear radius R = r0 * A^(1/3) in femtometers (fm)
    double radius_fm() const {
        constexpr double r0 = 1.2;
        return r0 * std::cbrt(static_cast<double>(A));
    }

    // Semi-Empirical Mass Formula (Bethe-Weizsacker) binding energy in MeV
    double binding_energy_mev() const {
        constexpr double a_v = 15.75;
        constexpr double a_s = 17.8;
        constexpr double a_c = 0.711;
        constexpr double a_a = 23.7;
        constexpr double a_p = 11.18;

        double Ad = static_cast<double>(A);
        double Zd = static_cast<double>(Z);
        double vol = a_v * Ad;
        double surf = a_s * std::pow(Ad, 2.0 / 3.0);
        double coul = a_c * Zd * (Zd - 1.0) / std::cbrt(Ad);
        double asym = a_a * std::pow(Ad - 2.0 * Zd, 2.0) / Ad;
        // Odd-A nucleus -> pairing term = 0
        double pair = 0.0;
        (void)a_p;
        return vol - surf - coul - asym + pair;
    }

    double binding_energy_per_nucleon_mev() const {
        return binding_energy_mev() / static_cast<double>(A);
    }
};

struct ShellInfo {
    int n;
    std::string subshell;
    int l;
    int electrons;
    double z_eff; // Effective nuclear charge approximation
};

struct SamplePoint {
    double x, y, z;
    double density;
    double phase;
    std::string subshell;
};

// Electronic configuration of Pu-239: [Rn] 5f^6 7s^2
// Shell totals: 2, 8, 18, 32, 24, 8, 2
inline std::vector<ShellInfo> get_electronic_structure() {
    return {
        {1, "1s", 0, 2, 93.7},
        {2, "2s", 0, 2, 89.8},
        {2, "2p", 1, 6, 89.8},
        {3, "3s", 0, 2, 82.8},
        {3, "3p", 1, 6, 82.8},
        {3, "3d", 2, 10, 72.9},
        {4, "4s", 0, 2, 66.2},
        {4, "4p", 1, 6, 66.2},
        {4, "4d", 2, 10, 56.2},
        {4, "4f", 3, 14, 48.0},
        {5, "5s", 0, 2, 40.5},
        {5, "5p", 1, 6, 40.5},
        {5, "5d", 2, 10, 29.8},
        {5, "5f", 3, 6, 15.2},
        {6, "6s", 0, 2, 12.1},
        {6, "6p", 1, 6, 12.1},
        {7, "7s", 0, 2, 4.35}
    };
}

inline double factorial(int n) {
    double res = 1.0;
    for (int i = 2; i <= n; ++i) res *= static_cast<double>(i);
    return res;
}

// Generalized Laguerre polynomial L_k^alpha(x)
inline double assoc_laguerre(int k, int alpha, double x) {
    if (k == 0) return 1.0;
    if (k == 1) return 1.0 + alpha - x;
    double L0 = 1.0;
    double L1 = 1.0 + alpha - x;
    for (int i = 2; i <= k; ++i) {
        double L2 = ((2.0 * i - 1.0 + alpha - x) * L1 - (i - 1.0 + alpha) * L0) / i;
        L0 = L1;
        L1 = L2;
    }
    return L1;
}

// Associated Legendre polynomial P_l^m(x) for m >= 0
inline double assoc_legendre(int l, int m, double x) {
    m = std::abs(m);
    double pmm = 1.0;
    if (m > 0) {
        double somx2 = std::sqrt(std::max(0.0, (1.0 - x) * (1.0 + x)));
        double fact = 1.0;
        for (int i = 1; i <= m; ++i) {
            pmm *= -fact * somx2;
            fact += 2.0;
        }
    }
    if (l == m) return pmm;
    double pmmp1 = x * (2.0 * m + 1.0) * pmm;
    if (l == m + 1) return pmmp1;
    double pll = 0.0;
    for (int ll = m + 2; ll <= l; ++ll) {
        pll = ((2.0 * ll - 1.0) * x * pmmp1 - (ll + m - 1.0) * pmm) / (ll - m);
        pmm = pmmp1;
        pmmp1 = pll;
    }
    return pll;
}

inline double radial_wavefunction(int n, int l, double z_eff, double r, double a0 = 1.0) {
    double rho = 2.0 * z_eff * r / (n * a0);
    double norm = std::sqrt(
        std::pow(2.0 * z_eff / (n * a0), 3) *
        factorial(n - l - 1) / (2.0 * n * factorial(n + l))
    );
    return norm * std::exp(-0.5 * rho) * std::pow(rho, l) *
           assoc_laguerre(n - l - 1, 2 * l + 1, rho);
}

inline std::vector<SamplePoint> sample_orbital_cdf(
    const ShellInfo& shell,
    int m,
    int num_points = 5000,
    int grid_size = 1500,
    unsigned int seed = 42
) {
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> uni(0.0, 1.0);

    double r_max = (2.5 * shell.n * shell.n + 4.0) / shell.z_eff;

    // 1. Radial CDF: P(r) ~ r^2 |R_{n,l}(r)|^2
    std::vector<double> r_grid(grid_size), r_cdf(grid_size);
    double r_sum = 0.0;
    for (int i = 0; i < grid_size; ++i) {
        double r = r_max * i / (grid_size - 1);
        double R = radial_wavefunction(shell.n, shell.l, shell.z_eff, r);
        double pdf = r * r * R * R;
        r_sum += pdf;
        r_grid[i] = r;
        r_cdf[i] = r_sum;
    }
    for (double& v : r_cdf) v /= r_sum;

    // 2. Polar CDF: P(theta) ~ sin(theta) |P_l^m(cos(theta))|^2
    std::vector<double> t_grid(grid_size), t_cdf(grid_size);
    double t_sum = 0.0;
    for (int i = 0; i < grid_size; ++i) {
        double theta = PI * i / (grid_size - 1);
        double P = assoc_legendre(shell.l, m, std::cos(theta));
        double pdf = std::sin(theta) * P * P;
        t_sum += pdf;
        t_grid[i] = theta;
        t_cdf[i] = t_sum;
    }
    for (double& v : t_cdf) v /= t_sum;

    auto sample_from_cdf = [](const std::vector<double>& grid,
                              const std::vector<double>& cdf,
                              double u) {
        auto it = std::lower_bound(cdf.begin(), cdf.end(), u);
        size_t idx = std::distance(cdf.begin(), it);
        if (idx >= grid.size()) idx = grid.size() - 1;
        return grid[idx];
    };

    std::vector<SamplePoint> pts;
    pts.reserve(num_points);

    for (int i = 0; i < num_points; ++i) {
        double r = sample_from_cdf(r_grid, r_cdf, uni(rng));
        double theta = sample_from_cdf(t_grid, t_cdf, uni(rng));
        double phi = 2.0 * PI * uni(rng);

        double x = r * std::sin(theta) * std::cos(phi);
        double y = r * std::sin(theta) * std::sin(phi);
        double z = r * std::cos(theta);

        double R = radial_wavefunction(shell.n, shell.l, shell.z_eff, r);
        double P = assoc_legendre(shell.l, m, std::cos(theta));
        double density = (R * R) * (P * P);
        double phase = m * phi;

        pts.push_back({x, y, z, density, phase, shell.subshell});
    }

    return pts;
}

} // namespace pu239

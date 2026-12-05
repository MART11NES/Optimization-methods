#pragma once
#include "oracle.h"
#include "lab1_svenn.h"
#include "lab2_search.h"
#include <array>
#include <vector>
#include <cmath>
#include <algorithm>

struct PowellRow {
    int cycle;
    double a, b, f, shift, alpha1, alpha2;
    long n_f;
};

struct PowellResult {
    double a, b, f;
    int cycles;
    long n_f;
    std::vector<PowellRow> rows;
};

inline double line_minimize(Oracle2& oracle, double& xa, double& xb,
                            double da, double db, double& f_x,
                            double delta = 0.1, double eps = 1e-4, double amax = 1000.0) {
    auto clampA = [](double v) { return std::min(std::max(v, 0.3), 5.0); };
    auto clampB = [](double v) { return std::min(std::max(v, 0.01), 1.0); };

    double ax = xa, bx = xb;
    Oracle line([&](double alpha) {
        return oracle.value(clampA(ax + alpha * da), clampB(bx + alpha * db));
    });
    SvennResult bracket = svenn(line, 0.0, delta, -amax, amax);
    SearchResult best = golden_section(line, bracket.a, bracket.b, eps);
    xa = clampA(ax + best.x * da);
    xb = clampB(bx + best.x * db);
    f_x = oracle.value(xa, xb);
    return best.x;
}

inline PowellResult powell(Oracle2& oracle, double a0, double b0,
                           double tol = 1e-4, int max_cycles = 50) {
    double xa = a0, xb = b0;
    double f_x = oracle.value(xa, xb);
    std::array<std::pair<double, double>, 2> dirs{{{1.0, 0.0}, {0.0, 1.0}}};
    std::vector<PowellRow> rows;

    int cycle = 1;
    for (; cycle <= max_cycles; ++cycle) {
        double xs = xa, ys = xb, f_start = f_x;
        double gains[2]{}, alphas[2]{};

        for (int i = 0; i < 2; ++i) {
            double f_old = f_x;
            alphas[i] = line_minimize(oracle, xa, xb, dirs[size_t(i)].first, dirs[size_t(i)].second, f_x);
            gains[i] = f_old - f_x;
        }

        double sa = xa - xs, sb = xb - ys;
        double norm = std::sqrt(sa * sa + sb * sb);
        rows.push_back({cycle, xa, xb, f_x, norm, alphas[0], alphas[1], oracle.n_f});

        if (norm < tol || std::fabs(f_start - f_x) <= 1e-12 * (1.0 + std::fabs(f_x)))
            break;

        double da = sa / norm, db = sb / norm;
        line_minimize(oracle, xa, xb, da, db, f_x);

        int replace_idx = (gains[0] >= gains[1]) ? 0 : 1;
        dirs[size_t(replace_idx)] = {da, db};

        if (cycle % 3 == 0) {
            dirs = {{{1.0, 0.0}, {0.0, 1.0}}};
        }
    }

    return {xa, xb, f_x, cycle, oracle.n_f, rows};
}
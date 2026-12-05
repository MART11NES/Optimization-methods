#pragma once
#include "oracle.h"
#include <vector>
#include <string>
#include <cmath>
#include <algorithm>
#include <cstdio>

struct SvennRow {
    int k;
    double x, f, delta;
    int p;
    std::string comment;
};

struct SvennResult {
    double a, b;
    int p, iterations;
    long n_f;
    std::vector<SvennRow> rows;
    std::string status;
};

inline SvennResult svenn(Oracle& oracle, double x0, double delta0,
                         double lo = 0.05, double hi = 8.0, int max_iter = 40) {
    std::vector<SvennRow> rows;
    auto ask = [&](double x, int k, double step, int p, const std::string& c) {
        double v = oracle.value(x);
        rows.push_back({k, x, v, step, p, c});
        return v;
    };

    // Дія 1: три пробні точки
    double f0 = ask(x0, 0, delta0, 0, "початкова точка x0");
    double xr = std::min(x0 + delta0, hi);
    double fr = ask(xr, 0, delta0, 0, "пробний крок праворуч");
    double xl = std::max(x0 - delta0, lo);
    double fl = ask(xl, 0, -delta0, 1, "пробний крок ліворуч");

    if (fl >= f0 && f0 <= fr) {
        return {std::min(xl, xr), std::max(xl, xr), 0, 0, oracle.n_f, rows,
                "мінімум одразу між пробними точками"};
    }

    if (fl < f0 && f0 > fr) rows.back().comment += "  ! порушено унімодальність";

    int p;
    double step, x_cur, f_cur;
    if (fr <= f0) {
        p = 0; step = delta0; x_cur = xr; f_cur = fr;
        rows.back().comment += "  -> йдемо праворуч (p=0)";
    } else {
        p = 1; step = -delta0; x_cur = xl; f_cur = fl;
        rows.back().comment += "  -> йдемо ліворуч (p=1)";
    }

    // Дія 2: розгін подвоєнням кроку
    double x_prev = x0, x_new = x_cur;
    int k = 1;
    for (; k <= max_iter; ++k) {
        double d = std::pow(2.0, k) * step;
        x_new = std::min(std::max(x_cur + d, lo), hi);
        if (x_new == x_cur) break;
        char buf[64];
        std::snprintf(buf, sizeof buf, "розгін: x + 2^%d*D", k);
        double f_new = ask(x_new, k, d, p, buf);
        if (f_new >= f_cur) {
            rows.back().comment += "  -> f зросла, зупинка";
            break;
        }
        x_prev = x_cur;
        x_cur = x_new;
        f_cur = f_new;
    }

    double a = std::min(x_prev, x_new), b = std::max(x_prev, x_new);
    return {std::max(a, lo), std::min(b, hi), p, k, oracle.n_f, rows, "відрізок знайдено"};
}
#ifdef _WIN32
#define NOMINMAX
#include <windows.h>
#endif

#include "src/variant.h"
#include "src/rng.h"
#include "src/image.h"
#include "src/metrics.h"
#include "src/oracle.h"
#include "src/filters.h"
#include "src/lab1_svenn.h"
#include "src/lab2_search.h"
#include "src/lab3_nelder_mead.h"
#include "src/lab3_powell.h"
#include "src/operators.h"
#include "src/lab4_gradient.h"
#include "src/lab5_constrained.h"

#include <cstdio>
#include <fstream>
#include <filesystem>
#include <algorithm>
#include <cmath>
#include <random>
#include <string>
#include <vector>

static std::FILE* open_csv_utf8(const std::string& path) {
    std::FILE* f = std::fopen(path.c_str(), "wb");
    if (f) {
        static const unsigned char bom[3] = {0xEF, 0xBB, 0xBF};
        std::fwrite(bom, 1, 3, f);
    }
    return f;
}

int main() {
#ifdef _WIN32
    SetConsoleOutputCP(65001);
    SetConsoleCP(65001);
#endif
    std::filesystem::create_directories("outputs");

    Image clean = clean_image(IMG_SIZE);
    Noisy data = add_noise(clean, NOISE_SIGMA, SEED);
    const Image& raw = data.raw;
    const Image& noisy = data.noisy;

    write_png(clean, "outputs/00_clean.png");
    write_png(noisy, "outputs/00_noisy.png");
    std::printf("Варіант #%d  (SEED=%llu, noise_sigma=%.4f)\n",
                STUDENT_ID, static_cast<unsigned long long>(SEED), NOISE_SIGMA);
    std::printf("Зашумлене зображення: MSE = %.8f, PSNR = %.4f дБ\n\n",
                mse(noisy, clean), psnr(noisy, clean));

    std::FILE* f_exp = open_csv_utf8("outputs/experiments_summary.csv");
    std::fprintf(f_exp, "lab,experiment,param,result,iterations,n_f,n_grad,mse,psnr\n");

    // ---------------------------------------------------------
    // Лабораторна 1: пошук відрізка методом Свенна
    // ---------------------------------------------------------
    const double LO1 = 0.05, HI1 = 8.0;
    Oracle oracle1([&](double sigma) {
        double c = std::min(std::max(sigma, LO1), HI1);
        return mse(gaussian_blur(noisy, c), clean) + 1000.0 * (sigma - c) * (sigma - c);
    });

    SvennResult res_svenn = svenn(oracle1, X0, DELTA0, LO1, HI1);
    std::printf("=== ЛАБОРАТОРНА 1: Свенн ===\n");
    std::printf("x0 = %.4f, delta0 = %.4f -> [%.6f, %.6f], N_f = %ld (%s)\n",
                X0, DELTA0, res_svenn.a, res_svenn.b, res_svenn.n_f, res_svenn.status.c_str());

    std::FILE* f_curve1 = open_csv_utf8("outputs/lab1_curve.csv");
    std::fprintf(f_curve1, "sigma,mse,psnr\n");
    for (int i = 0; i <= 120; ++i) {
        double s = 0.05 + (2.5 - 0.05) * i / 120.0;
        Image b = gaussian_blur(noisy, s);
        std::fprintf(f_curve1, "%.6f,%.10f,%.6f\n", s, mse(b, clean), psnr(b, clean));
    }
    std::fclose(f_curve1);

    std::FILE* f_pts1 = open_csv_utf8("outputs/lab1_svenn_points.csv");
    std::fprintf(f_pts1, "k,x,f,delta,p,comment\n");
    for (const auto& r : res_svenn.rows)
        std::fprintf(f_pts1, "%d,%.6f,%.10f,%.6f,%d,%s\n",
                     r.k, r.x, r.f, r.delta, r.p, r.comment.c_str());
    std::fclose(f_pts1);

    // Обов'язкові досліди ЛР 1
    oracle1.reset();
    SvennResult svenn_small = svenn(oracle1, X0, DELTA0 / 10.0, LO1, HI1);
    oracle1.reset();
    SvennResult svenn_big   = svenn(oracle1, X0, DELTA0 * 10.0, LO1, HI1);
    oracle1.reset();
    SvennResult svenn_x3    = svenn(oracle1, 3.0, DELTA0, LO1, HI1);

    std::printf("  [Дослід 1.1] delta0/10 = %.5f -> [%.6f, %.6f], p=%d, N_f=%ld\n",
                DELTA0 / 10.0, svenn_small.a, svenn_small.b, svenn_small.p, svenn_small.n_f);
    std::printf("  [Дослід 1.2] delta0*10 = %.5f -> [%.6f, %.6f], p=%d, N_f=%ld\n",
                DELTA0 * 10.0, svenn_big.a, svenn_big.b, svenn_big.p, svenn_big.n_f);
    std::printf("  [Дослід 1.3] x0 = 3.0         -> [%.6f, %.6f], p=%d, N_f=%ld\n",
                svenn_x3.a, svenn_x3.b, svenn_x3.p, svenn_x3.n_f);

    std::fprintf(f_exp, "1,exp1_small_step,delta=%.5f,[%.6f; %.6f] p=%d,%d,%ld,0,,\n",
                 DELTA0 / 10.0, svenn_small.a, svenn_small.b, svenn_small.p, svenn_small.iterations, svenn_small.n_f);
    std::fprintf(f_exp, "1,exp2_large_step,delta=%.5f,[%.6f; %.6f] p=%d,%d,%ld,0,,\n",
                 DELTA0 * 10.0, svenn_big.a, svenn_big.b, svenn_big.p, svenn_big.iterations, svenn_big.n_f);
    std::fprintf(f_exp, "1,exp3_x0_3.0,x0=3.0,[%.6f; %.6f] p=%d,%d,%ld,0,,\n",
                 svenn_x3.a, svenn_x3.b, svenn_x3.p, svenn_x3.iterations, svenn_x3.n_f);

    // ---------------------------------------------------------
    // Лабораторна 2: дихотомія і золотий переріз
    // ---------------------------------------------------------
    oracle1.reset();
    SearchResult res_d = dichotomy(oracle1, res_svenn.a, res_svenn.b, EPS);
    oracle1.reset();
    SearchResult res_g = golden_section(oracle1, res_svenn.a, res_svenn.b, EPS);
    double sigma_star = res_g.x;
    Image img_gauss = gaussian_blur(noisy, sigma_star);
    write_png(img_gauss, "outputs/02_gaussian.png");

    std::printf("\n=== ЛАБОРАТОРНА 2: одновимірний пошук (eps = %.1e) ===\n", EPS);
    std::printf("Дихотомія:        sigma* = %.6f, MSE = %.10f, ітерацій = %d, N_f = %ld\n",
                res_d.x, res_d.f, res_d.iterations, res_d.n_f);
    std::printf("Золотий переріз:  sigma* = %.6f, MSE = %.10f, ітерацій = %d, N_f = %ld, PSNR = %.4f дБ\n",
                res_g.x, res_g.f, res_g.iterations, res_g.n_f, psnr(img_gauss, clean));

    // Обов'язкові досліди ЛР 2
    oracle1.reset();
    SearchResult res_d_fine = dichotomy(oracle1, res_svenn.a, res_svenn.b, 1e-6);
    oracle1.reset();
    SearchResult res_g_fine = golden_section(oracle1, res_svenn.a, res_svenn.b, 1e-6);
    oracle1.reset();
    SearchResult res_d_bad  = dichotomy(oracle1, res_svenn.a, res_svenn.b, EPS, EPS, 500);

    std::printf("  [Дослід 2.1] eps=1e-6: Дихотомія it=%d N_f=%ld | Золотий it=%d N_f=%ld\n",
                res_d_fine.iterations, res_d_fine.n_f, res_g_fine.iterations, res_g_fine.n_f);
    std::printf("  [Дослід 2.2] Дихотомія delta=eps: it=%d, N_f=%ld, [%.6f, %.6f], L=%.2e\n",
                res_d_bad.iterations, res_d_bad.n_f, res_d_bad.a, res_d_bad.b, res_d_bad.b - res_d_bad.a);

    std::fprintf(f_exp, "2,exp1_dich_1e-6,eps=1e-6,x*=%.6f,%d,%ld,0,%.10f,\n",
                 res_d_fine.x, res_d_fine.iterations, res_d_fine.n_f, res_d_fine.f);
    std::fprintf(f_exp, "2,exp1_gold_1e-6,eps=1e-6,x*=%.6f,%d,%ld,0,%.10f,\n",
                 res_g_fine.x, res_g_fine.iterations, res_g_fine.n_f, res_g_fine.f);
    std::fprintf(f_exp, "2,exp2_bad_delta,delta=eps,[%.6f; %.6f],%d,%ld,0,%.10f,\n",
                 res_d_bad.a, res_d_bad.b, res_d_bad.iterations, res_d_bad.n_f, res_d_bad.f);

    std::printf("  [Дослід 2.3] Ручний підбір Гаусса:\n");
    for (double sig : {0.3, 0.5, 0.8, 1.5}) {
        Image b = gaussian_blur(noisy, sig);
        double m = mse(b, clean), p = psnr(b, clean);
        std::printf("    sigma=%.1f -> MSE=%.10f, PSNR=%.4f дБ\n", sig, m, p);
        std::fprintf(f_exp, "2,exp3_manual_sigma,sigma=%.1f,,0,0,0,%.10f,%.4f\n", sig, m, p);
    }

    // ---------------------------------------------------------
    // Лабораторна 3: Нелдер—Мід і Пауелл
    // ---------------------------------------------------------
    Oracle2 oracle3([&](double ss, double sr) {
        double css = std::min(std::max(ss, 0.3), 5.0);
        double csr = std::min(std::max(sr, 0.01), 1.0);
        double val = mse(bilateral_filter(noisy, css, csr), clean);
        return val + 1000.0 * ((ss - css) * (ss - css) + (sr - csr) * (sr - csr));
    });

    double theta0_a = std::min(std::max(2.0 * sigma_star, 0.5), 4.0);
    double theta0_b = std::min(std::max(0.15 + 0.1 * NOISE_SIGMA, 0.02), 0.9);
    NMResult res_nm = nelder_mead(oracle3, theta0_a, theta0_b, SIMPLEX_STEP);
    oracle3.reset();
    PowellResult res_pw = powell(oracle3, theta0_a, theta0_b);
    Image img_bilat = bilateral_filter(noisy, res_nm.a, res_nm.b);
    write_png(img_bilat, "outputs/03_bilateral.png");

    std::printf("\n=== ЛАБОРАТОРНА 3: Нелдер—Мід і Пауелл (theta0 = (%.4f, %.4f)) ===\n",
                theta0_a, theta0_b);
    std::printf("Нелдер—Мід: (%.6f, %.6f), MSE = %.10f, it = %d, N_f = %ld, PSNR = %.4f дБ\n",
                res_nm.a, res_nm.b, res_nm.f, res_nm.iterations, res_nm.n_f, psnr(img_bilat, clean));
    std::printf("Пауелл:     (%.6f, %.6f), MSE = %.10f, циклів = %d, N_f = %ld, PSNR = %.4f дБ\n",
                res_pw.a, res_pw.b, res_pw.f, res_pw.cycles, res_pw.n_f,
                psnr(bilateral_filter(noisy, res_pw.a, res_pw.b), clean));

    std::FILE* f_grid3 = open_csv_utf8("outputs/lab3_grid.csv");
    std::fprintf(f_grid3, "sigma_s,sigma_r,mse\n");
    for (int i = 0; i < 35; ++i) {
        double ss = 0.5 + (4.5 - 0.5) * i / 34.0;
        for (int j = 0; j < 35; ++j) {
            double sr = 0.03 + (0.6 - 0.03) * j / 34.0;
            std::fprintf(f_grid3, "%.4f,%.4f,%.10f\n", ss, sr, oracle3.peek(ss, sr));
        }
    }
    std::fclose(f_grid3);

    // Дослід 3.1: розмір початкового трикутника
    oracle3.reset();
    NMResult nm_small = nelder_mead(oracle3, theta0_a, theta0_b, SIMPLEX_STEP / 3.0);
    oracle3.reset();
    NMResult nm_big   = nelder_mead(oracle3, theta0_a, theta0_b, SIMPLEX_STEP * 3.0);
    std::printf("  [Дослід 3.1] step/3=%.4f -> (%.6f, %.6f) it=%d N_f=%ld | step*3=%.4f -> (%.6f, %.6f) it=%d N_f=%ld\n",
                SIMPLEX_STEP / 3.0, nm_small.a, nm_small.b, nm_small.iterations, nm_small.n_f,
                SIMPLEX_STEP * 3.0, nm_big.a, nm_big.b, nm_big.iterations, nm_big.n_f);
    std::fprintf(f_exp, "3,exp1_nm_small,step=%.4f,(%.6f; %.6f),%d,%ld,0,%.10f,\n",
                 SIMPLEX_STEP / 3.0, nm_small.a, nm_small.b, nm_small.iterations, nm_small.n_f, nm_small.f);
    std::fprintf(f_exp, "3,exp1_nm_large,step=%.4f,(%.6f; %.6f),%d,%ld,0,%.10f,\n",
                 SIMPLEX_STEP * 3.0, nm_big.a, nm_big.b, nm_big.iterations, nm_big.n_f, nm_big.f);

    // Дослід 3.2: ціна 1-го циклу Пауелла
    {
        auto clampA = [](double v) { return std::min(std::max(v, 0.3), 5.0); };
        auto clampB = [](double v) { return std::min(std::max(v, 0.01), 1.0); };
        oracle3.reset();
        double xa = theta0_a, xb = theta0_b;
        double f_cur = oracle3.value(xa, xb); // старт
        double xs = xa, ys = xb;
        std::array<std::pair<double, double>, 2> d{{{1.0, 0.0}, {0.0, 1.0}}};
        long sv_c[3]{}, gs_c[3]{}, chk_c[3]{};
        for (int idx = 0; idx < 3; ++idx) {
            double da = d[0].first, db = d[0].second;
            if (idx == 1) { da = d[1].first; db = d[1].second; }
            if (idx == 2) {
                double sa = xa - xs, sb = xb - ys, nrm = std::sqrt(sa * sa + sb * sb);
                da = sa / nrm; db = sb / nrm;
            }
            double ax = xa, bx = xb;
            Oracle line([&](double alpha) {
                return oracle3.value(clampA(ax + alpha * da), clampB(bx + alpha * db));
            });
            SvennResult br = svenn(line, 0.0, 0.1, -1000.0, 1000.0);
            sv_c[idx] = br.n_f;
            line.reset();
            SearchResult best = golden_section(line, br.a, br.b, 1e-4);
            gs_c[idx] = best.n_f;
            xa = clampA(ax + best.x * da);
            xb = clampB(bx + best.x * db);
            f_cur = oracle3.value(xa, xb);
            chk_c[idx] = 1;
        }
        std::printf("  [Дослід 3.2] Ціна 1-го циклу Пауелла (всього N_f=%ld): d1=%ld+%ld+%ld, d2=%ld+%ld+%ld, d_new=%ld+%ld+%ld\n",
                    oracle3.n_f, sv_c[0], gs_c[0], chk_c[0], sv_c[1], gs_c[1], chk_c[1], sv_c[2], gs_c[2], chk_c[2]);
        std::fprintf(f_exp, "3,exp2_powell_cycle1,1st cycle,d1=%ld+%ld+1 d2=%ld+%ld+1 d3=%ld+%ld+1,1,%ld,0,%.10f,\n",
                     sv_c[0], gs_c[0], sv_c[1], gs_c[1], sv_c[2], gs_c[2], oracle3.n_f, f_cur);
    }

    // Дослід 3.3: занадто жорсткий tol=1e-7 при лінійному пошуку 1e-4
    oracle3.reset();
    PowellResult pw_tight = powell(oracle3, theta0_a, theta0_b, 1e-7);
    std::printf("  [Дослід 3.3] Пауелл tol=1e-7 -> (%.6f, %.6f), циклів=%d, N_f=%ld\n",
                pw_tight.a, pw_tight.b, pw_tight.cycles, pw_tight.n_f);
    std::fprintf(f_exp, "3,exp3_powell_tol_1e-7,tol=1e-7,(%.6f; %.6f),%d,%ld,0,%.10f,\n",
                 pw_tight.a, pw_tight.b, pw_tight.cycles, pw_tight.n_f, pw_tight.f);

    // Дослід 3.4: одна ручка (фіксований sigma_r*) проти двох
    Oracle oracle_1d_bilat([&](double ss) {
        return oracle3.peek(ss, res_nm.b);
    });
    SearchResult res_b1d = golden_section(oracle_1d_bilat, 0.3, 5.0, 1e-4);
    double psnr_b1d = psnr(bilateral_filter(noisy, res_b1d.x, res_nm.b), clean);
    std::printf("  [Дослід 3.4] 1D sigma_s* (sigma_r=%.6f фікс.): %.6f, MSE=%.10f, PSNR=%.4f дБ\n",
                res_nm.b, res_b1d.x, res_b1d.f, psnr_b1d);
    std::fprintf(f_exp, "3,exp4_1d_vs_2d,sigma_r=%.6f,sigma_s=%.6f,%d,%ld,0,%.10f,%.4f\n",
                 res_nm.b, res_b1d.x, res_b1d.iterations, res_b1d.n_f, res_b1d.f, psnr_b1d);

    // ---------------------------------------------------------
    // Лабораторна 4: градієнтні методи для енергії Тихонова
    // ---------------------------------------------------------
    Oracle oracle_lam([&](double lam) {
        double c = std::min(std::max(lam, 1e-4), 50.0);
        return mse(solve_tikhonov_gd(noisy, c, 300), clean) + 1000.0 * (lam - c) * (lam - c);
    });
    SvennResult br_lam = svenn(oracle_lam, LAMBDA0, 0.2, 1e-4, 50.0);
    oracle_lam.reset();
    SearchResult res_lam = golden_section(oracle_lam, br_lam.a, br_lam.b, 1e-3);
    double lam_star = res_lam.x;
    double L = 1.0 + 8.0 * lam_star;
    double beta_hb_opt = std::pow((std::sqrt(L) - 1.0) / (std::sqrt(L) + 1.0), 2);
    double beta_nag_opt = (std::sqrt(L) - 1.0) / (std::sqrt(L) + 1.0);

    // Перевірка 1: спряженість <grad u, grad v> = <-div(grad u), v>
    std::mt19937_64 check_rng(SEED + 1);
    std::uniform_real_distribution<double> udist(0.0, 1.0);
    Image u(IMG_SIZE, IMG_SIZE), v(IMG_SIZE, IMG_SIZE);
    for (double& x : u.px) x = udist(check_rng);
    for (double& x : v.px) x = udist(check_rng);
    Field gu = grad_xy(u), gv = grad_xy(v);
    Image lap_u = laplacian(u);
    double lhs = 0.0, rhs = 0.0;
    for (size_t k = 0; k < u.px.size(); ++k) {
        lhs += gu.x.px[k] * gv.x.px[k] + gu.y.px[k] * gv.y.px[k];
        rhs += (-lap_u.px[k]) * v.px[k];
    }

    // Перевірка 2 (крок 4.4): різницева перевірка градієнта при t = 1e-6
    Image d_dir(IMG_SIZE, IMG_SIZE);
    for (double& x : d_dir.px) x = udist(check_rng) - 0.5;
    double t_fd = 1e-6;
    Image u_plus(IMG_SIZE, IMG_SIZE), u_minus(IMG_SIZE, IMG_SIZE);
    for (size_t k = 0; k < u.px.size(); ++k) {
        u_plus.px[k]  = u.px[k] + t_fd * d_dir.px[k];
        u_minus.px[k] = u.px[k] - t_fd * d_dir.px[k];
    }
    double fd_val = (energy(u_plus, noisy, lam_star) - energy(u_minus, noisy, lam_star)) / (2.0 * t_fd);
    Image grad_u = energy_grad(u, noisy, lam_star);
    double an_val = 0.0;
    for (size_t k = 0; k < u.px.size(); ++k) an_val += grad_u.px[k] * d_dir.px[k];

    Image I_star = tikhonov_reference(noisy, lam_star);
    double E_star = energy(I_star, noisy, lam_star);
    write_png(I_star, "outputs/04_tikhonov.png");

    std::printf("\n=== ЛАБОРАТОРНА 4: градієнтні методи (lam* = %.6f, L = %.6f, E* = %.8f) ===\n",
                lam_star, L, E_star);
    std::printf("Перевірка 1 (спряженість): |lhs - rhs| = %.3e\n", std::fabs(lhs - rhs));
    std::printf("Перевірка 2 (різницева, t=1e-6): |fd - <g,d>| = %.3e\n", std::fabs(fd_val - an_val));

    struct Run4 { const char* name; GradResult res; };
    std::vector<Run4> runs4{
        {"Градієнтний спуск",     gradient_method(noisy, lam_star, L, "gd",     -1.0,         -1.0, 200, 1e-6, &I_star)},
        {"Армійо",                gradient_method(noisy, lam_star, L, "armijo", -1.0,         -1.0, 200, 1e-6, &I_star)},
        {"Важка кулька (opt)",    gradient_method(noisy, lam_star, L, "hb",     beta_hb_opt,  -1.0, 200, 1e-6, &I_star)},
        {"Важка кулька (0.9)",    gradient_method(noisy, lam_star, L, "hb",     0.9,          -1.0, 200, 1e-6, &I_star)},
        {"Нестеров (опуклий)",    gradient_method(noisy, lam_star, L, "nag",    -1.0,         -1.0, 200, 1e-6, &I_star)},
        {"Нестеров (сил.-опук.)", gradient_method(noisy, lam_star, L, "nag",    beta_nag_opt, -1.0, 200, 1e-6, &I_star)},
    };
    std::FILE* f_conv4 = open_csv_utf8("outputs/lab4_convergence.csv");
    std::fprintf(f_conv4, "method,k,E,E_minus_E_star,grad_norm,h,dist_to_star\n");
    for (const auto& r : runs4) {
        std::printf("  %-24s  ітер=%3d  N_f=%3ld  N_g=%3ld  сума=%3ld  E=%.8f  ||g||=%.2e  збігся=%s\n",
                    r.name, r.res.iterations, r.res.n_f, r.res.n_grad,
                    r.res.n_f + r.res.n_grad, r.res.E, r.res.grad, r.res.converged ? "Так" : "Ні");
        for (const auto& row : r.res.rows)
            std::fprintf(f_conv4, "%s,%d,%.10f,%.10e,%.10e,%.8f,%.10e\n",
                         r.name, row.k, row.E, std::max(row.E - E_star, 1e-16),
                         row.grad, row.h, row.dist);
    }
    std::fclose(f_conv4);

    // Дослід 4.1: велике число обумовленості (lam = 6, L = 49)
    {
        double lam_big = 6.0, L_big = 1.0 + 8.0 * lam_big;
        double hb_b = std::pow((std::sqrt(L_big) - 1.0) / (std::sqrt(L_big) + 1.0), 2);
        double nag_b = (std::sqrt(L_big) - 1.0) / (std::sqrt(L_big) + 1.0);
        GradResult g1 = gradient_method(noisy, lam_big, L_big, "gd",  -1.0,  -1.0, 3000, 1e-6);
        GradResult g2 = gradient_method(noisy, lam_big, L_big, "hb",  hb_b,  -1.0, 3000, 1e-6);
        GradResult g3 = gradient_method(noisy, lam_big, L_big, "nag", nag_b, -1.0, 3000, 1e-6);
        std::printf("  [Дослід 4.1] lam=6 (L=49): GD it=%d N_g=%ld | HB_opt it=%d N_g=%ld | NAG_sc it=%d N_g=%ld\n",
                    g1.iterations, g1.n_grad, g2.iterations, g2.n_grad, g3.iterations, g3.n_grad);
        std::fprintf(f_exp, "4,exp1_kappa49_gd,lam=6,conv=%d,%d,%ld,%ld,,\n", g1.converged, g1.iterations, g1.n_f, g1.n_grad);
        std::fprintf(f_exp, "4,exp1_kappa49_hb,lam=6,conv=%d,%d,%ld,%ld,,\n", g2.converged, g2.iterations, g2.n_f, g2.n_grad);
        std::fprintf(f_exp, "4,exp1_kappa49_nag,lam=6,conv=%d,%d,%ld,%ld,,\n", g3.converged, g3.iterations, g3.n_f, g3.n_grad);
    }

    // Дослід 4.2: розбіжність при h = 2.1 / L (50 ітерацій)
    {
        GradResult g_div = gradient_method(noisy, lam_star, L, "gd", -1.0, 2.1 / L, 50, 1e-12);
        std::FILE* f_div = open_csv_utf8("outputs/exp4_divergence.csv");
        std::fprintf(f_div, "k,E,grad_norm\n");
        std::printf("  [Дослід 4.2] h=2.1/L (50 ітер.):");
        for (const auto& rw : g_div.rows) {
            std::fprintf(f_div, "%d,%.10e,%.10e\n", rw.k, rw.E, rw.grad);
            if (rw.k == 0 || rw.k == 10 || rw.k == 20 || rw.k == 30 || rw.k == 40 || rw.k == 49)
                std::printf(" E(%d)=%.3e", rw.k, rw.E);
        }
        std::printf("\n");
        std::fclose(f_div);
        std::fprintf(f_exp, "4,exp2_div_2.1_L,h=2.1/L,E(49)=%.6e,%d,%ld,%ld,,\n",
                     g_div.rows.back().E, g_div.iterations, g_div.n_f, g_div.n_grad);
    }

    // Дослід 4.3: вплив lam на PSNR
    {
        std::FILE* f_lam = open_csv_utf8("outputs/exp4_lambda_psnr.csv");
        std::fprintf(f_lam, "lambda,mse,psnr\n");
        std::printf("  [Дослід 4.3] Вплив lambda на PSNR:\n");
        for (double lv : {0.05, lam_star, 0.24, 1.0, 5.0}) {
            Image rec = tikhonov_reference(noisy, lv);
            double m = mse(rec, clean), p = psnr(rec, clean);
            std::printf("    lambda=%.4f -> MSE=%.10f, PSNR=%.4f дБ\n", lv, m, p);
            std::fprintf(f_lam, "%.6f,%.10f,%.4f\n", lv, m, p);
            std::fprintf(f_exp, "4,exp3_lambda_psnr,lam=%.4f,,0,0,0,%.10f,%.4f\n", lv, m, p);
        }
        std::fclose(f_lam);
    }

    // ---------------------------------------------------------
    // Лабораторна 5: умовна оптимізація в [0, 1]^n
    // ---------------------------------------------------------
    Violation v_raw = violation(raw);
    PGResult res_pg    = projected_gradient(raw, lam_star, L, false);
    PGResult res_fista = projected_gradient(raw, lam_star, L, true);
    PenaltyResult res_pen = penalty_method(raw, lam_star, L);
    write_png(res_pg.I,    "outputs/05_pg.png");
    write_png(res_fista.I, "outputs/05_fista.png");
    write_png(res_pen.I,   "outputs/05_penalty.png");

    std::printf("\n=== ЛАБОРАТОРНА 5: умовна оптимізація (поза [0,1] у raw: %d пікс., max=%.4f) ===\n",
                v_raw.count, v_raw.max_value);
    std::printf("  Проєкція градієнта: ітер=%3d  N_f=%3ld  N_g=%3ld  сума=%3ld  E=%.8f  ||G_h||=%.2e  PSNR=%.4f дБ\n",
                res_pg.iterations, res_pg.n_f, res_pg.n_grad, res_pg.n_f + res_pg.n_grad,
                res_pg.E, res_pg.G, psnr(res_pg.I, clean));
    std::printf("  FISTA:              ітер=%3d  N_f=%3ld  N_g=%3ld  сума=%3ld  E=%.8f  ||G_h||=%.2e  PSNR=%.4f дБ\n",
                res_fista.iterations, res_fista.n_f, res_fista.n_grad, res_fista.n_f + res_fista.n_grad,
                res_fista.E, res_fista.G, psnr(res_fista.I, clean));
    std::printf("  Штрафний метод:     кроків=%zu  N_f=%3ld  N_g=%3ld  сума=%3ld  E=%.8f  PSNR=%.4f дБ\n",
                res_pen.rows.size(), res_pen.n_f, res_pen.n_grad, res_pen.n_f + res_pen.n_grad,
                res_pen.E, psnr(res_pen.I, clean));

    std::FILE* f_conv5 = open_csv_utf8("outputs/lab5_convergence.csv");
    std::fprintf(f_conv5, "method,k,E,grad_map,violation,active\n");
    for (const auto& r : res_pg.rows)
        std::fprintf(f_conv5, "PG,%d,%.10f,%.10e,%.10e,%d\n", r.k, r.E, r.G, r.viol, r.active);
    for (const auto& r : res_fista.rows)
        std::fprintf(f_conv5, "FISTA,%d,%.10f,%.10e,%.10e,%d\n", r.k, r.E, r.G, r.viol, r.active);
    std::fclose(f_conv5);

    // Дослід 5.1: неправильний критерій зупинки ||grad E|| <= 1e-6 замість ||G_h|| <= 1e-6
    {
        double h = 1.0 / L;
        Image I = project(raw);
        long nf = 0, ng = 0;
        int it = 0;
        bool conv = false;
        double last_gn = 0.0;
        for (int k = 1; k <= 200; ++k) {
            Image g = energy_grad(I, raw, lam_star);
            ++ng;
            last_gn = l2_norm(g);
            it = k - 1;
            if (last_gn <= 1e-6) { conv = true; break; }
            for (size_t t = 0; t < I.px.size(); ++t)
                I.px[t] = std::min(std::max(I.px[t] - h * g.px[t], 0.0), 1.0);
            ++nf;
        }
        std::printf("  [Дослід 5.1] Зупинка за ||grad E||<=1e-6: it=%d, N_f=%ld, N_g=%ld, conv=%s, ||grad E||=%.4f\n",
                    it, nf, ng, conv ? "Так" : "Ні", last_gn);
        std::fprintf(f_exp, "5,exp1_wrong_stop,grad_E<=1e-6,conv=%d ||g||=%.4f,%d,%ld,%ld,,\n",
                     conv, last_gn, it, nf, ng);
    }

    // Дослід 5.2: множник зростання штрафу growth = 2 та 100
    PenaltyResult pen_g2   = penalty_method(raw, lam_star, L, 1.0, 2.0);
    PenaltyResult pen_g100 = penalty_method(raw, lam_star, L, 1.0, 100.0);
    std::printf("  [Дослід 5.2] growth=2: outer=%zu N_g=%ld viol=%.2e | growth=100: outer=%zu N_g=%ld viol=%.2e\n",
                pen_g2.rows.size(), pen_g2.n_grad, pen_g2.rows.back().viol,
                pen_g100.rows.size(), pen_g100.n_grad, pen_g100.rows.back().viol);
    std::fprintf(f_exp, "5,exp2_growth_2,growth=2,viol=%.3e,%zu,%ld,%ld,,\n",
                 pen_g2.rows.back().viol, pen_g2.rows.size(), pen_g2.n_f, pen_g2.n_grad);
    std::fprintf(f_exp, "5,exp2_growth_100,growth=100,viol=%.3e,%zu,%ld,%ld,,\n",
                 pen_g100.rows.back().viol, pen_g100.rows.size(), pen_g100.n_f, pen_g100.n_grad);

    // Дослід 5.3: ціна обумовленості штрафного методу
    std::printf("  [Дослід 5.3] Обумовленість штрафного методу (growth=10):\n");
    for (const auto& pr : res_pen.rows) {
        double L_phi = L + 2.0 * pr.r;
        double h_phi = 1.0 / L_phi;
        std::printf("    s=%d  r=%.0f  L(Phi_r)=%.4f  h=%.6e  viol=%.3e  outside=%d\n",
                    pr.s, pr.r, L_phi, h_phi, pr.viol, pr.outside);
        std::fprintf(f_exp, "5,exp3_conditioning,s=%d r=%.0f,L=%.4f h=%.3e,%d,%ld,%ld,,\n",
                     pr.s, pr.r, L_phi, h_phi, pr.s, pr.n_f, pr.n_grad);
    }

    // Дослід 5.4: карта активних обмежень (0 — на 0, 0.5 — вільний, 1 — на 1)
    {
        Image active_map(res_pg.I.h, res_pg.I.w, 0.5);
        int cnt0 = 0, cnt1 = 0, cnt_free = 0;
        for (size_t t = 0; t < res_pg.I.px.size(); ++t) {
            double v = res_pg.I.px[t];
            if (v <= 1e-12)        { active_map.px[t] = 0.0; ++cnt0; }
            else if (v >= 1.0 - 1e-12) { active_map.px[t] = 1.0; ++cnt1; }
            else                   { active_map.px[t] = 0.5; ++cnt_free; }
        }
        write_png(active_map, "outputs/05_active_map.png");
        std::printf("  [Дослід 5.4] Активні обмеження (PG): на 0 = %d, на 1 = %d, вільні = %d (всього = %zu)\n",
                    cnt0, cnt1, cnt_free, res_pg.I.px.size());
        std::fprintf(f_exp, "5,exp4_active_map,tol=1e-12,zero=%d one=%d free=%d,0,0,0,,\n",
                     cnt0, cnt1, cnt_free);
    }

    std::fclose(f_exp);
    return 0;
}
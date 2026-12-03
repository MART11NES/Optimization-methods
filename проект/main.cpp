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

int main() {
#ifdef _WIN32
    SetConsoleOutputCP(65001);
#endif
    std::filesystem::create_directories("outputs");

    // ==================== ЧАСТИНА 0: ПІДГОТОВКА ====================
    std::printf("=== ЧАСТИНА 0: ПІДГОТОВКА (Варіант %d) ===\n", STUDENT_ID);
    std::printf("seed = %llu\n", static_cast<unsigned long long>(SEED));

    Rng rng_test(SEED);
    std::printf("Перші 6 нормальних чисел: ");
    for (int i = 0; i < 6; ++i) std::printf("%.6f ", rng_test.normal());
    std::printf("\n");

    Image clean = clean_image(IMG_SIZE);
    Noisy data = add_noise(clean, NOISE_SIGMA, SEED);
    const Image& raw = data.raw;
    const Image& noisy = data.noisy;

    write_png(clean, "outputs/00_clean.png");
    write_png(noisy, "outputs/00_noisy.png");

    std::printf("MSE шумного  = %.8f\n", mse(noisy, clean));
    std::printf("PSNR шумного = %.4f дБ\n", psnr(noisy, clean));
    Violation v_raw = violation(raw);
    std::printf("Сире поза [0,1]: %d пікселів\n", v_raw.count);

    // ==================== ЛАБОРАТОРНА 1: СВЕНН ====================
    std::printf("\n=== ЛАБОРАТОРНА 1: МЕТОД СВЕННА ===\n");
    const double LO1 = 0.05, HI1 = 8.0;
    Oracle oracle1([&](double sigma) {
        double c = std::min(std::max(sigma, LO1), HI1);
        return mse(gaussian_blur(noisy, c), clean) + 1000.0 * (sigma - c) * (sigma - c);
    });

    SvennResult res_svenn = svenn(oracle1, X0, DELTA0, LO1, HI1);
    std::printf("Відрізок Свенна = [%.4f; %.4f], довжина = %.4f, N_f = %ld\n",
                res_svenn.a, res_svenn.b, res_svenn.b - res_svenn.a, res_svenn.n_f);

    std::ofstream f_curve1("outputs/lab1_curve.csv");
    f_curve1 << "sigma;f\n";
    for (int i = 0; i < 200; ++i) {
        double s = LO1 + (HI1 - LO1) * i / 199.0;
        f_curve1 << s << ";" << oracle1.peek(s) << "\n";
    }
    std::ofstream f_pts1("outputs/lab1_points.csv");
    f_pts1 << "k;x;f;delta;p;comment\n";
    for (const auto& r : res_svenn.rows)
        f_pts1 << r.k << ";" << r.x << ";" << r.f << ";" << r.delta << ";" << r.p << ";" << r.comment << "\n";

    // ==================== ЛАБОРАТОРНА 2: ОДНОВИМІРНИЙ ПОШУК ====================
    std::printf("\n=== ЛАБОРАТОРНА 2: ДИХОТОМІЯ І ЗОЛОТИЙ ПЕРЕРІЗ ===\n");
    oracle1.reset();
    SearchResult res_d = dichotomy(oracle1, res_svenn.a, res_svenn.b, EPS);
    oracle1.reset();
    SearchResult res_g = golden_section(oracle1, res_svenn.a, res_svenn.b, EPS);

    std::printf("Дихотомія:       sigma* = %.6f, ітер = %2d, N_f = %ld\n",
                res_d.x, res_d.iterations, res_d.n_f);
    std::printf("Золотий переріз: sigma* = %.6f, ітер = %2d, N_f = %ld\n",
                res_g.x, res_g.iterations, res_g.n_f);

    double sigma_star = res_g.x;
    Image restored2 = gaussian_blur(noisy, sigma_star);
    write_png(restored2, "outputs/lab2_restored.png");
    std::printf("PSNR після лаб. 2 = %.4f дБ\n", psnr(restored2, clean));

    // ==================== ЛАБОРАТОРНА 3: НЕЛДЕР—МІД І ПАУЕЛЛ ====================
    std::printf("\n=== ЛАБОРАТОРНА 3: БІЛАТЕРАЛЬНИЙ ФІЛЬТР ===\n");
    Oracle2 oracle3([&](double ss, double sr) {
        double css = std::min(std::max(ss, 0.3), 5.0);
        double csr = std::min(std::max(sr, 0.01), 1.0);
        double val = mse(bilateral_filter(noisy, css, csr), clean);
        return val + 1000.0 * ((ss - css) * (ss - css) + (sr - csr) * (sr - csr));
    });

    double theta0_a = std::min(std::max(2.0 * sigma_star, 0.5), 4.0);
    double theta0_b = std::min(std::max(0.15 + 0.1 * NOISE_SIGMA, 0.02), 0.9);
    std::printf("theta0 = (%.4f; %.4f)\n", theta0_a, theta0_b);

    NMResult res_nm = nelder_mead(oracle3, theta0_a, theta0_b, SIMPLEX_STEP);
    oracle3.reset();
    PowellResult res_pw = powell(oracle3, theta0_a, theta0_b);

    std::printf("Нелдер—Мід: theta* = (%.4f; %.4f), ітер = %d, N_f = %ld\n",
                res_nm.a, res_nm.b, res_nm.iterations, res_nm.n_f);
    std::printf("Пауелл:     theta* = (%.4f; %.4f), циклів = %d, N_f = %ld\n",
                res_pw.a, res_pw.b, res_pw.cycles, res_pw.n_f);

    double best_a = (res_nm.f <= res_pw.f) ? res_nm.a : res_pw.a;
    double best_b = (res_nm.f <= res_pw.f) ? res_nm.b : res_pw.b;
    Image restored3 = bilateral_filter(noisy, best_a, best_b);
    write_png(restored3, "outputs/lab3_restored.png");
    std::printf("PSNR після лаб. 3 = %.4f дБ\n", psnr(restored3, clean));

    // Експорт сітки ліній рівня та траєкторій
    std::ofstream f_grid3("outputs/lab3_contours.csv");
    f_grid3 << "sr\\ss";
    for (int i = 0; i < 40; ++i) f_grid3 << ";" << (0.3 + (5.0 - 0.3) * i / 39.0);
    f_grid3 << "\n";
    for (int j = 0; j < 40; ++j) {
        double sr = 0.01 + (1.0 - 0.01) * j / 39.0;
        f_grid3 << sr;
        for (int i = 0; i < 40; ++i) {
            double ss = 0.3 + (5.0 - 0.3) * i / 39.0;
            f_grid3 << ";" << oracle3.peek(ss, sr);
        }
        f_grid3 << "\n";
    }

    // ==================== ЛАБОРАТОРНА 4: ГРАДІЄНТНІ МЕТОДИ ====================
    std::printf("\n=== ЛАБОРАТОРНА 4: ГРАДІЄНТНІ МЕТОДИ ===\n");
    {
        std::mt19937 gen(0);
        std::normal_distribution<double> nd(0.0, 1.0);
        Image u(9, 7), px(9, 7), py(9, 7);
        for (size_t t = 0; t < u.px.size(); ++t) {
            u.px[t] = nd(gen); px.px[t] = nd(gen); py.px[t] = nd(gen);
        }
        Field g = grad_xy(u);
        Image div_p = divergence(px, py);
        double left = 0.0, right = 0.0;
        for (size_t t = 0; t < u.px.size(); ++t) {
            left += g.x.px[t] * px.px[t] + g.y.px[t] * py.px[t];
            right -= u.px[t] * div_p.px[t];
        }
        std::printf("Перевірка спряженості (нев'язка): %.2e\n", std::fabs(left - right));
    }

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

    Image I_star = tikhonov_reference(noisy, lam_star);
    double E_star = energy(I_star, noisy, lam_star);
    std::printf("lambda* = %.6f, L = %.6f, kappa = %.4f, E* = %.6f\n", lam_star, L, L, E_star);
    std::printf("beta_opt (кулька) = %.4f, beta_opt (Нестеров) = %.4f\n", beta_hb_opt, beta_nag_opt);

    struct Run4 { const char* name; GradResult res; };
    std::vector<Run4> runs4{
        {"Спуск, h=1/L",        gradient_method(noisy, lam_star, L, "gd",     -1.0,         -1.0, 200, 1e-6, &I_star)},
        {"Спуск, Армійо",       gradient_method(noisy, lam_star, L, "armijo", -1.0,         -1.0, 200, 1e-6, &I_star)},
        {"Кулька, опт. beta",   gradient_method(noisy, lam_star, L, "hb",     beta_hb_opt,  -1.0, 200, 1e-6, &I_star)},
        {"Кулька, beta=0.9",    gradient_method(noisy, lam_star, L, "hb",     0.9,          -1.0, 200, 1e-6, &I_star)},
        {"Нестеров, опуклий",   gradient_method(noisy, lam_star, L, "nag",    -1.0,         -1.0, 200, 1e-6, &I_star)},
        {"Нестеров, с. оп.",    gradient_method(noisy, lam_star, L, "nag",    beta_nag_opt, -1.0, 200, 1e-6, &I_star)},
    };

    for (const auto& r : runs4) {
        std::printf("%-20s ітер=%3d  N_f=%3ld  N_g=%3ld  E=%.8f  збігся=%s\n",
                    r.name, r.res.iterations, r.res.n_f, r.res.n_grad, r.res.E,
                    r.res.converged ? "так" : "ні");
    }

    Image restored4 = project(runs4.back().res.I);
    write_png(restored4, "outputs/lab4_restored.png");
    std::printf("PSNR після лаб. 4 = %.4f дБ\n", psnr(restored4, clean));

    std::ofstream f_conv4("outputs/lab4_convergence.csv");
    f_conv4 << "method;k;E;E_minus_Estar;grad;dist\n";
    for (const auto& r : runs4) {
        for (const auto& row : r.res.rows)
            f_conv4 << r.name << ";" << row.k << ";" << row.E << ";" << (row.E - E_star)
                    << ";" << row.grad << ";" << row.dist << "\n";
    }

    // ==================== ЛАБОРАТОРНА 5: УМОВНА ОПТИМІЗАЦІЯ ====================
    std::printf("\n=== ЛАБОРАТОРНА 5: УМОВНА ОПТИМІЗАЦІЯ ===\n");
    Image unconstrained = tikhonov_reference(raw, lam_star);
    Violation v_unc = violation(unconstrained);
    std::printf("Безумовний розв'язок поза Omega: %d пікселів, макс. порушення = %.6f\n",
                v_unc.count, v_unc.max_value);

    PGResult res_pg = projected_gradient(raw, lam_star, L, false);
    PGResult res_fista = projected_gradient(raw, lam_star, L, true);
    PenaltyResult res_pen = penalty_method(raw, lam_star, L);

    Violation v_pen = violation(res_pen.I);
    std::printf("Проєкція градієнта: ітер=%d, разом=%ld, E=%.8f, порушення=%.1f\n",
                res_pg.iterations, res_pg.n_f + res_pg.n_grad, res_pg.E, res_pg.rows.back().viol);
    std::printf("FISTA:              ітер=%d, разом=%ld, E=%.8f, порушення=%.1f\n",
                res_fista.iterations, res_fista.n_f + res_fista.n_grad, res_fista.E, res_fista.rows.back().viol);
    std::printf("Штрафи:             зовн=%zu, разом=%ld, E=%.8f, поза Omega=%d, порушення=%.2e\n",
                res_pen.rows.size(), res_pen.n_f + res_pen.n_grad, res_pen.E, v_pen.count, v_pen.max_value);

    write_png(res_pg.I, "outputs/lab5_restored.png");
    std::printf("PSNR після лаб. 5 = %.4f дБ\n", psnr(res_pg.I, clean));

    std::ofstream f_conv5("outputs/lab5_convergence.csv");
    f_conv5 << "method;k;E;G;active;violation\n";
    for (const auto& row : res_pg.rows)
        f_conv5 << "PG;" << row.k << ";" << row.E << ";" << row.G << ";" << row.active << ";" << row.viol << "\n";
    for (const auto& row : res_fista.rows)
        f_conv5 << "FISTA;" << row.k << ";" << row.E << ";" << row.G << ";" << row.active << ";" << row.viol << "\n";

    return 0;
}
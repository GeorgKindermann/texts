// /opt/gcc-16/bin/g++-16 -O3 -march=native -Wall -Wextra -Wconversion -std=c++26 -freflection -Wl,-rpath,/opt/gcc-16/lib64 prg.cc
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <numbers>
#include <optional>
#include <print>
#include <span>
#include <stdexcept>
#include <string_view>

namespace stem_taper {

// ==============================================================================
// MODUL 1: BASIS-STRUKTUR, 1-PUNKT-MODELL & ANALYTISCHE AUSWERTUNG
// (Eigenständig lauffähig ohne externe Bibliotheken oder 2-Punkt-Erweiterung)
// ==============================================================================

enum class Species : std::uint8_t {
    PiAb, AbAl, PiSy, LaDe, PiSt, PsMe, PiCe, PiNi, FaSy, QuSp, FrSp, AcSp, PoTr
};

using BarkCoef = std::array<double, 3>; // (alpha, beta, gamma) [cm]

struct TaperProfile {
    double H{};      // Gesamthöhe [m]
    double dr{};     // Referenzdurchmesser [cm]
    double hw{};     // Inflexionspunkt H_ip [m]
    double c0{};     // Basisdurchmesser bei h = 0 [cm]
    double dw{};     // Durchmesser am Inflexionspunkt d_ip [cm]
    double dt{};     // Wipfeldurchmesser d_t [cm]
    double a{};      // Skalierung oberes Segment
    double b{};      // Formexponent oberes Segment
    double c1{};     // Skalierung unteres Segment
    double c2{};     // Formexponent unteres Segment
    std::optional<BarkCoef> bark{};
};

constexpr double plogis(double x) noexcept {
    return 1.0 / (1.0 + std::exp(-std::clamp(x, -30.0, 30.0)));
}

template <typename Func>
constexpr double bisect(Func&& func, double a, double b, double tol = 1e-10, int maxiter = 100) noexcept {
    double fa = func(a);
    double fb = func(b);
    if (fa == 0.0) return a;
    if (fb == 0.0) return b;
    double lo = a, hi = b, flo = fa;
    for (int i = 0; i < maxiter; ++i) {
        double mid = 0.5 * (lo + hi);
        double fmid = func(mid);
        if (std::abs(fmid) <= tol || 0.5 * (hi - lo) <= tol) return mid;
        if ((flo < 0.0 && fmid < 0.0) || (flo > 0.0 && fmid > 0.0)) {
            lo = mid;
            flo = fmid;
        } else {
            hi = mid;
        }
    }
    return 0.5 * (lo + hi);
}

constexpr double terminal_diameter(double H, double dt_max) noexcept {
    const double dt_0 = std::min(0.1, 0.25 * dt_max);
    if (H >= 1.3) return dt_max;
    const double t = (1.3 - H) / 1.3;
    return dt_0 + (dt_max - dt_0) * (1.0 - t * t);
}

constexpr double dbh_to_dr(double dbh, double H, double dt_max) noexcept {
    if (H < 1.3) return terminal_diameter(H, dt_max) + H;
    return std::max(dbh, terminal_diameter(H, dt_max)) + 1.3;
}

constexpr double dr_to_dbh(double dr, double H) noexcept {
    return H < 1.3 ? 0.0 : std::max(0.0, dr - 1.3);
}

constexpr TaperProfile fit_taper_1pt(
    double H, double dr, double dt_max,
    std::array<double, 2> hip,
    std::array<double, 3> b_coef,
    std::array<double, 3> c2_coef,
    std::optional<BarkCoef> bark = std::nullopt,
    double max_c0_factor = 1.8)
{
    if (H <= 0.0) throw std::invalid_argument("Baumhöhe H muss > 0 sein.");
    if (dr <= 0.0) throw std::invalid_argument("Referenzdurchmesser dr muss > 0 sein.");

    const double dt = terminal_diameter(H, dt_max);
    const double hw = std::clamp(hip[0] * std::pow(1.0 + H, hip[1]) - hip[0], 0.01 * H, 0.85 * H);

    const double H_eff  = std::max(1.3, H);
    const double b_exp  = std::clamp(plogis(b_coef[0]  + b_coef[1]  / H_eff         + b_coef[2]  * std::log1p(dr)), 0.08, 0.92);
    double       c2_exp = std::clamp(plogis(c2_coef[0] + c2_coef[1] * std::log1p(H) + c2_coef[2] * std::log1p(dr)), 0.08, 0.92);
    const double limit_c0 = max_c0_factor * dr;

    if (H <= 1.3 + 1e-6) {
        const double c0    = std::min(std::max(dt + 1e-4, dr), limit_c0);
        const double denom = 1.0 + (b_exp * hw) / (c2_exp * (H - hw));
        const double a     = (c0 - dt) / (denom * std::pow(H - hw, b_exp));
        const double dw    = a * std::pow(H - hw, b_exp) + dt;
        const double sw    = -a * b_exp * std::pow(H - hw, b_exp - 1.0);
        const double c1    = sw / (c2_exp * std::pow(hw, c2_exp - 1.0));
        return TaperProfile{H, dr, hw, c0, dw, dt, a, b_exp, c1, c2_exp, bark};
    }

    constexpr double h1 = 1.3;
    const double denom  = 1.0 + (b_exp * hw) / (c2_exp * (H - hw));
    const double d1_min = dt + (H / denom) * std::pow((H - 1.3) / (H - hw), b_exp);
    const double d1     = std::max(d1_min, dr - 1.3);

    double a{}, dw{}, sw{}, c1{}, c0{};
    if (h1 <= hw) {
        double omega = (b_exp * hw) / (c2_exp * (H - hw)) * (1.0 - std::pow(h1 / hw, c2_exp));
        dw = (d1 + dt * omega) / (1.0 + omega);
        a  = (dw - dt) / std::pow(H - hw, b_exp);
        sw = -a * b_exp * std::pow(H - hw, b_exp - 1.0);
        c1 = sw / (c2_exp * std::pow(hw, c2_exp - 1.0));
        c0 = dw - c1 * std::pow(hw, c2_exp);

        if (c0 > limit_c0) {
            c0 = limit_c0;
            auto f_c2 = [&](double c2_t) noexcept {
                const double om  = (b_exp * hw) / (c2_t * (H - hw)) * (1.0 - std::pow(h1 / hw, c2_t));
                const double tdw = (d1 + dt * om) / (1.0 + om);
                const double ta  = (tdw - dt) / std::pow(H - hw, b_exp);
                const double tsw = -ta * b_exp * std::pow(H - hw, b_exp - 1.0);
                return tdw - (tsw / (c2_t * std::pow(hw, c2_t - 1.0))) * std::pow(hw, c2_t) - limit_c0;
            };
            const double el = f_c2(0.01), eh = f_c2(1.0);
            if ((el < 0.0 && eh > 0.0) || (el > 0.0 && eh < 0.0)) {
                c2_exp = bisect(f_c2, 0.01, 1.0);
                omega  = (b_exp * hw) / (c2_exp * (H - hw)) * (1.0 - std::pow(h1 / hw, c2_exp));
                dw = (d1 + dt * omega) / (1.0 + omega);
                a  = (dw - dt) / std::pow(H - hw, b_exp);
                sw = -a * b_exp * std::pow(H - hw, b_exp - 1.0);
                c1 = sw / (c2_exp * std::pow(hw, c2_exp - 1.0));
            } else {
                c2_exp = 1.0;
                c1 = (d1 - c0) / h1;
                dw = c0 + c1 * hw;
                a  = (dw - dt) / std::pow(H - hw, b_exp);
            }
        }
    } else {
        a  = (d1 - dt) / std::pow(H - h1, b_exp);
        dw = a * std::pow(H - hw, b_exp) + dt;
        sw = -a * b_exp * std::pow(H - hw, b_exp - 1.0);
        c1 = sw / (c2_exp * std::pow(hw, c2_exp - 1.0));
        c0 = dw - c1 * std::pow(hw, c2_exp);

        if (c0 > limit_c0) {
            c0 = limit_c0;
            c2_exp = std::clamp((sw * hw) / (dw - c0), 0.01, 1.0);
            c1 = (dw - c0) / std::pow(hw, c2_exp);
        }
    }

    return TaperProfile{H, dr, hw, c0, dw, dt, a, b_exp, c1, c2_exp, bark};
}

constexpr double double_bark_thickness(const TaperProfile& p, double d_ob) {
    if (!p.bark) throw std::invalid_argument("Keine Rindenkoeffizienten übergeben.");
    const auto [alpha, beta, gamma] = *p.bark;
    return std::max(0.0, alpha + beta * d_ob + gamma * d_ob * d_ob);
}

constexpr double diameter_at_height(const TaperProfile& p, double h, bool under_bark = false) {
    if (h < 0.0 || h > p.H) return 0.0;
    const double d_ob = (h <= p.hw)
        ? p.c0 + p.c1 * std::pow(h, p.c2)
        : p.a * std::pow(p.H - h, p.b) + p.dt;
    return under_bark ? std::max(0.0, d_ob - double_bark_thickness(p, d_ob)) : d_ob;
}

constexpr double height_at_diameter(const TaperProfile& p, double d_target, bool under_bark = false) {
    double d_ob = d_target;
    if (under_bark) {
        if (!p.bark) throw std::invalid_argument("Keine Rindenkoeffizienten übergeben.");
        const auto [alpha, beta, gamma] = *p.bark;
        if (std::abs(gamma) < 1e-12) {
            d_ob = (d_ob + alpha) / (1.0 - beta);
        } else {
            const double disc = std::max(0.0, (1.0 - beta) * (1.0 - beta) - 4.0 * gamma * (alpha + d_ob));
            d_ob = ((1.0 - beta) - std::sqrt(disc)) / (2.0 * gamma);
        }
    }
    if (d_ob >= p.c0) return 0.0;
    if (d_ob <= p.dt) return p.H;
    if (d_ob >= p.dw) {
        return std::clamp(std::pow((d_ob - p.c0) / std::min(-1e-12, p.c1), 1.0 / p.c2), 0.0, p.hw);
    }
    return std::clamp(p.H - std::pow((d_ob - p.dt) / std::max(1e-12, p.a), 1.0 / p.b), p.hw, p.H);
}

constexpr double segment_volume(const TaperProfile& p, double h1, double h2, bool under_bark = false) {
    const double hs = std::max(0.0, std::min(p.H, h1));
    const double he = std::max(0.0, std::min(p.H, h2));
    if (hs >= he) return 0.0;

    if (hs < p.hw && he > p.hw) {
        return segment_volume(p, hs, p.hw, under_bark) + segment_volume(p, p.hw, he, under_bark);
    }

    constexpr double factor = std::numbers::pi / 40000.0;
    const bool is_basal = (he <= p.hw);

    if (!under_bark) {
        if (is_basal) {
            auto F_low = [&](double h) noexcept {
                return p.c0 * p.c0 * h
                     + (2.0 * p.c0 * p.c1 * std::pow(h, p.c2 + 1.0)) / (p.c2 + 1.0)
                     + (p.c1 * p.c1 * std::pow(h, 2.0 * p.c2 + 1.0)) / (2.0 * p.c2 + 1.0);
            };
            return factor * (F_low(he) - F_low(hs));
        } else {
            auto F_up = [&](double h) noexcept {
                return p.dt * p.dt * h
                     - (2.0 * p.a * p.dt * std::pow(p.H - h, p.b + 1.0)) / (p.b + 1.0)
                     - (p.a * p.a * std::pow(p.H - h, 2.0 * p.b + 1.0)) / (2.0 * p.b + 1.0);
            };
            return factor * (F_up(he) - F_up(hs));
        }
    } else {
        if (!p.bark) throw std::invalid_argument("Keine Rindenkoeffizienten übergeben.");
        const auto [alpha, beta, gamma] = *p.bark;
        const std::array<double, 5> A{
            alpha * alpha,
            -2.0 * alpha * (1.0 - beta),
            (1.0 - beta) * (1.0 - beta) + 2.0 * alpha * gamma,
            -2.0 * gamma * (1.0 - beta),
            gamma * gamma
        };
        constexpr double binom[5][5] = {
            {1, 0, 0, 0, 0},
            {1, 1, 0, 0, 0},
            {1, 2, 1, 0, 0},
            {1, 3, 3, 1, 0},
            {1, 4, 6, 4, 1}
        };
        if (is_basal) {
            double se = 0.0, ss = 0.0;
            for (int n = 0; n <= 4; ++n) {
                for (int k = 0; k <= n; ++k) {
                    const double bc = binom[n][k] * std::pow(p.c0, n - k) * std::pow(p.c1, k) / (k * p.c2 + 1.0);
                    se += A[n] * bc * std::pow(he, k * p.c2 + 1.0);
                    ss += A[n] * bc * std::pow(hs, k * p.c2 + 1.0);
                }
            }
            return factor * (se - ss);
        } else {
            const double z1 = p.H - hs, z2 = p.H - he;
            double sz1 = 0.0, sz2 = 0.0;
            for (int n = 0; n <= 4; ++n) {
                for (int k = 0; k <= n; ++k) {
                    const double bc = binom[n][k] * std::pow(p.dt, n - k) * std::pow(p.a, k) / (k * p.b + 1.0);
                    sz1 += A[n] * bc * std::pow(z1, k * p.b + 1.0);
                    sz2 += A[n] * bc * std::pow(z2, k * p.b + 1.0);
                }
            }
            return factor * (sz1 - sz2);
        }
    }
}

constexpr double total_volume(const TaperProfile& p, bool under_bark = false) {
    return segment_volume(p, 0.0, p.H, under_bark);
}

constexpr double form_factor_hohenadl(const TaperProfile& p) {
    const double d01 = diameter_at_height(p, 0.1 * p.H);
    return total_volume(p) / ((std::numbers::pi / 40000.0) * d01 * d01 * p.H);
}

constexpr double form_factor_basal(const TaperProfile& p) {
    return total_volume(p) / ((std::numbers::pi / 40000.0) * p.c0 * p.c0 * p.H);
}

// ==============================================================================
// MODUL 1B: KOEFFIZIENTEN FÜR DAS 1-PUNKT-MODELL & RINDENPARAMETER (13 ARTEN)
// ==============================================================================
  
struct Params1Pt {
    std::string_view code;
    std::string_view name;
    double dt_max;
    std::array<double, 2> hip;
    std::array<double, 3> b;
    std::array<double, 3> c2;
    BarkCoef bark;
    double sigma_v;
};

inline constexpr std::array<Params1Pt, 20> COEF_1PT = {{
    {"PiAb", "Picea abies",           0.80, {1.8104, 0.3590}, {-4.8380, 21.1273,  1.3035}, {12.6104,  5.1364, -7.6961}, {0.085149, 0.060934, -0.000228}, 0.0688},
    {"AbAl", "Abies alba",            0.80, {0.1500, 0.9468}, {-5.4767, 25.4514,  1.3096}, { 0.1854, -0.6681, -0.9167}, {0.085149, 0.060934, -0.000228}, 0.0771},
    {"PiSy", "Pinus sylvestris",      0.80, {3.5194, 0.1500}, {-0.0950,  2.8227,  0.2740}, { 6.1584, -1.7073, -0.3100}, {0.228020, 0.058820, -0.000180}, 0.0732},
    {"LaDe", "Larix decidua",         0.70, {4.3932, 0.1935}, {-2.1600, 11.1569,  0.7310}, {10.6085,  3.4870, -6.0336}, {0.326450, 0.088230, -0.000370}, 0.0800},
    {"PiSt", "Pinus strobus",         0.80, {0.6770, 0.5564}, {-1.1719,  6.3766,  0.3963}, { 6.5055, -0.0057, -1.7366}, {0.228020, 0.058820, -0.000180}, 0.0618},
    {"PsMe", "Pseudotsuga menziesii", 0.80, {0.1500, 0.8762}, {-1.4691,  2.3351,  0.7372}, { 2.8018,  0.4876, -1.2787}, {0.085149, 0.060934, -0.000228}, 0.0719},
    {"PiCe", "Pinus cembra",          0.80, {0.1500, 0.8300}, { 0.7401,  0.6449,  0.0185}, { 4.7587, -0.7011,  0.0024}, {0.228020, 0.058820, -0.000180}, 0.0891},
    {"PiNi", "Pinus nigra",           0.80, {5.6077, 0.1500}, {-1.4346, -0.1071,  0.5868}, {-5.2381,  0.1864,  0.4389}, {0.244970, 0.097770, -0.000230}, 0.0781},
    {"ThPl", "Thuja plicata",         0.80, {0.1500, 0.8405}, {-2.9320, -0.0843,  1.1100}, {-0.8011,  0.0819,  0.1359}, {0.085149, 0.060934, -0.000228}, 0.1024},
    {"PiMu", "Pinus mugo",            0.80, {0.1500, 0.8355}, { 0.5130,  0.0932, -0.1485}, {-0.7222,  0.0096,  0.0463}, {0.228020, 0.058820, -0.000180}, 0.0675},
    {"AbGr", "Abies grandis",         0.80, {4.0211, 0.2114}, {-0.6126, -0.0170,  0.2247}, {-1.0597,  0.0126,  0.0007}, {0.085149, 0.060934, -0.000228}, 0.0626},
    {"ChSp", "Chamaecyparis",         0.80, {2.4303, 0.1500}, {-1.0407, -0.0085,  0.2924}, {-1.7404,  0.0222,  0.0457}, {0.085149, 0.060934, -0.000228}, 0.1111},
    {"FaSy", "Fagus sylvatica",       0.35, {5.2195, 0.1500}, {-1.9775, 16.0706,  0.5255}, { 1.9633, -2.7408,  0.1885}, {0.143690, 0.032120,  0.000010}, 0.0790},
    {"QuSp", "Quercus spp.",          0.50, {0.1500, 0.9036}, {-0.7010,  5.3098,  0.2638}, {-1.0483,  0.6681,  0.7036}, {0.443740, 0.068080, -0.000240}, 0.0710},
    {"JuRe", "Juglans regia",         0.45, {0.1714, 0.9500}, {-2.2069,  0.0744,  1.2072}, {-4.7807,  0.2204,  1.1808}, {0.371420, 0.056600,  0.000030}, 0.0770},
    {"PoTr", "Populus tremula",       0.35, {1.4383, 0.1693}, { 1.1180,  0.0189,  0.2944}, {-0.3232, -0.5021,  0.4009}, {0.143690, 0.032120,  0.000010}, 0.0729},
    {"FrSp", "Fraxinus spp.",         0.50, {5.6667, 0.1500}, {-0.2698,  0.1464,  0.2984}, {-1.7679,  0.4031,  0.7977}, {0.371420, 0.056600,  0.000030}, 0.0741},
    {"BePe", "Betula pendula",        0.35, {2.2448, 0.3787}, {-0.2252, -0.0259,  0.3829}, {-0.8365, -0.0228, -0.0685}, {0.160490, 0.054820, -0.000040}, 0.0831},
    {"AcSp", "Acer spp.",             0.40, {1.4383, 0.1693}, { 0.7953, -0.0007,  0.0951}, {-2.1863,  0.0740,  0.1611}, {0.165650, 0.044560,  0.000020}, 0.0618},
    {"CaSa", "Castanea sativa",       0.45, {4.1547, 0.1500}, { 0.1219, -0.0536,  0.4368}, {-1.5633, -0.2537, -0.2093}, {0.443740, 0.068080, -0.000240}, 0.0911}
}};

constexpr const Params1Pt& get_params_1pt(Species sp) noexcept {
    return COEF_1PT[static_cast<std::size_t>(sp)];
}

constexpr TaperProfile fit_taper_species_1pt(
    Species sp, double H, double dr,
    bool use_default_bark = true,
    std::optional<BarkCoef> bark = std::nullopt,
    double max_c0_factor = 1.8)
{
    const auto& p = get_params_1pt(sp);
    const auto b_par = bark ? bark : (use_default_bark ? std::optional<BarkCoef>{p.bark} : std::nullopt);
    return fit_taper_1pt(H, dr, p.dt_max, p.hip, p.b, p.c2, b_par, max_c0_factor);
}

// ==============================================================================
// MODUL 2A: ERWEITERUNG FÜR d0.3H (ALLE 13 ARTEN)
// (Benötigt Modul 1 & Modul 1B; unabhängig von Modul 2B)
// ==============================================================================

#ifndef STEM_TAPER_2PT_CORE
#define STEM_TAPER_2PT_CORE

constexpr double c2_2pt(double x) noexcept {
    return 0.12 + 0.78 * plogis(x);
}

constexpr double w2_weight(double kap0, double kap1, double h2, double H) noexcept {
    return 0.20 + 0.80 * plogis(kap0 + kap1 * (h2 / H - 0.30));
}

constexpr TaperProfile fit_taper_2pt_given_c2(
    double H, double dr, double d2_eff, double h2,
    double dt_max, std::array<double, 2> hip, double c2_exp,
    std::optional<BarkCoef> bark = std::nullopt,
    double max_c0_factor = 1.8)
{
    const double dt = terminal_diameter(H, dt_max);
    const double hw = std::clamp(hip[0] * std::pow(1.0 + H, hip[1]) - hip[0], 0.01 * H, 0.85 * H);
    const double limit_c0 = max_c0_factor * dr;

    const double h1 = 1.3;
    const double d1 = std::max(dt, dr - 1.3);

    double a{}, b_opt{}, dw{}, sw{}, c1{}, c0{};
    if (h1 < hw && h2 >= hw) {
        auto err_b = [&](double b_t) noexcept {
            const double a_t  = (d2_eff - dt) / std::pow(std::max(1e-6, H - h2), b_t);
            const double dw_t = a_t * std::pow(H - hw, b_t) + dt;
            const double sw_t = -a_t * b_t * std::pow(H - hw, b_t - 1.0);
            const double c1_t = sw_t / (c2_exp * std::pow(hw, c2_exp - 1.0));
            const double c0_t = dw_t - c1_t * std::pow(hw, c2_exp);
            return (c0_t + c1_t * std::pow(h1, c2_exp)) - d1;
        };
        constexpr double b_lo = 1e-4, b_hi = 4.0;
        const double el = err_b(b_lo), eh = err_b(b_hi);
        b_opt = ((el < 0.0 && eh > 0.0) || (el > 0.0 && eh < 0.0))
            ? bisect(err_b, b_lo, b_hi)
            : (std::abs(el) < std::abs(eh) ? b_lo : b_hi);
        a  = (d2_eff - dt) / std::pow(std::max(1e-6, H - h2), b_opt);
        dw = a * std::pow(H - hw, b_opt) + dt;
        sw = -a * b_opt * std::pow(H - hw, b_opt - 1.0);
        c1 = sw / (c2_exp * std::pow(hw, c2_exp - 1.0));
        c0 = dw - c1 * std::pow(hw, c2_exp);
    } else if (h1 >= hw) {
        b_opt = std::clamp(std::log(std::max(1e-6, d2_eff - dt) / std::max(1e-6, d1 - dt)) / std::log((H - h2) / (H - h1)), 0.05, 1.5);
        a  = (d1 - dt) / std::pow(std::max(1e-6, H - h1), b_opt);
        dw = a * std::pow(H - hw, b_opt) + dt;
        sw = -a * b_opt * std::pow(H - hw, b_opt - 1.0);
        c1 = sw / (c2_exp * std::pow(hw, c2_exp - 1.0));
        c0 = dw - c1 * std::pow(hw, c2_exp);
    } else {
        c1 = (d2_eff - d1) / (std::pow(h2, c2_exp) - std::pow(h1, c2_exp));
        c0 = d1 - c1 * std::pow(h1, c2_exp);
        dw = c0 + c1 * std::pow(hw, c2_exp);
        sw = c1 * c2_exp * std::pow(hw, c2_exp - 1.0);
        b_opt = std::clamp((-sw * (H - hw)) / std::max(1e-6, dw - dt), 0.35, 1.5);
        a  = (dw - dt) / std::pow(std::max(1e-6, H - hw), b_opt);
    }

    if (c0 > limit_c0) {
        c0 = limit_c0;
        c1 = (dw - c0) / std::pow(hw, c2_exp);
    }

    return TaperProfile{H, dr, hw, c0, dw, dt, a, b_opt, c1, c2_exp, bark};
}
#endif // STEM_TAPER_2PT_CORE

struct ParamsD03 {
    std::array<double, 2> c2;
    double kap0;
    double sigma_v;
};

inline constexpr std::array<ParamsD03, 20> COEF_D03 = {{
    {{ 18.8517, -5.6111}, -0.2548, 0.0338}, // PiAb
    {{ 12.6259, -4.6295}, -0.2992, 0.0500}, // AbAl
    {{  3.9704, -2.4333}, -0.8997, 0.0437}, // PiSy
    {{  9.2381, -3.6541},  0.0711, 0.0340}, // LaDe
    {{  7.3866, -2.5175}, -0.3184, 0.0332}, // PiSt
    {{  9.7252, -3.6067}, -0.1214, 0.0355}, // PsMe
    {{  1.0102, -0.4322},  0.0643, 0.0456}, // PiCe
    {{ -2.9645, -0.4382}, -0.5109, 0.0369}, // PiNi
    {{ -0.7357, -0.1032},  0.1088, 0.0459}, // ThPl
    {{ -3.0557, -0.0170}, -0.0112, 0.0487}, // PiMu
    {{  0.3966,  0.2506}, -1.1496, 0.0310}, // AbGr
    {{  0.0140,  0.1183}, -0.3429, 0.0696}, // ChSp
    {{-10.1491,  4.0470}, -0.1288, 0.0518}, // FaSy
    {{  1.1831,  0.6208}, -0.5574, 0.0441}, // QuSp
    {{ -2.6994, -0.5691}, -0.8898, 0.0517}, // JuRe
    {{ -3.7702,  0.1038},  0.3626, 0.0367}, // PoTr
    {{ -3.3431,  0.8518},  0.0185, 0.0426}, // FrSp
    {{ -1.6855,  0.1167},  0.4311, 0.0370}, // BePe
    {{ -2.9490, -0.0035}, -0.0502, 0.0420}, // AcSp
    {{ -2.5494, -0.4833},  0.1575, 0.0542}  // CaSa
}};

constexpr TaperProfile fit_taper_d03(
    double H, double dr, double d03, double dt_max,
    std::array<double, 2> hip, std::array<double, 3> b_coef, std::array<double, 3> c2_coef,
    std::array<double, 2> c2_d03_coef, double kap0_d03,
    std::optional<BarkCoef> bark = std::nullopt,
    double max_c0_factor = 1.8)
{
    if (H < 6.0) throw std::invalid_argument("Für d0.3H muss die Baumhöhe H >= 6.0 m betragen.");
    const double h2 = 0.3 * H;
    const auto p1 = fit_taper_1pt(H, dr, dt_max, hip, b_coef, c2_coef);
    const double d03_1pt = diameter_at_height(p1, h2);
    const double w2 = w2_weight(kap0_d03, 0.0, h2, H);
    const double d03_eff = w2 * d03 + (1.0 - w2) * d03_1pt;
    const double c2_exp = c2_2pt(c2_d03_coef[0] + c2_d03_coef[1] * std::log1p(H));
    return fit_taper_2pt_given_c2(H, dr, d03_eff, h2, dt_max, hip, c2_exp, bark, max_c0_factor);
}

constexpr TaperProfile fit_taper_species_d03(
    Species sp, double H, double dr, double d03,
    bool use_default_bark = true,
    std::optional<BarkCoef> bark = std::nullopt,
    double max_c0_factor = 1.8)
{
    const auto& p1 = get_params_1pt(sp);
    const auto& p2 = COEF_D03[static_cast<std::size_t>(sp)];
    const auto b_par = bark ? bark : (use_default_bark ? std::optional<BarkCoef>{p1.bark} : std::nullopt);
    return fit_taper_d03(H, dr, d03, p1.dt_max, p1.hip, p1.b, p1.c2, p2.c2, p2.kap0, b_par, max_c0_factor);
}

// ==============================================================================
// MODUL 2B: ERWEITERUNG FÜR d7 IN 7.0 m HÖHE (ALLE 13 ARTEN)
// (Benötigt Modul 1 & Modul 1B; eigenständig lauffähig auch ohne Modul 2A)
// ==============================================================================

struct ParamsD7 {
    std::array<double, 2> c2;
    double kap0;
    double kap1;
    double sigma_v;
};

inline constexpr std::array<ParamsD7, 20> COEF_D7 = {{
    {{21.2940, -6.5171}, -0.6942,  8.3181, 0.0339}, // PiAb
    {{-4.9589, -0.9649}, -0.9787, 19.9231, 0.0574}, // AbAl
    {{14.1516, -5.2889}, -1.4016, 12.3776, 0.0503}, // PiSy
    {{ 9.4292, -3.9034}, -0.0622, 16.8870, 0.0395}, // LaDe
    {{ 5.4552, -2.2559}, -0.5960, 10.3638, 0.0316}, // PiSt
    {{-4.0086, -0.6153}, -0.3754, 15.3836, 0.0432}, // PsMe
    {{ 2.4249, -0.1275},  0.2545,  2.8690, 0.0379}, // PiCe
    {{-3.4616, -0.2947}, -0.1299,  1.2316, 0.0369}, // PiNi
    {{ 0.9980, -0.1184},  0.5966, -0.5706, 0.0402}, // ThPl
    {{ 1.1355, -0.1020},  0.9937,  0.0045, 0.0248}, // PiMu
    {{-0.1872,  0.4443}, -0.8090,  0.1454, 0.0312}, // AbGr
    {{ 1.2007, -0.0626},  0.1141,  1.3397, 0.0398}, // ChSp
    {{ 4.2191, -1.7032}, -0.4942,  4.7495, 0.0441}, // FaSy
    {{ 6.0424, -1.9686}, -0.6358,  4.5025, 0.0420}, // QuSp
    {{-2.9710, -0.2936},  1.2925, -3.0182, 0.0588}, // JuRe
    {{-2.3458, -0.1829}, -0.1709,  0.8283, 0.0397}, // PoTr
    {{-2.5373,  0.4783}, -0.1663,  1.4953, 0.0400}, // FrSp
    {{-3.6469,  0.6731},  1.5498, -0.1484, 0.0360}, // BePe
    {{-2.4682,  0.1626}, -1.3329,  1.0964, 0.0440}, // AcSp
    {{-0.8354, -0.2197},  2.2722,  0.0288, 0.0699}  // CaSa
}};

constexpr TaperProfile fit_taper_d7(
    double H, double dr, double d7, double dt_max,
    std::array<double, 2> hip, std::array<double, 3> b_coef, std::array<double, 3> c2_coef,
    std::array<double, 2> c2_d7_coef, double kap0_d7, double kap1_d7,
    std::optional<BarkCoef> bark = std::nullopt,
    double max_c0_factor = 1.8)
{
    if (H < 10.0) throw std::invalid_argument("Für d7 muss die Baumhöhe H >= 10.0 m betragen.");
    constexpr double h2 = 7.0;
    const auto p1 = fit_taper_1pt(H, dr, dt_max, hip, b_coef, c2_coef);
    const double d7_1pt = diameter_at_height(p1, h2);
    const double w2 = w2_weight(kap0_d7, kap1_d7, h2, H);
    const double d7_eff = w2 * d7 + (1.0 - w2) * d7_1pt;
    const double c2_exp = c2_2pt(c2_d7_coef[0] + c2_d7_coef[1] * std::log1p(H));
    return fit_taper_2pt_given_c2(H, dr, d7_eff, h2, dt_max, hip, c2_exp, bark, max_c0_factor);
}

constexpr TaperProfile fit_taper_species_d7(
    Species sp, double H, double dr, double d7,
    bool use_default_bark = true,
    std::optional<BarkCoef> bark = std::nullopt,
    double max_c0_factor = 1.8)
{
    const auto& p1 = get_params_1pt(sp);
    const auto& p2 = COEF_D7[static_cast<std::size_t>(sp)];
    const auto b_par = bark ? bark : (use_default_bark ? std::optional<BarkCoef>{p1.bark} : std::nullopt);
    return fit_taper_d7(H, dr, d7, p1.dt_max, p1.hip, p1.b, p1.c2, p2.c2, p2.kap0, p2.kap1, b_par, max_c0_factor);
}

} // namespace stem_taper

// ==============================================================================
// MODUL 3: EINFACHES ANWENDUNGSBEISPIEL (Fichte / PiAb)
// ==============================================================================

int main() {
    using namespace stem_taper;

    constexpr auto sp  = Species::PiAb;
    constexpr double H   = 24.0; // Gesamthöhe [m]
    constexpr double dbh = 32.0; // BHD [cm]
    constexpr double d03 = 26.8; // Durchmesser in 0.3 * H (= 7.2 m) [cm]
    constexpr double d7  = 27.0; // Durchmesser in 7.0 m Höhe [cm]
    constexpr double dr  = dbh_to_dr(dbh, H, get_params_1pt(sp).dt_max);

    // Dank C++26 constexpr <cmath> komplett zur Compile-Zeit auswertbar!
    constexpr auto p1    = fit_taper_species_1pt(sp, H, dr);
    constexpr auto p_d03 = fit_taper_species_d03(sp, H, dr, d03);
    constexpr auto p_d7  = fit_taper_species_d7(sp, H, dr, d7);

    std::println("=== Beispiel ({}, H = {:.1f} m, DBH = {:.1f} cm) ===", get_params_1pt(sp).code, H, dbh);
    std::println("1-Punkt        : V_mR = {:.4f} m³ | V_oR = {:.4f} m³ | h(7 cm mR) = {:.2f} m",
                 total_volume(p1), total_volume(p1, true), height_at_diameter(p1, 7.0));
    std::println("2-Punkt (d0.3H): V_mR = {:.4f} m³ | V_oR = {:.4f} m³ | h(7 cm mR) = {:.2f} m",
                 total_volume(p_d03), total_volume(p_d03, true), height_at_diameter(p_d03, 7.0));
    std::println("2-Punkt (d7)   : V_mR = {:.4f} m³ | V_oR = {:.4f} m³ | h(7 cm mR) = {:.2f} m",
                 total_volume(p_d7), total_volume(p_d7, true), height_at_diameter(p_d7, 7.0));

    return 0;
}

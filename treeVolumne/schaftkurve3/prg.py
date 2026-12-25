import math
from dataclasses import dataclass
from typing import Callable, Optional, Tuple

# ==============================================================================
# MODUL 1: BASIS-STRUKTUR, 1-PUNKT-MODELL & ANALYTISCHE AUSWERTUNG
# (Eigenständig lauffähig in Standard-Python ohne externe Pakete)
# ==============================================================================

@dataclass
class TaperProfile:
    H: float     # Gesamthöhe [m]
    dr: float    # Referenzdurchmesser [cm]
    hw: float    # Inflexionspunkt H_ip [m]
    c0: float    # Basisdurchmesser bei h = 0 [cm]
    dw: float    # Durchmesser am Inflexionspunkt d_ip [cm]
    dt: float    # Wipfeldurchmesser d_t [cm]
    a: float     # Skalierung oberes Segment
    b: float     # Formexponent oberes Segment
    c1: float    # Skalierung unteres Segment
    c2: float    # Formexponent unteres Segment
    bark: Optional[Tuple[float, float, float]] = None  # Rindenkoeffizienten (alpha, beta, gamma) [cm]


def _plogis(x: float) -> float:
    return 1.0 / (1.0 + math.exp(-max(-30.0, min(30.0, x))))


def _bisect(func: Callable[[float], float], a: float, b: float, tol: float = 1e-10, maxiter: int = 100) -> float:
    fa = func(a)
    fb = func(b)
    if fa == 0.0:
        return a
    if fb == 0.0:
        return b
    lo, hi = a, b
    flo = fa
    for _ in range(maxiter):
        mid = 0.5 * (lo + hi)
        fmid = func(mid)
        if abs(fmid) <= tol or 0.5 * (hi - lo) <= tol:
            return mid
        if (flo < 0.0 and fmid < 0.0) or (flo > 0.0 and fmid > 0.0):
            lo, flo = mid, fmid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def terminal_diameter(H: float, dt_max: float) -> float:
    dt_0 = min(0.1, 0.25 * float(dt_max))
    if H >= 1.3:
        return float(dt_max)
    return dt_0 + (float(dt_max) - dt_0) * (1.0 - ((1.3 - H) / 1.3) ** 2)


def dbh_to_dr(dbh: float, H: float, dt_max: float) -> float:
    if H < 1.3:
        return terminal_diameter(H, dt_max) + float(H)
    return max(float(dbh), terminal_diameter(H, dt_max)) + 1.3


def dr_to_dbh(dr: float, H: float) -> float:
    return 0.0 if H < 1.3 else max(0.0, float(dr) - 1.3)


def fit_taper_1pt(
    H: float,
    dr: float,
    dt_max: float,
    hip: Tuple[float, float],
    b_coef: Tuple[float, float, float],
    c2_coef: Tuple[float, float, float],
    bark: Optional[Tuple[float, float, float]] = None,
    max_c0_factor: float = 1.8,
) -> TaperProfile:
    """Erstellt das C1-stetige Schaftprofil aus Gesamthöhe H [m] und Referenzdurchmesser dr [cm]."""
    H = float(H)
    dr = float(dr)
    if H <= 0.0:
        raise ValueError("Baumhöhe H muss > 0 sein.")
    if dr <= 0.0:
        raise ValueError("Referenzdurchmesser dr muss > 0 sein.")

    dt = terminal_diameter(H, dt_max)
    hw = max(0.01 * H, min(0.85 * H, hip[0] * ((1.0 + H) ** hip[1]) - hip[0]))

    H_eff = max(1.3, H)
    b_exp = max(0.08, min(0.92, _plogis(b_coef[0] + b_coef[1] / H_eff + b_coef[2] * math.log1p(dr))))
    c2_exp = max(0.08, min(0.92, _plogis(c2_coef[0] + c2_coef[1] * math.log1p(H) + c2_coef[2] * math.log1p(dr))))
    limit_c0 = max_c0_factor * dr

    if H <= 1.3 + 1e-6:
        c0 = min(max(dt + 1e-4, dr), limit_c0)
        denom = 1.0 + (b_exp * hw) / (c2_exp * (H - hw))
        a = (c0 - dt) / (denom * ((H - hw) ** b_exp))
        dw = a * ((H - hw) ** b_exp) + dt
        sw = -a * b_exp * ((H - hw) ** (b_exp - 1.0))
        c1 = sw / (c2_exp * (hw ** (c2_exp - 1.0)))
        return TaperProfile(H, dr, hw, c0, dw, dt, a, b_exp, c1, c2_exp, bark)

    h1 = 1.3
    denom = 1.0 + (b_exp * hw) / (c2_exp * (H - hw))
    d1_min = dt + (H / denom) * (((H - 1.3) / (H - hw)) ** b_exp)
    d1 = max(d1_min, dr - 1.3)

    if h1 <= hw:
        omega = (b_exp * hw) / (c2_exp * (H - hw)) * (1.0 - ((h1 / hw) ** c2_exp))
        dw = (d1 + dt * omega) / (1.0 + omega)
        a = (dw - dt) / ((H - hw) ** b_exp)
        sw = -a * b_exp * ((H - hw) ** (b_exp - 1.0))
        c1 = sw / (c2_exp * (hw ** (c2_exp - 1.0)))
        c0 = dw - c1 * (hw ** c2_exp)

        if c0 > limit_c0:
            c0 = limit_c0

            def f_c2(c2_t: float) -> float:
                om = (b_exp * hw) / (c2_t * (H - hw)) * (1.0 - ((h1 / hw) ** c2_t))
                tdw = (d1 + dt * om) / (1.0 + om)
                ta = (tdw - dt) / ((H - hw) ** b_exp)
                tsw = -ta * b_exp * ((H - hw) ** (b_exp - 1.0))
                return tdw - (tsw / (c2_t * (hw ** (c2_t - 1.0)))) * (hw ** c2_t) - limit_c0

            el, eh = f_c2(0.01), f_c2(1.0)
            if (el < 0.0 and eh > 0.0) or (el > 0.0 and eh < 0.0):
                c2_exp = _bisect(f_c2, 0.01, 1.0)
                omega = (b_exp * hw) / (c2_exp * (H - hw)) * (1.0 - ((h1 / hw) ** c2_exp))
                dw = (d1 + dt * omega) / (1.0 + omega)
                a = (dw - dt) / ((H - hw) ** b_exp)
                sw = -a * b_exp * ((H - hw) ** (b_exp - 1.0))
                c1 = sw / (c2_exp * (hw ** (c2_exp - 1.0)))
            else:
                c2_exp = 1.0
                c1 = (d1 - c0) / h1
                dw = c0 + c1 * hw
                a = (dw - dt) / ((H - hw) ** b_exp)
    else:
        a = (d1 - dt) / ((H - h1) ** b_exp)
        dw = a * ((H - hw) ** b_exp) + dt
        sw = -a * b_exp * ((H - hw) ** (b_exp - 1.0))
        c1 = sw / (c2_exp * (hw ** (c2_exp - 1.0)))
        c0 = dw - c1 * (hw ** c2_exp)

        if c0 > limit_c0:
            c0 = limit_c0
            c2_exp = max(0.01, min(1.0, (sw * hw) / (dw - c0)))
            c1 = (dw - c0) / (hw ** c2_exp)

    return TaperProfile(H, dr, hw, c0, dw, dt, a, b_exp, c1, c2_exp, bark)

def double_bark_thickness(p: TaperProfile, d_ob: float) -> float:
    if p.bark is None:
        raise ValueError("Keine Rindenkoeffizienten (bark = (alpha, beta, gamma)) übergeben.")
    alpha, beta, gamma = p.bark
    return max(0.0, alpha + beta * d_ob + gamma * (d_ob ** 2))


def diameter_at_height(p: TaperProfile, h: float, under_bark: bool = False) -> float:
    if h < 0.0 or h > p.H:
        return 0.0
    d_ob = p.c0 + p.c1 * (h ** p.c2) if h <= p.hw else p.a * ((p.H - h) ** p.b) + p.dt
    return max(0.0, d_ob - double_bark_thickness(p, d_ob)) if under_bark else d_ob


def height_at_diameter(p: TaperProfile, d_target: float, under_bark: bool = False) -> float:
    d_ob = float(d_target)
    if under_bark:
        if p.bark is None:
            raise ValueError("Keine Rindenkoeffizienten übergeben.")
        alpha, beta, gamma = p.bark
        if abs(gamma) < 1e-12:
            d_ob = (d_ob + alpha) / (1.0 - beta)
        else:
            disc = max(0.0, (1.0 - beta) ** 2 - 4.0 * gamma * (alpha + d_ob))
            d_ob = ((1.0 - beta) - math.sqrt(disc)) / (2.0 * gamma)
    if d_ob >= p.c0:
        return 0.0
    if d_ob <= p.dt:
        return p.H
    if d_ob >= p.dw:
        val = ((d_ob - p.c0) / min(-1e-12, p.c1)) ** (1.0 / p.c2)
        return max(0.0, min(p.hw, val))
    val = p.H - (((d_ob - p.dt) / max(1e-12, p.a)) ** (1.0 / p.b))
    return max(p.hw, min(p.H, val))


def segment_volume(p: TaperProfile, h1: float, h2: float, under_bark: bool = False) -> float:
    hs = max(0.0, min(p.H, float(h1)))
    he = max(0.0, min(p.H, float(h2)))
    if hs >= he:
        return 0.0

    if hs < p.hw < he:
        return segment_volume(p, hs, p.hw, under_bark) + segment_volume(p, p.hw, he, under_bark)

    is_basal = he <= p.hw
    if not under_bark:
        if is_basal:
            def f_low(h: float) -> float:
                return (
                    (p.c0 ** 2) * h
                    + (2.0 * p.c0 * p.c1 * (h ** (p.c2 + 1.0))) / (p.c2 + 1.0)
                    + ((p.c1 ** 2) * (h ** (2.0 * p.c2 + 1.0))) / (2.0 * p.c2 + 1.0)
                )
            return (math.pi / 40000.0) * (f_low(he) - f_low(hs))
        else:
            def f_up(h: float) -> float:
                return (
                    (p.dt ** 2) * h
                    - (2.0 * p.a * p.dt * ((p.H - h) ** (p.b + 1.0))) / (p.b + 1.0)
                    - ((p.a ** 2) * ((p.H - h) ** (2.0 * p.b + 1.0))) / (2.0 * p.b + 1.0)
                )
            return (math.pi / 40000.0) * (f_up(he) - f_up(hs))
    else:
        if p.bark is None:
            raise ValueError("Keine Rindenkoeffizienten übergeben.")
        alpha, beta, gamma = p.bark
        A = (
            alpha ** 2,
            -2.0 * alpha * (1.0 - beta),
            (1.0 - beta) ** 2 + 2.0 * alpha * gamma,
            -2.0 * gamma * (1.0 - beta),
            gamma ** 2,
        )
        if is_basal:
            se = 0.0
            ss = 0.0
            for n in range(5):
                for k in range(n + 1):
                    bc = math.comb(n, k) * (p.c0 ** (n - k)) * (p.c1 ** k) / (k * p.c2 + 1.0)
                    se += A[n] * bc * (he ** (k * p.c2 + 1.0))
                    ss += A[n] * bc * (hs ** (k * p.c2 + 1.0))
            return (math.pi / 40000.0) * (se - ss)
        else:
            z1 = p.H - hs
            z2 = p.H - he
            sz1 = 0.0
            sz2 = 0.0
            for n in range(5):
                for k in range(n + 1):
                    bc = math.comb(n, k) * (p.dt ** (n - k)) * (p.a ** k) / (k * p.b + 1.0)
                    sz1 += A[n] * bc * (z1 ** (k * p.b + 1.0))
                    sz2 += A[n] * bc * (z2 ** (k * p.b + 1.0))
            return (math.pi / 40000.0) * (sz1 - sz2)


def total_volume(p: TaperProfile, under_bark: bool = False) -> float:
    return segment_volume(p, 0.0, p.H, under_bark)


def form_factor_hohenadl(p: TaperProfile) -> float:
    return total_volume(p) / ((math.pi / 40000.0) * (diameter_at_height(p, 0.1 * p.H) ** 2) * p.H)

def form_factor_basal(p: TaperProfile) -> float:
    return total_volume(p) / ((math.pi / 40000.0) * (p.c0 ** 2) * p.H)


# ==============================================================================
# MODUL 1B: KOEFFIZIENTEN FÜR DAS 1-PUNKT-MODELL & RINDENPARAMETER (13 ARTEN)
# ==============================================================================

COEF_1PT = {
    "PiAb": {"name": "Picea abies",           "dt_max": 0.80, "hip": (1.8104, 0.3590), "b": (-4.8380, 21.1273,  1.3035), "c2": (12.6104,  5.1364, -7.6961), "bark": (0.085149, 0.060934, -0.000228)},
    "AbAl": {"name": "Abies alba",            "dt_max": 0.80, "hip": (0.1500, 0.9468), "b": (-5.4767, 25.4514,  1.3096), "c2": ( 0.1854, -0.6681, -0.9167), "bark": (0.085149, 0.060934, -0.000228)},
    "PiSy": {"name": "Pinus sylvestris",      "dt_max": 0.80, "hip": (3.5194, 0.1500), "b": (-0.0950,  2.8227,  0.2740), "c2": ( 6.1584, -1.7073, -0.3100), "bark": (0.228020, 0.058820, -0.000180)},
    "LaDe": {"name": "Larix decidua",         "dt_max": 0.70, "hip": (4.3932, 0.1935), "b": (-2.1600, 11.1569,  0.7310), "c2": (10.6085,  3.4870, -6.0336), "bark": (0.326450, 0.088230, -0.000370)},
    "PiSt": {"name": "Pinus strobus",         "dt_max": 0.80, "hip": (0.6770, 0.5564), "b": (-1.1719,  6.3766,  0.3963), "c2": ( 6.5055, -0.0057, -1.7366), "bark": (0.228020, 0.058820, -0.000180)},
    "PsMe": {"name": "Pseudotsuga menziesii", "dt_max": 0.80, "hip": (0.1500, 0.8762), "b": (-1.4691,  2.3351,  0.7372), "c2": ( 2.8018,  0.4876, -1.2787), "bark": (0.085149, 0.060934, -0.000228)},
    "PiCe": {"name": "Pinus cembra",          "dt_max": 0.80, "hip": (0.1500, 0.8300), "b": ( 0.7401,  0.6449,  0.0185), "c2": ( 4.7587, -0.7011,  0.0024), "bark": (0.228020, 0.058820, -0.000180)},
    "PiNi": {"name": "Pinus nigra",           "dt_max": 0.80, "hip": (5.6077, 0.1500), "b": (-1.4346, -0.1071,  0.5868), "c2": (-5.2381,  0.1864,  0.4389), "bark": (0.244970, 0.097770, -0.000230)},
    "ThPl": {"name": "Thuja plicata",         "dt_max": 0.80, "hip": (0.1500, 0.8405), "b": (-2.9320, -0.0843,  1.1100), "c2": (-0.8011,  0.0819,  0.1359), "bark": (0.085149, 0.060934, -0.000228)},
    "PiMu": {"name": "Pinus mugo",            "dt_max": 0.80, "hip": (0.1500, 0.8355), "b": ( 0.5130,  0.0932, -0.1485), "c2": (-0.7222,  0.0096,  0.0463), "bark": (0.228020, 0.058820, -0.000180)},
    "AbGr": {"name": "Abies grandis",         "dt_max": 0.80, "hip": (4.0211, 0.2114), "b": (-0.6126, -0.0170,  0.2247), "c2": (-1.0597,  0.0126,  0.0007), "bark": (0.085149, 0.060934, -0.000228)},
    "ChSp": {"name": "Chamaecyparis",         "dt_max": 0.80, "hip": (2.4303, 0.1500), "b": (-1.0407, -0.0085,  0.2924), "c2": (-1.7404,  0.0222,  0.0457), "bark": (0.085149, 0.060934, -0.000228)},
    "FaSy": {"name": "Fagus sylvatica",       "dt_max": 0.35, "hip": (5.2195, 0.1500), "b": (-1.9775, 16.0706,  0.5255), "c2": ( 1.9633, -2.7408,  0.1885), "bark": (0.143690, 0.032120,  0.000010)},
    "QuSp": {"name": "Quercus spp.",          "dt_max": 0.50, "hip": (0.1500, 0.9036), "b": (-0.7010,  5.3098,  0.2638), "c2": (-1.0483,  0.6681,  0.7036), "bark": (0.443740, 0.068080, -0.000240)},
    "JuRe": {"name": "Juglans regia",         "dt_max": 0.45, "hip": (0.1714, 0.9500), "b": (-2.2069,  0.0744,  1.2072), "c2": (-4.7807,  0.2204,  1.1808), "bark": (0.371420, 0.056600,  0.000030)},
    "PoTr": {"name": "Populus tremula",       "dt_max": 0.35, "hip": (1.4383, 0.1693), "b": ( 1.1180,  0.0189,  0.2944), "c2": (-0.3232, -0.5021,  0.4009), "bark": (0.143690, 0.032120,  0.000010)},
    "FrSp": {"name": "Fraxinus spp.",         "dt_max": 0.50, "hip": (5.6667, 0.1500), "b": (-0.2698,  0.1464,  0.2984), "c2": (-1.7679,  0.4031,  0.7977), "bark": (0.371420, 0.056600,  0.000030)},
    "BePe": {"name": "Betula pendula",        "dt_max": 0.35, "hip": (2.2448, 0.3787), "b": (-0.2252, -0.0259,  0.3829), "c2": (-0.8365, -0.0228, -0.0685), "bark": (0.160490, 0.054820, -0.000040)},
    "AcSp": {"name": "Acer spp.",             "dt_max": 0.40, "hip": (1.4383, 0.1693), "b": ( 0.7953, -0.0007,  0.0951), "c2": (-2.1863,  0.0740,  0.1611), "bark": (0.165650, 0.044560,  0.000020)},
    "CaSa": {"name": "Castanea sativa",       "dt_max": 0.45, "hip": (4.1547, 0.1500), "b": ( 0.1219, -0.0536,  0.4368), "c2": (-1.5633, -0.2537, -0.2093), "bark": (0.443740, 0.068080, -0.000240)},
}


def fit_taper_species_1pt(
    species: str,
    H: float,
    dr: float,
    use_default_bark: bool = True,
    bark: Optional[Tuple[float, float, float]] = None,
    max_c0_factor: float = 1.8,
) -> TaperProfile:
    """Komfort-Wrapper für das 1-Punkt-Modell anhand des Baumartencodes (z. B. 'PiAb', 'FaSy')."""
    if species not in COEF_1PT:
        raise ValueError(f"Unbekannte Baumart: {species}")
    p = COEF_1PT[species]
    b_par = bark if bark is not None else (p["bark"] if use_default_bark else None)
    return fit_taper_1pt(
        H, dr, dt_max=p["dt_max"], hip=p["hip"], b_coef=p["b"],
        c2_coef=p["c2"], bark=b_par, max_c0_factor=max_c0_factor
    )

# ==============================================================================
# MODUL 2A: ERWEITERUNG FÜR d0.3H (ALLE 13 ARTEN)
# (Benötigt Modul 1 & Modul 1B; unabhängig von Modul 2B)
# ==============================================================================

def _c2_2pt(x: float) -> float:
    return 0.12 + 0.78 * _plogis(x)


def _w2_weight(kap0: float, kap1: float, h2: float, H: float) -> float:
    return 0.20 + 0.80 * _plogis(kap0 + kap1 * (h2 / H - 0.30))


def _fit_taper_2pt_given_c2(
    H: float,
    dr: float,
    d2_eff: float,
    h2: float,
    dt_max: float,
    hip: Tuple[float, float],
    c2_exp: float,
    bark: Optional[Tuple[float, float, float]] = None,
    max_c0_factor: float = 1.8,
) -> TaperProfile:
    dt = terminal_diameter(H, dt_max)
    hw = max(0.01 * H, min(0.85 * H, hip[0] * ((1.0 + H) ** hip[1]) - hip[0]))
    limit_c0 = max_c0_factor * dr

    h1 = 1.3
    d1 = max(dt, dr - 1.3)

    if h1 < hw and h2 >= hw:
        def err_b(b_t: float) -> float:
            a_t = (d2_eff - dt) / (max(1e-6, H - h2) ** b_t)
            dw_t = a_t * ((H - hw) ** b_t) + dt
            sw_t = -a_t * b_t * ((H - hw) ** (b_t - 1.0))
            c1_t = sw_t / (c2_exp * (hw ** (c2_exp - 1.0)))
            c0_t = dw_t - c1_t * (hw ** c2_exp)
            return (c0_t + c1_t * (h1 ** c2_exp)) - d1

        b_lo, b_hi = 1e-4, 4.0
        el, eh = err_b(b_lo), err_b(b_hi)
        if (el < 0.0 and eh > 0.0) or (el > 0.0 and eh < 0.0):
            b_opt = _bisect(err_b, b_lo, b_hi)
        else:
            b_opt = b_lo if abs(el) < abs(eh) else b_hi
        a = (d2_eff - dt) / (max(1e-6, H - h2) ** b_opt)
        dw = a * ((H - hw) ** b_opt) + dt
        sw = -a * b_opt * ((H - hw) ** (b_opt - 1.0))
        c1 = sw / (c2_exp * (hw ** (c2_exp - 1.0)))
        c0 = dw - c1 * (hw ** c2_exp)
    elif h1 >= hw:
        b_opt = max(0.05, min(1.5, math.log(max(1e-6, d2_eff - dt) / max(1e-6, d1 - dt)) / math.log((H - h2) / (H - h1))))
        a = (d1 - dt) / (max(1e-6, H - h1) ** b_opt)
        dw = a * ((H - hw) ** b_opt) + dt
        sw = -a * b_opt * ((H - hw) ** (b_opt - 1.0))
        c1 = sw / (c2_exp * (hw ** (c2_exp - 1.0)))
        c0 = dw - c1 * (hw ** c2_exp)
    else:
        c1 = (d2_eff - d1) / ((h2 ** c2_exp) - (h1 ** c2_exp))
        c0 = d1 - c1 * (h1 ** c2_exp)
        dw = c0 + c1 * (hw ** c2_exp)
        sw = c1 * c2_exp * (hw ** (c2_exp - 1.0))
        b_opt = max(0.35, min(1.5, (-sw * (H - hw)) / max(1e-6, dw - dt)))
        a = (dw - dt) / (max(1e-6, H - hw) ** b_opt)

    if c0 > limit_c0:
        c0 = limit_c0
        c1 = (dw - c0) / (hw ** c2_exp)

    return TaperProfile(H, dr, hw, c0, dw, dt, a, b_opt, c1, c2_exp, bark)


COEF_D03 = {
    "PiAb": {"c2": ( 18.8517, -5.6111), "kap0": -0.2548},
    "AbAl": {"c2": ( 12.6259, -4.6295), "kap0": -0.2992},
    "PiSy": {"c2": (  3.9704, -2.4333), "kap0": -0.8997},
    "LaDe": {"c2": (  9.2381, -3.6541), "kap0":  0.0711},
    "PiSt": {"c2": (  7.3866, -2.5175), "kap0": -0.3184},
    "PsMe": {"c2": (  9.7252, -3.6067), "kap0": -0.1214},
    "PiCe": {"c2": (  1.0102, -0.4322), "kap0":  0.0643},
    "PiNi": {"c2": ( -2.9645, -0.4382), "kap0": -0.5109},
    "ThPl": {"c2": ( -0.7357, -0.1032), "kap0":  0.1088},
    "PiMu": {"c2": ( -3.0557, -0.0170), "kap0": -0.0112},
    "AbGr": {"c2": (  0.3966,  0.2506), "kap0": -1.1496},
    "ChSp": {"c2": (  0.0140,  0.1183), "kap0": -0.3429},
    "FaSy": {"c2": (-10.1491,  4.0470), "kap0": -0.1288},
    "QuSp": {"c2": (  1.1831,  0.6208), "kap0": -0.5574},
    "JuRe": {"c2": ( -2.6994, -0.5691), "kap0": -0.8898},
    "PoTr": {"c2": ( -3.7702,  0.1038), "kap0":  0.3626},
    "FrSp": {"c2": ( -3.3431,  0.8518), "kap0":  0.0185},
    "BePe": {"c2": ( -1.6855,  0.1167), "kap0":  0.4311},
    "AcSp": {"c2": ( -2.9490, -0.0035), "kap0": -0.0502},
    "CaSa": {"c2": ( -2.5494, -0.4833), "kap0":  0.1575},
}


def fit_taper_d03(
    H: float,
    dr: float,
    d03: float,
    dt_max: float,
    hip: Tuple[float, float],
    b_coef: Tuple[float, float, float],
    c2_coef: Tuple[float, float, float],
    c2_d03_coef: Tuple[float, float],
    kap0_d03: float,
    bark: Optional[Tuple[float, float, float]] = None,
    max_c0_factor: float = 1.8,
) -> TaperProfile:
    H = float(H)
    if H < 6.0:
        raise ValueError("Für d0.3H muss die Baumhöhe H >= 6.0 m betragen.")
    h2 = 0.3 * H
    p1 = fit_taper_1pt(H, dr, dt_max=dt_max, hip=hip, b_coef=b_coef, c2_coef=c2_coef)
    d03_1pt = diameter_at_height(p1, h2)
    w2 = _w2_weight(float(kap0_d03), 0.0, h2, H)
    d03_eff = w2 * float(d03) + (1.0 - w2) * d03_1pt
    c2_exp = _c2_2pt(c2_d03_coef[0] + c2_d03_coef[1] * math.log1p(H))
    return _fit_taper_2pt_given_c2(H, float(dr), d03_eff, h2, float(dt_max), hip, c2_exp, bark, max_c0_factor)


def fit_taper_species_d03(
    species: str,
    H: float,
    dr: float,
    d03: float,
    use_default_bark: bool = True,
    bark: Optional[Tuple[float, float, float]] = None,
    max_c0_factor: float = 1.8,
) -> TaperProfile:
    if not (species in COEF_1PT and species in COEF_D03):
        raise ValueError(f"Unbekannte Baumart: {species}")
    p1 = COEF_1PT[species]
    p2 = COEF_D03[species]
    b_par = bark if bark is not None else (p1["bark"] if use_default_bark else None)
    return fit_taper_d03(
        H, dr, d03, dt_max=p1["dt_max"], hip=p1["hip"], b_coef=p1["b"], c2_coef=p1["c2"],
        c2_d03_coef=p2["c2"], kap0_d03=p2["kap0"], bark=b_par, max_c0_factor=max_c0_factor
    )

# ==============================================================================
# MODUL 2B: ERWEITERUNG FÜR d7 IN 7.0 m HÖHE (ALLE 13 ARTEN)
# (Benötigt Modul 1 & Modul 1B; eigenständig lauffähig auch ohne Modul 2A)
# ==============================================================================

if "_c2_2pt" not in globals():
    def _c2_2pt(x: float) -> float:
        return 0.12 + 0.78 * _plogis(x)

    def _w2_weight(kap0: float, kap1: float, h2: float, H: float) -> float:
        return 0.20 + 0.80 * _plogis(kap0 + kap1 * (h2 / H - 0.30))

    def _fit_taper_2pt_given_c2(
        H: float, dr: float, d2_eff: float, h2: float, dt_max: float,
        hip: Tuple[float, float], c2_exp: float,
        bark: Optional[Tuple[float, float, float]] = None, max_c0_factor: float = 1.8
    ) -> TaperProfile:
        dt = terminal_diameter(H, dt_max)
        hw = max(0.01 * H, min(0.85 * H, hip[0] * ((1.0 + H) ** hip[1]) - hip[0]))
        limit_c0 = max_c0_factor * dr
        h1 = 1.3
        d1 = max(dt, dr - 1.3)
        if h1 < hw and h2 >= hw:
            def err_b(b_t: float) -> float:
                a_t = (d2_eff - dt) / (max(1e-6, H - h2) ** b_t)
                dw_t = a_t * ((H - hw) ** b_t) + dt
                sw_t = -a_t * b_t * ((H - hw) ** (b_t - 1.0))
                c1_t = sw_t / (c2_exp * (hw ** (c2_exp - 1.0)))
                c0_t = dw_t - c1_t * (hw ** c2_exp)
                return (c0_t + c1_t * (h1 ** c2_exp)) - d1

            el, eh = err_b(1e-4), err_b(4.0)
            b_opt = _bisect(err_b, 1e-4, 4.0) if ((el < 0.0 and eh > 0.0) or (el > 0.0 and eh < 0.0)) else (1e-4 if abs(el) < abs(eh) else 4.0)
            a = (d2_eff - dt) / (max(1e-6, H - h2) ** b_opt)
            dw = a * ((H - hw) ** b_opt) + dt
            sw = -a * b_opt * ((H - hw) ** (b_opt - 1.0))
            c1 = sw / (c2_exp * (hw ** (c2_exp - 1.0)))
            c0 = dw - c1 * (hw ** c2_exp)
        elif h1 >= hw:
            b_opt = max(0.05, min(1.5, math.log(max(1e-6, d2_eff - dt) / max(1e-6, d1 - dt)) / math.log((H - h2) / (H - h1))))
            a = (d1 - dt) / (max(1e-6, H - h1) ** b_opt)
            dw = a * ((H - hw) ** b_opt) + dt
            sw = -a * b_opt * ((H - hw) ** (b_opt - 1.0))
            c1 = sw / (c2_exp * (hw ** (c2_exp - 1.0)))
            c0 = dw - c1 * (hw ** c2_exp)
        else:
            c1 = (d2_eff - d1) / ((h2 ** c2_exp) - (h1 ** c2_exp))
            c0 = d1 - c1 * (h1 ** c2_exp)
            dw = c0 + c1 * (hw ** c2_exp)
            sw = c1 * c2_exp * (hw ** (c2_exp - 1.0))
            b_opt = max(0.35, min(1.5, (-sw * (H - hw)) / max(1e-6, dw - dt)))
            a = (dw - dt) / (max(1e-6, H - hw) ** b_opt)
        if c0 > limit_c0:
            c0 = limit_c0
            c1 = (dw - c0) / (hw ** c2_exp)
        return TaperProfile(H, dr, hw, c0, dw, dt, a, b_opt, c1, c2_exp, bark)


COEF_D7 = {
    "PiAb": {"c2": (21.2940, -6.5171), "kap0": -0.6942, "kap1":  8.3181},
    "AbAl": {"c2": (-4.9589, -0.9649), "kap0": -0.9787, "kap1": 19.9231},
    "PiSy": {"c2": (14.1516, -5.2889), "kap0": -1.4016, "kap1": 12.3776},
    "LaDe": {"c2": ( 9.4292, -3.9034), "kap0": -0.0622, "kap1": 16.8870},
    "PiSt": {"c2": ( 5.4552, -2.2559), "kap0": -0.5960, "kap1": 10.3638},
    "PsMe": {"c2": (-4.0086, -0.6153), "kap0": -0.3754, "kap1": 15.3836},
    "PiCe": {"c2": ( 2.4249, -0.1275), "kap0":  0.2545, "kap1":  2.8690},
    "PiNi": {"c2": (-3.4616, -0.2947), "kap0": -0.1299, "kap1":  1.2316},
    "ThPl": {"c2": ( 0.9980, -0.1184), "kap0":  0.5966, "kap1": -0.5706},
    "PiMu": {"c2": ( 1.1355, -0.1020), "kap0":  0.9937, "kap1":  0.0045},
    "AbGr": {"c2": (-0.1872,  0.4443), "kap0": -0.8090, "kap1":  0.1454},
    "ChSp": {"c2": ( 1.2007, -0.0626), "kap0":  0.1141, "kap1":  1.3397},
    "FaSy": {"c2": ( 4.2191, -1.7032), "kap0": -0.4942, "kap1":  4.7495},
    "QuSp": {"c2": ( 6.0424, -1.9686), "kap0": -0.6358, "kap1":  4.5025},
    "JuRe": {"c2": (-2.9710, -0.2936), "kap0":  1.2925, "kap1": -3.0182},
    "PoTr": {"c2": (-2.3458, -0.1829), "kap0": -0.1709, "kap1":  0.8283},
    "FrSp": {"c2": (-2.5373,  0.4783), "kap0": -0.1663, "kap1":  1.4953},
    "BePe": {"c2": (-3.6469,  0.6731), "kap0":  1.5498, "kap1": -0.1484},
    "AcSp": {"c2": (-2.4682,  0.1626), "kap0": -1.3329, "kap1":  1.0964},
    "CaSa": {"c2": (-0.8354, -0.2197), "kap0":  2.2722, "kap1":  0.0288},
}


def fit_taper_d7(
    H: float,
    dr: float,
    d7: float,
    dt_max: float,
    hip: Tuple[float, float],
    b_coef: Tuple[float, float, float],
    c2_coef: Tuple[float, float, float],
    c2_d7_coef: Tuple[float, float],
    kap0_d7: float,
    kap1_d7: float,
    bark: Optional[Tuple[float, float, float]] = None,
    max_c0_factor: float = 1.8,
) -> TaperProfile:
    H = float(H)
    if H < 10.0:
        raise ValueError("Für d7 muss die Baumhöhe H >= 10.0 m betragen.")
    h2 = 7.0
    p1 = fit_taper_1pt(H, dr, dt_max=dt_max, hip=hip, b_coef=b_coef, c2_coef=c2_coef)
    d7_1pt = diameter_at_height(p1, h2)
    w2 = _w2_weight(float(kap0_d7), float(kap1_d7), h2, H)
    d7_eff = w2 * float(d7) + (1.0 - w2) * d7_1pt
    c2_exp = _c2_2pt(c2_d7_coef[0] + c2_d7_coef[1] * math.log1p(H))
    return _fit_taper_2pt_given_c2(H, float(dr), d7_eff, h2, float(dt_max), hip, c2_exp, bark, max_c0_factor)


def fit_taper_species_d7(
    species: str,
    H: float,
    dr: float,
    d7: float,
    use_default_bark: bool = True,
    bark: Optional[Tuple[float, float, float]] = None,
    max_c0_factor: float = 1.8,
) -> TaperProfile:
    if not (species in COEF_1PT and species in COEF_D7):
        raise ValueError(f"Unbekannte Baumart: {species}")
    p1 = COEF_1PT[species]
    p2 = COEF_D7[species]
    b_par = bark if bark is not None else (p1["bark"] if use_default_bark else None)
    return fit_taper_d7(
        H, dr, d7, dt_max=p1["dt_max"], hip=p1["hip"], b_coef=p1["b"], c2_coef=p1["c2"],
        c2_d7_coef=p2["c2"], kap0_d7=p2["kap0"], kap1_d7=p2["kap1"], bark=b_par, max_c0_factor=max_c0_factor
    )


# ==============================================================================
# MODUL 3: EINFACHES ANWENDUNGSBEISPIEL (Fichte / PiAb)
# ==============================================================================

if __name__ == "__main__":
    sp = "PiAb"
    H = 24.0    # Gesamthöhe [m]
    dbh = 32.0  # BHD [cm]
    d03 = 26.8  # Durchmesser in 0.3 * H (= 7.2 m) [cm]
    d7 = 27.0   # Durchmesser in 7.0 m Höhe [cm]
    dr = dbh_to_dr(dbh, H, COEF_1PT[sp]["dt_max"])

    p1 = fit_taper_species_1pt(sp, H, dr)
    p_d03 = fit_taper_species_d03(sp, H, dr, d03)
    p_d7 = fit_taper_species_d7(sp, H, dr, d7)

    print(f"=== Beispiel ({sp}, H = {H:.1f} m, DBH = {dbh:.1f} cm) ===")
    print(f"1-Punkt        : V_mR = {total_volume(p1):.4f} m³ | V_oR = {total_volume(p1, under_bark=True):.4f} m³ | h(7 cm mR) = {height_at_diameter(p1, 7.0):.2f} m")
    print(f"2-Punkt (d0.3H): V_mR = {total_volume(p_d03):.4f} m³ | V_oR = {total_volume(p_d03, under_bark=True):.4f} m³ | h(7 cm mR) = {height_at_diameter(p_d03, 7.0):.2f} m")
    print(f"2-Punkt (d7)   : V_mR = {total_volume(p_d7):.4f} m³ | V_oR = {total_volume(p_d7, under_bark=True):.4f} m³ | h(7 cm mR) = {height_at_diameter(p_d7, 7.0):.2f} m")

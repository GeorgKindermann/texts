using Roots

# ==============================================================================
# MODUL 1: BASIS-STRUKTUR, 1-PUNKT-MODELL & ANALYTISCHE AUSWERTUNG
# (Eigenständig lauffähig ohne 2-Punkt-Erweiterung)
# ==============================================================================

struct TaperProfile
    H::Float64     # Gesamthöhe [m]
    dr::Float64    # Referenzdurchmesser [cm]
    hw::Float64    # Inflexionspunkt H_ip [m]
    c0::Float64    # Basisdurchmesser bei h = 0 [cm]
    dw::Float64    # Durchmesser am Inflexionspunkt d_ip [cm]
    dt::Float64    # Wipfeldurchmesser d_t [cm]
    a::Float64     # Skalierung oberes Segment
    b::Float64     # Formexponent oberes Segment
    c1::Float64    # Skalierung unteres Segment
    c2::Float64    # Formexponent unteres Segment
    bark::Union{NTuple{3, Float64}, Nothing} # Optionale Rindenkoeffizienten (α, β, γ) [cm]
end

_plogis(x::Float64) = 1.0 / (1.0 + exp(-clamp(x, -30.0, 30.0)))

function terminal_diameter(H::Real, dt_max::Real)
    dt_0 = min(0.1, 0.25 * Float64(dt_max))
    return H >= 1.3 ? Float64(dt_max) : dt_0 + (Float64(dt_max) - dt_0) * (1.0 - ((1.3 - H) / 1.3)^2)
end

dbh_to_dr(dbh::Real, H::Real, dt_max::Real) =
    H < 1.3 ? terminal_diameter(H, dt_max) + Float64(H) : max(Float64(dbh), terminal_diameter(H, dt_max)) + 1.3

dr_to_dbh(dr::Real, H::Real) =
    H < 1.3 ? 0.0 : max(0.0, Float64(dr) - 1.3)

"""
    fit_taper_1pt(H, dr; dt_max, hip, b_coef, c2_coef, bark=nothing, max_c0_factor=1.8)

Erstellt das C1-stetige Schaftprofil aus Gesamthöhe `H` [m] und Referenzdurchmesser `dr` [cm].
Singularitätsfrei von Jungwuchs (H <= 1.3 m) bis Starkholz.
"""
function fit_taper_1pt(H_in::Real, dr_in::Real;
                       dt_max::Real,
                       hip::NTuple{2, Float64},
                       b_coef::NTuple{3, Float64},
                       c2_coef::NTuple{3, Float64},
                       bark::Union{NTuple{3, Float64}, Nothing} = nothing,
                       max_c0_factor::Float64 = 1.8)
    H  = Float64(H_in)
    dr = Float64(dr_in)
    H > 0.0 || throw(ArgumentError("Baumhöhe H muss > 0 sein."))
    dr > 0.0 || throw(ArgumentError("Referenzdurchmesser dr muss > 0 sein."))

    dt = terminal_diameter(H, dt_max)
    hw = clamp(hip[1] * (1.0 + H)^hip[2] - hip[1], 0.01 * H, 0.85 * H)

    H_eff  = max(1.3, H)
    b_exp  = clamp(_plogis(b_coef[1]  + b_coef[2]  / H_eff    + b_coef[3]  * log1p(dr)), 0.08, 0.92)
    c2_exp = clamp(_plogis(c2_coef[1] + c2_coef[2] * log1p(H) + c2_coef[3] * log1p(dr)), 0.08, 0.92)
    limit_c0 = max_c0_factor * dr

    if H <= 1.3 + 1e-6
        # Unterhalb (und exakt bei) 1.3 m: dr = c0 ist der Durchmesser am Boden (h = 0)
        c0    = min(max(dt + 1e-4, dr), limit_c0)
        denom = 1.0 + (b_exp * hw) / (c2_exp * (H - hw))
        a     = (c0 - dt) / (denom * (H - hw)^b_exp)
        dw    = a * (H - hw)^b_exp + dt
        sw    = -a * b_exp * (H - hw)^(b_exp - 1.0)
        c1    = sw / (c2_exp * hw^(c2_exp - 1.0))
        return TaperProfile(H, dr, hw, c0, dw, dt, a, b_exp, c1, c2_exp, bark)
    end

    # Oberhalb 1.3 m: fester Ankerpunkt in Brusthöhe (h1 = 1.3 m, d1 = DBH >= dt)
    h1 = 1.3
    d1 = max(dt + 1e-4, dr - 1.3)

    if h1 <= hw
        omega = (b_exp * hw) / (c2_exp * (H - hw)) * (1.0 - (h1 / hw)^c2_exp)
        dw = (d1 + dt * omega) / (1.0 + omega)
        a  = (dw - dt) / (H - hw)^b_exp
        sw = -a * b_exp * (H - hw)^(b_exp - 1.0)
        c1 = sw / (c2_exp * hw^(c2_exp - 1.0))
        c0 = dw - c1 * hw^c2_exp

        if c0 > limit_c0
            c0 = limit_c0
            f_c2(c2_t) = begin
                om  = (b_exp * hw) / (c2_t * (H - hw)) * (1.0 - (h1 / hw)^c2_t)
                tdw = (d1 + dt * om) / (1.0 + om)
                ta  = (tdw - dt) / (H - hw)^b_exp
                tsw = -ta * b_exp * (H - hw)^(b_exp - 1.0)
                return tdw - (tsw / (c2_t * hw^(c2_t - 1.0))) * hw^c2_t - limit_c0
            end
            el, eh = f_c2(0.01), f_c2(1.0)
            if sign(el) != sign(eh)
                c2_exp = find_zero(f_c2, (0.01, 1.0), Bisection())
                omega  = (b_exp * hw) / (c2_exp * (H - hw)) * (1.0 - (h1 / hw)^c2_exp)
                dw = (d1 + dt * omega) / (1.0 + omega)
                a  = (dw - dt) / (H - hw)^b_exp
                sw = -a * b_exp * (H - hw)^(b_exp - 1.0)
                c1 = sw / (c2_exp * hw^(c2_exp - 1.0))
            else
                c2_exp = 1.0
                c1 = (d1 - c0) / h1
                dw = c0 + c1 * hw
                a  = (dw - dt) / (H - hw)^b_exp
            end
        end
    else
        a  = (d1 - dt) / (H - h1)^b_exp
        dw = a * (H - hw)^b_exp + dt
        sw = -a * b_exp * (H - hw)^(b_exp - 1.0)
        c1 = sw / (c2_exp * hw^(c2_exp - 1.0))
        c0 = dw - c1 * hw^c2_exp

        if c0 > limit_c0
            c0 = limit_c0
            c2_exp = clamp((sw * hw) / (dw - c0), 0.01, 1.0)
            c1 = (dw - c0) / (hw^c2_exp)
        end
    end

    return TaperProfile(H, dr, hw, c0, dw, dt, a, b_exp, c1, c2_exp, bark)
end

function double_bark_thickness(p::TaperProfile, d_ob::Real)
    isnothing(p.bark) && error("Keine Rindenkoeffizienten (bark = (α, β, γ)) übergeben.")
    α, β, γ = p.bark
    return max(0.0, α + β * d_ob + γ * d_ob^2)
end

function diameter_at_height(p::TaperProfile, h::Real; under_bark::Bool = false)
    (h < 0.0 || h > p.H) && return 0.0
    d_ob = h <= p.hw ? p.c0 + p.c1 * h^p.c2 : p.a * (p.H - h)^p.b + p.dt
    return under_bark ? max(0.0, d_ob - double_bark_thickness(p, d_ob)) : d_ob
end

function height_at_diameter(p::TaperProfile, d_target::Real; under_bark::Bool = false)
    d_ob = Float64(d_target)
    if under_bark
        isnothing(p.bark) && error("Keine Rindenkoeffizienten übergeben.")
        α, β, γ = p.bark
        d_ob = abs(γ) < 1e-12 ? (d_ob + α) / (1.0 - β) :
               ((1.0 - β) - sqrt(max(0.0, (1.0 - β)^2 - 4.0 * γ * (α + d_ob)))) / (2.0 * γ)
    end
    d_ob >= p.c0 && return 0.0
    d_ob <= p.dt && return p.H
    return d_ob >= p.dw ? clamp(((d_ob - p.c0) / min(-1e-12, p.c1))^(1.0 / p.c2), 0.0, p.hw) :
                          clamp(p.H - ((d_ob - p.dt) / max(1e-12, p.a))^(1.0 / p.b), p.hw, p.H)
end

function segment_volume(p::TaperProfile, h1::Real, h2::Real; under_bark::Bool = false)
    hs = max(0.0, min(p.H, Float64(h1)))
    he = max(0.0, min(p.H, Float64(h2)))
    hs >= he && return 0.0

    if hs < p.hw && he > p.hw
        return segment_volume(p, hs, p.hw; under_bark) + segment_volume(p, p.hw, he; under_bark)
    end

    is_basal = he <= p.hw
    if !under_bark
        if is_basal
            F_low(h) = p.c0^2 * h + (2.0 * p.c0 * p.c1 * h^(p.c2 + 1.0)) / (p.c2 + 1.0) +
                       (p.c1^2 * h^(2.0 * p.c2 + 1.0)) / (2.0 * p.c2 + 1.0)
            return (pi / 40000.0) * (F_low(he) - F_low(hs))
        else
            F_up(h) = p.dt^2 * h - (2.0 * p.a * p.dt * (p.H - h)^(p.b + 1.0)) / (p.b + 1.0) -
                      (p.a^2 * (p.H - h)^(2.0 * p.b + 1.0)) / (2.0 * p.b + 1.0)
            return (pi / 40000.0) * (F_up(he) - F_up(hs))
        end
    else
        isnothing(p.bark) && error("Keine Rindenkoeffizienten übergeben.")
        α, β, γ = p.bark
        A = (α^2, -2.0 * α * (1.0 - β), (1.0 - β)^2 + 2.0 * α * γ, -2.0 * γ * (1.0 - β), γ^2)
        if is_basal
            se = 0.0; ss = 0.0
            for n in 0:4, k in 0:n
                bc = binomial(n, k) * p.c0^(n - k) * p.c1^k / (k * p.c2 + 1.0)
                se += A[n + 1] * bc * he^(k * p.c2 + 1.0)
                ss += A[n + 1] * bc * hs^(k * p.c2 + 1.0)
            end
            return (pi / 40000.0) * (se - ss)
        else
            z1 = p.H - hs; z2 = p.H - he
            sz1 = 0.0; sz2 = 0.0
            for n in 0:4, k in 0:n
                bc = binomial(n, k) * p.dt^(n - k) * p.a^k / (k * p.b + 1.0)
                sz1 += A[n + 1] * bc * z1^(k * p.b + 1.0)
                sz2 += A[n + 1] * bc * z2^(k * p.b + 1.0)
            end
            return (pi / 40000.0) * (sz1 - sz2)
        end
    end
end

total_volume(p::TaperProfile; under_bark::Bool = false) =
    segment_volume(p, 0.0, p.H; under_bark)

form_factor_hohenadl(p::TaperProfile) =
    total_volume(p) / ((pi / 40000.0) * diameter_at_height(p, 0.1 * p.H)^2 * p.H)

form_factor_basal(p::TaperProfile) =
    total_volume(p) / ((pi / 40000.0) * p.c0^2 * p.H)

# ==============================================================================
# MODUL 1B: KOEFFIZIENTEN FÜR DAS 1-PUNKT-MODELL (ALLE 20 BAUMARTEN)
# ==============================================================================

const COEF_1PT = Dict{Symbol, NamedTuple}(
    :PiAb => (name="Picea abies",           dt_max=0.80, hip=(1.8104, 0.3590), b=(-4.8380, 21.1273,  1.3035), c2=(12.6104,  5.1364, -7.6961), sigma_v=0.0688),
    :AbAl => (name="Abies alba",            dt_max=0.80, hip=(0.1500, 0.9468), b=(-5.4767, 25.4514,  1.3096), c2=( 0.1854, -0.6681, -0.9167), sigma_v=0.0771),
    :PiSy => (name="Pinus sylvestris",      dt_max=0.80, hip=(3.5194, 0.1500), b=(-0.0950,  2.8227,  0.2740), c2=( 6.1584, -1.7073, -0.3100), sigma_v=0.0732),
    :LaDe => (name="Larix decidua",         dt_max=0.70, hip=(4.3932, 0.1935), b=(-2.1600, 11.1569,  0.7310), c2=(10.6085,  3.4870, -6.0336), sigma_v=0.0800),
    :PiSt => (name="Pinus strobus",         dt_max=0.80, hip=(0.6770, 0.5564), b=(-1.1719,  6.3766,  0.3963), c2=( 6.5055, -0.0057, -1.7366), sigma_v=0.0618),
    :PsMe => (name="Pseudotsuga menziesii", dt_max=0.80, hip=(0.1500, 0.8762), b=(-1.4691,  2.3351,  0.7372), c2=( 2.8018,  0.4876, -1.2787), sigma_v=0.0719),
    :PiCe => (name="Pinus cembra",          dt_max=0.80, hip=(0.1500, 0.8300), b=( 0.7401,  0.6449,  0.0185), c2=( 4.7587, -0.7011,  0.0024), sigma_v=0.0891),
    :PiNi => (name="Pinus nigra",           dt_max=0.80, hip=(5.6077, 0.1500), b=(-1.4346, -0.1071,  0.5868), c2=(-5.2381,  0.1864,  0.4389), sigma_v=0.0781),
    :ThPl => (name="Thuja plicata",         dt_max=0.80, hip=(0.1500, 0.8405), b=(-2.9320, -0.0843,  1.1100), c2=(-0.8011,  0.0819,  0.1359), sigma_v=0.1024),
    :PiMu => (name="Pinus mugo",            dt_max=0.80, hip=(0.1500, 0.8355), b=( 0.5130,  0.0932, -0.1485), c2=(-0.7222,  0.0096,  0.0463), sigma_v=0.0675),
    :AbGr => (name="Abies grandis",         dt_max=0.80, hip=(4.0211, 0.2114), b=(-0.6126, -0.0170,  0.2247), c2=(-1.0597,  0.0126,  0.0007), sigma_v=0.0626),
    :ChSp => (name="Chamaecyparis",         dt_max=0.80, hip=(2.4303, 0.1500), b=(-1.0407, -0.0085,  0.2924), c2=(-1.7404,  0.0222,  0.0457), sigma_v=0.1111),
    :FaSy => (name="Fagus sylvatica",       dt_max=0.35, hip=(5.2195, 0.1500), b=(-1.9775, 16.0706,  0.5255), c2=( 1.9633, -2.7408,  0.1885), sigma_v=0.0790),
    :QuSp => (name="Quercus spp.",          dt_max=0.50, hip=(0.1500, 0.9036), b=(-0.7010,  5.3098,  0.2638), c2=(-1.0483,  0.6681,  0.7036), sigma_v=0.0710),
    :JuRe => (name="Juglans regia",         dt_max=0.45, hip=(0.1714, 0.9500), b=(-2.2069,  0.0744,  1.2072), c2=(-4.7807,  0.2204,  1.1808), sigma_v=0.0770),
    :PoTr => (name="Populus tremula",       dt_max=0.35, hip=(1.4383, 0.1693), b=( 1.1180,  0.0189,  0.2944), c2=(-0.3232, -0.5021,  0.4009), sigma_v=0.0729),
    :FrSp => (name="Fraxinus spp.",         dt_max=0.50, hip=(5.6667, 0.1500), b=(-0.2698,  0.1464,  0.2984), c2=(-1.7679,  0.4031,  0.7977), sigma_v=0.0741),
    :BePe => (name="Betula pendula",        dt_max=0.35, hip=(2.2448, 0.3787), b=(-0.2252, -0.0259,  0.3829), c2=(-0.8365, -0.0228, -0.0685), sigma_v=0.0831),
    :AcSp => (name="Acer spp.",             dt_max=0.40, hip=(1.4383, 0.1693), b=( 0.7953, -0.0007,  0.0951), c2=(-2.1863,  0.0740,  0.1611), sigma_v=0.0618),
    :CaSa => (name="Castanea sativa",       dt_max=0.45, hip=(4.1547, 0.1500), b=( 0.1219, -0.0536,  0.4368), c2=(-1.5633, -0.2537, -0.2093), sigma_v=0.0911)
)

"""
    fit_taper_1pt(species::Symbol, H, dr; bark=nothing, max_c0_factor=1.8)

Komfort-Wrapper für das 1-Punkt-Modell anhand des Baumartencodes (z. B. `:PiAb`, `:FaSy`).
"""
function fit_taper_1pt(species::Symbol, H::Real, dr::Real;
                       bark::Union{NTuple{3, Float64}, Nothing} = nothing,
                       max_c0_factor::Float64 = 1.8)
    haskey(COEF_1PT, species) || throw(ArgumentError("Unbekannte Baumart: $species"))
    p = COEF_1PT[species]
    return fit_taper_1pt(H, dr; dt_max=p.dt_max, hip=p.hip, b_coef=p.b, c2_coef=p.c2,
                         bark=bark, max_c0_factor=max_c0_factor)
end

# ==============================================================================
# MODUL 2A: ERWEITERUNG FÜR d0.3H (ALLE 20 ARTEN)
# (Benötigt Modul 1 & Modul 1B; unabhängig von Modul 2B)
# ==============================================================================

_c2_2pt(x::Float64) = 0.12 + 0.78 * _plogis(x)
_w2_weight(kap0::Float64, kap1::Float64, h2::Float64, H::Float64) =
    0.20 + 0.80 * _plogis(kap0 + kap1 * (h2 / H - 0.30))

function _fit_taper_2pt_given_c2(H::Float64, dr::Float64, d2_eff::Float64, h2::Float64,
                                 dt_max::Float64, hip::NTuple{2, Float64},
                                 c2_exp::Float64,
                                 bark::Union{NTuple{3, Float64}, Nothing},
                                 max_c0_factor::Float64)
    dt = terminal_diameter(H, dt_max)
    hw = clamp(hip[1] * (1.0 + H)^hip[2] - hip[1], 0.01 * H, 0.85 * H)
    limit_c0 = max_c0_factor * dr

    h1 = 1.3
    d1 = max(dt, dr - 1.3)

    if h1 < hw && h2 >= hw
        err_b(b_t) = begin
            a_t  = (d2_eff - dt) / max(1e-6, H - h2)^b_t
            dw_t = a_t * (H - hw)^b_t + dt
            sw_t = -a_t * b_t * (H - hw)^(b_t - 1.0)
            c1_t = sw_t / (c2_exp * hw^(c2_exp - 1.0))
            c0_t = dw_t - c1_t * hw^c2_exp
            return (c0_t + c1_t * h1^c2_exp) - d1
        end
        b_lo, b_hi = 1e-4, 4.0
        el, eh = err_b(b_lo), err_b(b_hi)
        b_opt = if sign(el) != sign(eh)
            find_zero(err_b, (b_lo, b_hi), Bisection())
        else
            abs(el) < abs(eh) ? b_lo : b_hi
        end
        a  = (d2_eff - dt) / max(1e-6, H - h2)^b_opt
        dw = a * (H - hw)^b_opt + dt
        sw = -a * b_opt * (H - hw)^(b_opt - 1.0)
        c1 = sw / (c2_exp * hw^(c2_exp - 1.0))
        c0 = dw - c1 * hw^c2_exp
    elseif h1 >= hw
        b_opt = clamp(log(max(1e-6, d2_eff - dt) / max(1e-6, d1 - dt)) / log((H - h2) / (H - h1)), 0.05, 1.5)
        a  = (d1 - dt) / max(1e-6, H - h1)^b_opt
        dw = a * (H - hw)^b_opt + dt
        sw = -a * b_opt * (H - hw)^(b_opt - 1.0)
        c1 = sw / (c2_exp * hw^(c2_exp - 1.0))
        c0 = dw - c1 * hw^c2_exp
    else
        c1 = (d2_eff - d1) / (h2^c2_exp - h1^c2_exp)
        c0 = d1 - c1 * h1^c2_exp
        dw = c0 + c1 * hw^c2_exp
        sw = c1 * c2_exp * hw^(c2_exp - 1.0)
        b_opt = clamp((-sw * (H - hw)) / max(1e-6, dw - dt), 0.35, 1.5)
        a  = (dw - dt) / max(1e-6, H - hw)^b_opt
    end

    if c0 > limit_c0
        c0 = limit_c0
        c1 = (dw - c0) / (hw^c2_exp)
    end

    return TaperProfile(H, dr, hw, c0, dw, dt, a, b_opt, c1, c2_exp, bark)
end

const COEF_D03 = Dict{Symbol, NamedTuple}(
    :PiAb => (c2=( 18.8517, -5.6111), kap0=-0.2548, sigma_v=0.0338),
    :AbAl => (c2=( 12.6259, -4.6295), kap0=-0.2992, sigma_v=0.0500),
    :PiSy => (c2=(  3.9704, -2.4333), kap0=-0.8997, sigma_v=0.0437),
    :LaDe => (c2=(  9.2381, -3.6541), kap0= 0.0711, sigma_v=0.0340),
    :PiSt => (c2=(  7.3866, -2.5175), kap0=-0.3184, sigma_v=0.0332),
    :PsMe => (c2=(  9.7252, -3.6067), kap0=-0.1214, sigma_v=0.0355),
    :PiCe => (c2=(  1.0102, -0.4322), kap0= 0.0643, sigma_v=0.0456),
    :PiNi => (c2=( -2.9645, -0.4382), kap0=-0.5109, sigma_v=0.0369),
    :ThPl => (c2=( -0.7357, -0.1032), kap0= 0.1088, sigma_v=0.0459),
    :PiMu => (c2=( -3.0557, -0.0170), kap0=-0.0112, sigma_v=0.0487),
    :AbGr => (c2=(  0.3966,  0.2506), kap0=-1.1496, sigma_v=0.0310),
    :ChSp => (c2=(  0.0140,  0.1183), kap0=-0.3429, sigma_v=0.0696),
    :FaSy => (c2=(-10.1491,  4.0470), kap0=-0.1288, sigma_v=0.0518),
    :QuSp => (c2=(  1.1831,  0.6208), kap0=-0.5574, sigma_v=0.0441),
    :JuRe => (c2=( -2.6994, -0.5691), kap0=-0.8898, sigma_v=0.0517),
    :PoTr => (c2=( -3.7702,  0.1038), kap0= 0.3626, sigma_v=0.0367),
    :FrSp => (c2=( -3.3431,  0.8518), kap0= 0.0185, sigma_v=0.0426),
    :BePe => (c2=( -1.6855,  0.1167), kap0= 0.4311, sigma_v=0.0370),
    :AcSp => (c2=( -2.9490, -0.0035), kap0=-0.0502, sigma_v=0.0420),
    :CaSa => (c2=( -2.5494, -0.4833), kap0= 0.1575, sigma_v=0.0542)
)

function fit_taper_d03(H_in::Real, dr_in::Real, d03_in::Real;
                       dt_max::Real,
                       hip::NTuple{2, Float64},
                       b_coef::NTuple{3, Float64},
                       c2_coef::NTuple{3, Float64},
                       c2_d03_coef::NTuple{2, Float64},
                       kap0_d03::Real,
                       bark::Union{NTuple{3, Float64}, Nothing} = nothing,
                       max_c0_factor::Float64 = 1.8)
    H = Float64(H_in); dr = Float64(dr_in); d03 = Float64(d03_in)
    H >= 6.0 || throw(ArgumentError("Für d0.3H muss die Baumhöhe H >= 6.0 m betragen."))

    h2      = 0.3 * H
    p1      = fit_taper_1pt(H, dr; dt_max=dt_max, hip=hip, b_coef=b_coef, c2_coef=c2_coef)
    d03_1pt = diameter_at_height(p1, h2)
    w2      = _w2_weight(Float64(kap0_d03), 0.0, h2, H)
    d03_eff = w2 * d03 + (1.0 - w2) * d03_1pt

    c2_exp  = _c2_2pt(c2_d03_coef[1] + c2_d03_coef[2] * log1p(H))
    return _fit_taper_2pt_given_c2(H, dr, d03_eff, h2, Float64(dt_max), hip, c2_exp, bark, max_c0_factor)
end

function fit_taper_d03(species::Symbol, H::Real, dr::Real, d03::Real;
                       bark::Union{NTuple{3, Float64}, Nothing} = nothing,
                       max_c0_factor::Float64 = 1.8)
    (haskey(COEF_1PT, species) && haskey(COEF_D03, species)) || throw(ArgumentError("Unbekannte Baumart: $species"))
    p1 = COEF_1PT[species]
    p2 = COEF_D03[species]
    return fit_taper_d03(H, dr, d03; dt_max=p1.dt_max, hip=p1.hip, b_coef=p1.b, c2_coef=p1.c2,
                         c2_d03_coef=p2.c2, kap0_d03=p2.kap0, bark=bark, max_c0_factor=max_c0_factor)
end

# ==============================================================================
# MODUL 2B: ERWEITERUNG FÜR d7 IN 7.0 m HÖHE (ALLE 20 ARTEN)
# (Benötigt Modul 1 & Modul 1B; eigenständig lauffähig auch ohne Modul 2A)
# ==============================================================================

if !@isdefined(_c2_2pt)
    _c2_2pt(x::Float64) = 0.12 + 0.78 * _plogis(x)
    _w2_weight(kap0::Float64, kap1::Float64, h2::Float64, H::Float64) =
        0.20 + 0.80 * _plogis(kap0 + kap1 * (h2 / H - 0.30))

    function _fit_taper_2pt_given_c2(H::Float64, dr::Float64, d2_eff::Float64, h2::Float64,
                                     dt_max::Float64, hip::NTuple{2, Float64},
                                     c2_exp::Float64,
                                     bark::Union{NTuple{3, Float64}, Nothing},
                                     max_c0_factor::Float64)
        dt = terminal_diameter(H, dt_max)
        hw = clamp(hip[1] * (1.0 + H)^hip[2] - hip[1], 0.01 * H, 0.85 * H)
        limit_c0 = max_c0_factor * dr

        h1 = 1.3
        d1 = max(dt, dr - 1.3)

        if h1 < hw && h2 >= hw
            err_b(b_t) = begin
                a_t  = (d2_eff - dt) / max(1e-6, H - h2)^b_t
                dw_t = a_t * (H - hw)^b_t + dt
                sw_t = -a_t * b_t * (H - hw)^(b_t - 1.0)
                c1_t = sw_t / (c2_exp * hw^(c2_exp - 1.0))
                c0_t = dw_t - c1_t * hw^c2_exp
                return (c0_t + c1_t * h1^c2_exp) - d1
            end
            b_lo, b_hi = 1e-4, 4.0
            el, eh = err_b(b_lo), err_b(b_hi)
            b_opt = if sign(el) != sign(eh)
                find_zero(err_b, (b_lo, b_hi), Bisection())
            else
                abs(el) < abs(eh) ? b_lo : b_hi
            end
            a  = (d2_eff - dt) / max(1e-6, H - h2)^b_opt
            dw = a * (H - hw)^b_opt + dt
            sw = -a * b_opt * (H - hw)^(b_opt - 1.0)
            c1 = sw / (c2_exp * hw^(c2_exp - 1.0))
            c0 = dw - c1 * hw^c2_exp
        elseif h1 >= hw
            b_opt = clamp(log(max(1e-6, d2_eff - dt) / max(1e-6, d1 - dt)) / log((H - h2) / (H - h1)), 0.05, 1.5)
            a  = (d1 - dt) / max(1e-6, H - h1)^b_opt
            dw = a * (H - hw)^b_opt + dt
            sw = -a * b_opt * (H - hw)^(b_opt - 1.0)
            c1 = sw / (c2_exp * hw^(c2_exp - 1.0))
            c0 = dw - c1 * hw^c2_exp
        else
            c1 = (d2_eff - d1) / (h2^c2_exp - h1^c2_exp)
            c0 = d1 - c1 * h1^c2_exp
            dw = c0 + c1 * hw^c2_exp
            sw = c1 * c2_exp * hw^(c2_exp - 1.0)
            b_opt = clamp((-sw * (H - hw)) / max(1e-6, dw - dt), 0.35, 1.5)
            a  = (dw - dt) / max(1e-6, H - hw)^b_opt
        end

        if c0 > limit_c0
            c0 = limit_c0
            c1 = (dw - c0) / (hw^c2_exp)
        end

        return TaperProfile(H, dr, hw, c0, dw, dt, a, b_opt, c1, c2_exp, bark)
    end
end

const COEF_D7 = Dict{Symbol, NamedTuple}(
    :PiAb => (c2=(21.2940, -6.5171), kap0=-0.6942, kap1= 8.3181, sigma_v=0.0339),
    :AbAl => (c2=(-4.9589, -0.9649), kap0=-0.9787, kap1=19.9231, sigma_v=0.0574),
    :PiSy => (c2=(14.1516, -5.2889), kap0=-1.4016, kap1=12.3776, sigma_v=0.0503),
    :LaDe => (c2=( 9.4292, -3.9034), kap0=-0.0622, kap1=16.8870, sigma_v=0.0395),
    :PiSt => (c2=( 5.4552, -2.2559), kap0=-0.5960, kap1=10.3638, sigma_v=0.0316),
    :PsMe => (c2=(-4.0086, -0.6153), kap0=-0.3754, kap1=15.3836, sigma_v=0.0432),
    :PiCe => (c2=( 2.4249, -0.1275), kap0= 0.2545, kap1= 2.8690, sigma_v=0.0379),
    :PiNi => (c2=(-3.4616, -0.2947), kap0=-0.1299, kap1= 1.2316, sigma_v=0.0369),
    :ThPl => (c2=( 0.9980, -0.1184), kap0= 0.5966, kap1=-0.5706, sigma_v=0.0402),
    :PiMu => (c2=( 1.1355, -0.1020), kap0= 0.9937, kap1= 0.0045, sigma_v=0.0248),
    :AbGr => (c2=(-0.1872,  0.4443), kap0=-0.8090, kap1= 0.1454, sigma_v=0.0312),
    :ChSp => (c2=( 1.2007, -0.0626), kap0= 0.1141, kap1= 1.3397, sigma_v=0.0398),
    :FaSy => (c2=( 4.2191, -1.7032), kap0=-0.4942, kap1= 4.7495, sigma_v=0.0441),
    :QuSp => (c2=( 6.0424, -1.9686), kap0=-0.6358, kap1= 4.5025, sigma_v=0.0420),
    :JuRe => (c2=(-2.9710, -0.2936), kap0= 1.2925, kap1=-3.0182, sigma_v=0.0588),
    :PoTr => (c2=(-2.3458, -0.1829), kap0=-0.1709, kap1= 0.8283, sigma_v=0.0397),
    :FrSp => (c2=(-2.5373,  0.4783), kap0=-0.1663, kap1= 1.4953, sigma_v=0.0400),
    :BePe => (c2=(-3.6469,  0.6731), kap0= 1.5498, kap1=-0.1484, sigma_v=0.0360),
    :AcSp => (c2=(-2.4682,  0.1626), kap0=-1.3329, kap1= 1.0964, sigma_v=0.0440),
    :CaSa => (c2=(-0.8354, -0.2197), kap0= 2.2722, kap1= 0.0288, sigma_v=0.0699)
)

function fit_taper_d7(H_in::Real, dr_in::Real, d7_in::Real;
                      dt_max::Real,
                      hip::NTuple{2, Float64},
                      b_coef::NTuple{3, Float64},
                      c2_coef::NTuple{3, Float64},
                      c2_d7_coef::NTuple{2, Float64},
                      kap0_d7::Real,
                      kap1_d7::Real,
                      bark::Union{NTuple{3, Float64}, Nothing} = nothing,
                      max_c0_factor::Float64 = 1.8)
    H = Float64(H_in); dr = Float64(dr_in); d7 = Float64(d7_in)
    H >= 10.0 || throw(ArgumentError("Für d7 muss die Baumhöhe H >= 10.0 m betragen."))

    h2     = 7.0
    p1     = fit_taper_1pt(H, dr; dt_max=dt_max, hip=hip, b_coef=b_coef, c2_coef=c2_coef)
    d7_1pt = diameter_at_height(p1, h2)
    w2     = _w2_weight(Float64(kap0_d7), Float64(kap1_d7), h2, H)
    d7_eff = w2 * d7 + (1.0 - w2) * d7_1pt

    c2_exp = _c2_2pt(c2_d7_coef[1] + c2_d7_coef[2] * log1p(H))
    return _fit_taper_2pt_given_c2(H, dr, d7_eff, h2, Float64(dt_max), hip, c2_exp, bark, max_c0_factor)
end

function fit_taper_d7(species::Symbol, H::Real, dr::Real, d7::Real;
                      bark::Union{NTuple{3, Float64}, Nothing} = nothing,
                      max_c0_factor::Float64 = 1.8)
    (haskey(COEF_1PT, species) && haskey(COEF_D7, species)) || throw(ArgumentError("Unbekannte Baumart: $species"))
    p1 = COEF_1PT[species]
    p2 = COEF_D7[species]
    return fit_taper_d7(H, dr, d7; dt_max=p1.dt_max, hip=p1.hip, b_coef=p1.b, c2_coef=p1.c2,
                        c2_d7_coef=p2.c2, kap0_d7=p2.kap0, kap1_d7=p2.kap1, bark=bark, max_c0_factor=max_c0_factor)
end

# ==============================================================================
# MODUL 3: ANWENDUNGSBEISPIEL & FEHLERFORTPFLANZUNG (WORKED EXAMPLE PiAb)
# ==============================================================================

sp     = :PiAb
H      = 24.0   # Gesamthöhe [m]
dbh    = 32.0   # BHD [cm]
d03    = 26.8   # Durchmesser in 0.3 * H (= 7.2 m) [cm]
d7     = 27.0   # Durchmesser in 7.0 m Höhe [cm]
dt_max = COEF_1PT[sp].dt_max
dr     = dbh_to_dr(dbh, H, dt_max)

p1    = fit_taper_1pt(sp, H, dr)
p_d03 = fit_taper_d03(sp, H, dr, d03)
p_d7  = fit_taper_d7(sp, H, dr, d7)

println("=== Worked Example ($sp, H=$H m, DBH=$dbh cm) ===")
println("1-Punkt        : b=", round(p1.b, digits=4), " c2=", round(p1.c2, digits=4),
        " c0=", round(p1.c0, digits=4), " dw=", round(p1.dw, digits=4),
        " | V_ob = ", round(total_volume(p1), digits=4), " m³")
println("2-Punkt (d0.3H): b=", round(p_d03.b, digits=4), " c2=", round(p_d03.c2, digits=4),
        " c0=", round(p_d03.c0, digits=4), " dw=", round(p_d03.dw, digits=4),
        " | V_ob = ", round(total_volume(p_d03), digits=4), " m³")
println("2-Punkt (d7)   : b=", round(p_d7.b, digits=4), " c2=", round(p_d7.c2, digits=4),
        " c0=", round(p_d7.c0, digits=4), " dw=", round(p_d7.dw, digits=4),
        " | V_ob = ", round(total_volume(p_d7), digits=4), " m³ | h(7.0) = ", round(height_at_diameter(p_d7, 7.0), digits=2), " m")

# Fehlerfortpflanzung (mit Rinde, exakt wie Tabelle 4 im Paper)
σ_H   = 0.8   # Höhenmessfehler [m]
σ_dbh = 0.3   # BHD-Messfehler [cm]
σ_d03 = 1.2   # d0.3H-Messfehler [cm] (optisch, z. B. Spiegelrelaskop)
σ_d7  = 0.5   # d7-Messfehler [cm] (mechanisch, Teleskop-Stangenkluppe)

vol_1(H_v, d_v)         = total_volume(fit_taper_1pt(sp, H_v, dbh_to_dr(d_v, H_v, dt_max)))
vol_03(H_v, d_v, d03_v) = total_volume(fit_taper_d03(sp, H_v, dbh_to_dr(d_v, H_v, dt_max), d03_v))
vol_7(H_v, d_v, d7_v)   = total_volume(fit_taper_d7(sp, H_v, dbh_to_dr(d_v, H_v, dt_max), d7_v))

ϵ = 1e-5
V1 = vol_1(H, dbh)
σ_meas1 = sqrt(((vol_1(H+ϵ, dbh) - vol_1(H-ϵ, dbh))/(2ϵ) * σ_H)^2 +
               ((vol_1(H, dbh+ϵ) - vol_1(H, dbh-ϵ))/(2ϵ) * σ_dbh)^2)
σ_mod1  = COEF_1PT[sp].sigma_v * V1
σ_tot1  = hypot(σ_mod1, σ_meas1)

V03 = vol_03(H, dbh, d03)
dV03_dH = (vol_03(H+ϵ, dbh, diameter_at_height(p_d03, 0.3*(H+ϵ))) -
           vol_03(H-ϵ, dbh, diameter_at_height(p_d03, 0.3*(H-ϵ)))) / (2ϵ)
σ_meas03 = sqrt((dV03_dH * σ_H)^2 +
                ((vol_03(H, dbh+ϵ, d03) - vol_03(H, dbh-ϵ, d03))/(2ϵ) * σ_dbh)^2 +
                ((vol_03(H, dbh, d03+ϵ) - vol_03(H, dbh, d03-ϵ))/(2ϵ) * σ_d03)^2)
σ_mod03  = COEF_D03[sp].sigma_v * V03
σ_tot03  = hypot(σ_mod03, σ_meas03)

V7 = vol_7(H, dbh, d7)
σ_meas7 = sqrt(((vol_7(H+ϵ, dbh, d7) - vol_7(H-ϵ, dbh, d7))/(2ϵ) * σ_H)^2 +
               ((vol_7(H, dbh+ϵ, d7) - vol_7(H, dbh-ϵ, d7))/(2ϵ) * σ_dbh)^2 +
               ((vol_7(H, dbh, d7+ϵ) - vol_7(H, dbh, d7-ϵ))/(2ϵ) * σ_d7)^2)
σ_mod7  = COEF_D7[sp].sigma_v * V7
σ_tot7  = hypot(σ_mod7, σ_meas7)

println("\n--- Fehlerfortpflanzung (Tabelle 4 im Paper) ---")
println("1-Punkt        : V = ", round(V1, digits=4),  " | σ_mod = ", round(σ_mod1, digits=4),  " | σ_meas = ", round(σ_meas1, digits=4),  " | σ_tot = ", round(σ_tot1, digits=4),  " (", round(100*σ_tot1/V1, digits=1), " %)")
println("2-Punkt (d0.3H): V = ", round(V03, digits=4), " | σ_mod = ", round(σ_mod03, digits=4), " | σ_meas = ", round(σ_meas03, digits=4), " | σ_tot = ", round(σ_tot03, digits=4), " (", round(100*σ_tot03/V03, digits=1), " %)")
println("2-Punkt (d7)   : V = ", round(V7, digits=4),  " | σ_mod = ", round(σ_mod7, digits=4),  " | σ_meas = ", round(σ_meas7, digits=4),  " | σ_tot = ", round(σ_tot7, digits=4),  " (", round(100*σ_tot7/V7, digits=1), " %)")

# ==============================================================================
# MODUL 4: FORMZAHL-BENCHMARK GEGEN POLLANSCHÜTZ, KENNEL, BRAUN & rBDAT (PiAb)
# ==============================================================================

using Plots
using Plots.PlotMeasures
using RCall

R"library(rBDAT)"

function get_piab_prof_for_hd01(H::Float64, hd_01::Float64)
    dt_max     = COEF_1PT[:PiAb].dt_max
    dt         = terminal_diameter(H, dt_max)
    d01_target = dt + (90.0 * H) / hd_01
    err(dr_t)  = diameter_at_height(fit_taper_1pt(:PiAb, H, dr_t), 0.1 * H) - d01_target
    dr_lo, dr_hi = max(0.05, dt + 0.01), max(20.0, 3.0 * d01_target + 10.0)
    dr_opt = sign(err(dr_lo)) != sign(err(dr_hi)) ? find_zero(err, (dr_lo, dr_hi), Bisection()) : d01_target + 1.3
    return fit_taper_1pt(:PiAb, H, dr_opt)
end

function fz_pollanschuetz_piab(d_cm::Float64, h_m::Float64)
    d_cm < 5.0 && return NaN
    d_dm = d_cm / 10.0; h_dm = h_m * 10.0
    b1, b2, b3, b4, b5, b6, b7 = d_cm < 10.6 ?
        (0.563443, -0.12731, -8.55022, 0.0, 0.0, 7.6331, 0.0) :
        (0.46818, -0.013919, -28.213, 0.37474, -0.28875, 28.279, 0.0)
    return b1 + b2 * log(d_dm)^2 + b3 / h_dm + b4 / d_dm + b5 / d_dm^2 + b6 / (d_dm * h_dm) + b7 / (d_dm^2 * h_dm)
end

function fz_kennel_piab(d_cm::Float64, h_m::Float64)
    d_cm <= 7.0 && return NaN
    ca0, ca1, ca2 = -3.59624, 1.80213, -0.288243
    cb0, cb1, cb2 =  1.06247, -0.128993, 0.0353434
    cc0, cc1, cc2 =  0.142264, -0.058259, 0.00459854
    t1 = ca0 + ca1 * log(d_cm) + ca2 * log(d_cm)^2
    t2 = cb0 + cb1 * log(d_cm) + cb2 * log(d_cm)^2
    t3 = cc0 + cc1 * log(d_cm) + cc2 * log(d_cm)^2
    return exp(t1 + t2 * log(h_m) + t3 * log(h_m)^2) / h_m
end

function fz_braun_piab(d_cm::Float64, h_m::Float64, d03h_cm::Float64)
    d_cm < 10.6 && return NaN
    d_dm = d_cm / 10.0; h_dm = h_m * 10.0; d03h_dm = d03h_cm / 10.0
    a, b1, b2, b3 = -0.243560, 0.827140, 0.000291030, 0.0287120
    return a + b1 * (d03h_dm / d_dm) + b2 * (h_dm / d_dm) + b3 / d_dm
end

function vol_rbdat_d7_piab(d_cm::Float64, h_m::Float64, d7_cm::Float64)
    h_m < 10.0 && return NaN
    v_res = rcopy(R"as.numeric(rBDAT::getVolume(list(spp = 1, D1 = $d_cm, H1 = 1.3, D2 = $d7_cm, H2 = 7.0, H = $h_m, A = 0.0, B = $h_m, iAB = 'H', bark = TRUE)))")
    return v_res[1]
end

H_grid    = collect(0.25:0.25:40.0)
hd_ratios = [150.0, 100.0, 65.0, 35.0]
colors    = [:crimson, :goldenrod3, :teal, :midnightblue]

function make_panel(title_str::String, eval_f01;
                    ylims_tup::Tuple{Float64, Float64} = (0.35, 0.68),
                    show_xlabel::Bool = false, show_ylabel::Bool = true)
    p = plot(title=title_str, titlefontsize=9, xlabel=show_xlabel ? "H [m]" : "",
             ylabel=show_ylabel ? "f₀.₁H [-]" : "", xlim=(0.0, 40.0), ylim=ylims_tup,
             legend=false, grid=true, gridalpha=0.25)
    for (hd, col) in zip(hd_ratios, colors)
        plot!(p, H_grid, [eval_f01(h, hd) for h in H_grid], color=col, lw=1.8, label="")
    end
    return p
end

p1_left = make_panel("Pollanschütz / Schieler (stem wood, DBH ≥ 5 cm)", (h, hd) -> begin
    h <= 1.3 && return NaN
    p1 = get_piab_prof_for_hd01(h, hd); dbh = diameter_at_height(p1, 1.3); d01 = diameter_at_height(p1, 0.1 * h)
    f13 = fz_pollanschuetz_piab(dbh, h)
    return isnan(f13) ? NaN : f13 * (dbh / d01)^2
end; ylims_tup=(0.3, 0.59), show_ylabel=true)

p1_right = make_panel("Present 1-point model (stem wood, h ≥ 0.3 m, DBH ≥ 5 cm)", (h, hd) -> begin
    h <= 1.3 && return NaN
    p1 = get_piab_prof_for_hd01(h, hd)
    diameter_at_height(p1, 1.3) < 5.0 && return NaN
    d01 = diameter_at_height(p1, 0.1 * h)
    return segment_volume(p1, 0.3, h) / ((pi / 40000.0) * d01^2 * h)
end; ylims_tup=(0.3, 0.59), show_ylabel=false)

p2_left = make_panel("Kennel (merchantable wood, DBH > 7 cm)", (h, hd) -> begin
    h <= 1.3 && return NaN
    p1 = get_piab_prof_for_hd01(h, hd); dbh = diameter_at_height(p1, 1.3); d01 = diameter_at_height(p1, 0.1 * h)
    f13 = fz_kennel_piab(dbh, h)
    return isnan(f13) ? NaN : f13 * (dbh / d01)^2
end; ylims_tup=(0.0, 0.62), show_ylabel=true)

p2_right = make_panel("Present 1-point model (merchantable wood, d ≥ 7 cm)", (h, hd) -> begin
    h < 1.5 && return NaN
    p1 = get_piab_prof_for_hd01(h, hd); d01 = diameter_at_height(p1, 0.1 * h)
    return segment_volume(p1, 0.0, height_at_diameter(p1, 7.0)) / ((pi / 40000.0) * d01^2 * h)
end; ylims_tup=(0.0, 0.62), show_ylabel=false)

form_devs   = [0.92, 1.00, 1.08]
form_styles = [:dot, :solid, :dash]

function make_panel_2pt(title_str::String, eval_f01_dev;
                        ylims_tup::Tuple{Float64, Float64} = (0.32, 0.65),
                        show_xlabel::Bool = false, show_ylabel::Bool = true)
    p = plot(title=title_str, titlefontsize=9, xlabel=show_xlabel ? "H [m]" : "",
             ylabel=show_ylabel ? "f₀.₁H [-]" : "", xlim=(0.0, 40.0), ylim=ylims_tup,
             legend=false, grid=true, gridalpha=0.25)
    for (hd, col) in zip(hd_ratios, colors)
        for (mult, ls) in zip(form_devs, form_styles)
            lw_val = mult == 1.0 ? 1.8 : 1.1
            la_val = mult == 1.0 ? 1.0 : 0.85
            plot!(p, H_grid, [eval_f01_dev(h, hd, mult) for h in H_grid],
                  color=col, lw=lw_val, linestyle=ls, linealpha=la_val, label="")
        end
    end
    return p
end

p3_left = make_panel_2pt("Braun (stem wood with d₀.₃H, DBH ≥ 10.6 cm)", (h, hd, mult) -> begin
    h <= 1.3 && return NaN
    p1 = get_piab_prof_for_hd01(h, hd); dbh = diameter_at_height(p1, 1.3)
    d01 = diameter_at_height(p1, 0.1 * h); dt = terminal_diameter(h, 0.8)
    d03 = dt + mult * (diameter_at_height(p1, 0.3 * h) - dt)
    f13 = fz_braun_piab(dbh, h, d03)
    return isnan(f13) ? NaN : f13 * (dbh / d01)^2
end; ylims_tup=(0.30, 0.68), show_ylabel=true)

p3_right = make_panel_2pt("Present 2-point model (stem wood with d₀.₃H, h ≥ 0.3 m)", (h, hd, mult) -> begin
    h < 6.0 && return NaN
    p1 = get_piab_prof_for_hd01(h, hd)
    diameter_at_height(p1, 1.3) < 5.0 && return NaN
    dt  = terminal_diameter(h, 0.8)
    d03 = dt + mult * (diameter_at_height(p1, 0.3 * h) - dt)
    p2  = fit_taper_d03(:PiAb, h, p1.dr, d03)
    d01 = diameter_at_height(p2, 0.1 * h)
    return segment_volume(p2, 0.3, h) / ((pi / 40000.0) * d01^2 * h)
end; ylims_tup=(0.30, 0.68), show_ylabel=false)

p4_left = make_panel_2pt("rBDAT / Kublin (stem wood with d₇, H ≥ 10 m)", (h, hd, mult) -> begin
    h < 10.0 && return NaN
    p1 = get_piab_prof_for_hd01(h, hd); dbh = diameter_at_height(p1, 1.3)
    d01 = diameter_at_height(p1, 0.1 * h); dt = terminal_diameter(h, 0.8)
    d7 = dt + mult * (diameter_at_height(p1, 7.0) - dt)
    v_bdat = vol_rbdat_d7_piab(dbh, h, d7)
    return isnan(v_bdat) ? NaN : v_bdat / ((pi / 40000.0) * d01^2 * h)
end; ylims_tup=(0.39, 0.71), show_xlabel=true, show_ylabel=true)

p4_right = make_panel_2pt("Present 2-point model (stem wood with d₇)", (h, hd, mult) -> begin
    h < 10.0 && return NaN
    p1 = get_piab_prof_for_hd01(h, hd); dt = terminal_diameter(h, 0.8)
    d7 = dt + mult * (diameter_at_height(p1, 7.0) - dt)
    p2 = fit_taper_d7(:PiAb, h, p1.dr, d7)
    d01 = diameter_at_height(p2, 0.1 * h)
    return segment_volume(p2, 0.0, h) / ((pi / 40000.0) * d01^2 * h)
end; ylims_tup=(0.39, 0.71), show_xlabel=true, show_ylabel=false)

p_leg = plot(framestyle=:none, xlim=(0, 1), ylim=(0, 1), legend=:top, legend_columns=4, legendfontsize=8, foreground_color_legend=:gray)
for (hd, col) in zip(hd_ratios, colors)
    plot!(p_leg, [NaN], [NaN], color=col, lw=2.0, label="0.9 H / (d₀.₁H - dₜ) = $(Int(hd))")
end
plot!(p_leg, [NaN], [NaN], color=:black, lw=1.1, ls=:dot,   label="d₂: -8 %")
plot!(p_leg, [NaN], [NaN], color=:black, lw=1.8, ls=:solid, label="d₂: ±0 % (baseline)")
plot!(p_leg, [NaN], [NaN], color=:black, lw=1.1, ls=:dash,  label="d₂: +8 %")

plt_comp = plot(p_leg, p1_left, p1_right, p2_left, p2_right, p3_left, p3_right, p4_left, p4_right,
                layout=@layout([leg{0.06h}; grid(4, 2)]), size=(980, 1250), margin=3mm, top_margin=2mm)
savefig(plt_comp, "form_factors_comparison_piab.pdf")
savefig(plt_comp, "form_factors_comparison_piab.png")
display(plt_comp)


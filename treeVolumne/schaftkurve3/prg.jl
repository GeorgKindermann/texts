using Roots

# ==============================================================================
# 1. DATENSTRUKTUR & GRUNDFUNKTIONEN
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

_plogis(x::Float64) = 1.0 / (1.0 + exp(-x))

function terminal_diameter(H::Real, dt_max::Real)
    dt_0 = min(0.1, 0.25 * Float64(dt_max))
    return H >= 1.3 ? Float64(dt_max) : dt_0 + (Float64(dt_max) - dt_0) * (1.0 - ((1.3 - H) / 1.3)^2)
end

dbh_to_dr(dbh::Real, H::Real, dt_max::Real) =
    H < 1.3 ? terminal_diameter(H, dt_max) + Float64(H) : Float64(dbh) + 1.3

dr_to_dbh(dr::Real, H::Real) =
    H < 1.3 ? 0.0 : max(0.0, Float64(dr) - 1.3)

# ==============================================================================
# 2. KALIBRIERUNG (1-PUNKT & 2-PUNKT MIT EXAKTEM DURCHGANG)
# ==============================================================================

"""
    fit_taper_1pt(H, dr; dt_max, hip, b_coef, c2_coef, bark=nothing, max_c0_factor=1.8)

Erstellt das C1-stetige Schaftprofil aus Gesamthöhe `H` [m] und Referenzdurchmesser `dr` [cm].
Verläuft exakt durch (1.3 m, DBH) für H >= 1.3 m.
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
    b_exp  = _plogis(b_coef[1]  + b_coef[2]  / H_eff    + b_coef[3]  * log1p(dr))
    c2_exp = _plogis(c2_coef[1] + c2_coef[2] * log1p(H) + c2_coef[3] * log1p(dr))
    limit_c0 = max_c0_factor * dr

    if H < 1.3
        c0 = min(dt + H, limit_c0)
        f_a(a_t) = begin
            dw_t = a_t * (H - hw)^b_exp + dt
            sw_t = -a_t * b_exp * (H - hw)^(b_exp - 1.0)
            c1_t = sw_t / (c2_exp * hw^(c2_exp - 1.0))
            return (dw_t - c1_t * hw^c2_exp) - c0
        end
        el, eh = f_a(1e-5), f_a(max(1.0, c0 * 5.0))
        a  = (sign(el) != sign(eh)) ? find_zero(f_a, (1e-5, max(1.0, c0 * 5.0)), Bisection()) :
                                      (c0 - dt) / max(1e-6, H - hw)^b_exp
        dw = a * (H - hw)^b_exp + dt
        sw = -a * b_exp * (H - hw)^(b_exp - 1.0)
        c1 = sw / (c2_exp * hw^(c2_exp - 1.0))
        return TaperProfile(H, dr, hw, c0, dw, dt, a, b_exp, c1, c2_exp, bark)
    end

    h1 = min(1.3, (1.3 / 1.6) * H)
    d1 = max(dt, dr - h1)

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

"""
    fit_taper_2pt(H, dr, d03; dt_max, hip, c2_2pt_coef, bark=nothing, max_c0_factor=1.8)

Erstellt das C1-stetige Schaftprofil aus `H` [m], `dr` [cm] und `d03` [cm] (Durchmesser in 0.3 * H).
Verläuft exakt durch beide Messpunkte (1.3 m, DBH) und (0.3 * H, d03).
"""
function fit_taper_2pt(H_in::Real, dr_in::Real, d03_in::Real;
                       dt_max::Real,
                       hip::NTuple{2, Float64},
                       c2_2pt_coef::NTuple{4, Float64},
                       bark::Union{NTuple{3, Float64}, Nothing} = nothing,
                       max_c0_factor::Float64 = 1.8)
    H   = Float64(H_in)
    dr  = Float64(dr_in)
    d03 = Float64(d03_in)
    H > 0.0 || throw(ArgumentError("Baumhöhe H muss > 0 sein."))
    dr > 0.0 || throw(ArgumentError("Referenzdurchmesser dr muss > 0 sein."))
    d03 > 0.0 || throw(ArgumentError("d03 muss > 0 sein."))
    dt  = terminal_diameter(H, dt_max)
    hw  = clamp(hip[1] * (1.0 + H)^hip[2] - hip[1], 0.01 * H, 0.85 * H)

    q03 = d03 / dr
    c2_exp = _plogis(c2_2pt_coef[1] + c2_2pt_coef[2] * log1p(H) + c2_2pt_coef[3] * log1p(dr) + c2_2pt_coef[4] * q03)
    limit_c0 = max_c0_factor * dr

    h1 = 1.3
    d1 = max(dt, dr - 1.3)
    h2 = 0.3 * H

    if h1 < hw && h2 >= hw
        err_b(b_t) = begin
            a_t  = (d03 - dt) / max(1e-6, H - h2)^b_t
            dw_t = a_t * (H - hw)^b_t + dt
            sw_t = -a_t * b_t * (H - hw)^(b_t - 1.0)
            c1_t = sw_t / (c2_exp * hw^(c2_exp - 1.0))
            c0_t = dw_t - c1_t * hw^c2_exp
            return (c0_t + c1_t * h1^c2_exp) - d1
        end
        el, eh = err_b(0.05), err_b(1.8)
        b_opt = (sign(el) != sign(eh)) ? find_zero(err_b, (0.05, 1.8), Bisection()) :
                clamp(log((d03 - dt) / (d1 - dt)) / log((H - h2) / (H - h1)), 0.05, 1.2)
        a  = (d03 - dt) / max(1e-6, H - h2)^b_opt
        dw = a * (H - hw)^b_opt + dt
        sw = -a * b_opt * (H - hw)^(b_opt - 1.0)
        c1 = sw / (c2_exp * hw^(c2_exp - 1.0))
        c0 = dw - c1 * hw^c2_exp
        if c0 > limit_c0
            c0 = limit_c0
            c1 = (dw - c0) / (hw^c2_exp)
        end
        return TaperProfile(H, dr, hw, c0, dw, dt, a, b_opt, c1, c2_exp, bark)
    else
        b_opt = clamp(log((d03 - dt) / (d1 - dt)) / log((H - h2) / (H - h1)), 0.05, 1.2)
        a  = (d1 - dt) / max(1e-6, H - h1)^b_opt
        dw = a * (H - hw)^b_opt + dt
        sw = -a * b_opt * (H - hw)^(b_opt - 1.0)
        c1 = sw / (c2_exp * hw^(c2_exp - 1.0))
        c0 = dw - c1 * hw^c2_exp
        if c0 > limit_c0
            c0 = limit_c0
            c1 = (dw - c0) / (hw^c2_exp)
        end
        return TaperProfile(H, dr, hw, c0, dw, dt, a, b_opt, c1, c2_exp, bark)
    end
end

# ==============================================================================
# 3. ANALYTISCHE AUSWERTUNG (Durchmesser, Höhe, Volumen, Formzahlen)
# ==============================================================================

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
# 4. ANWENDUNGSBEISPIEL (DIREKTES EINSETZEN DER KOEFFIZIENTEN AUS TABELLE 2 & 3)
# ==============================================================================

H      = 24.0   # Gesamthöhe [m]
dbh    = 32.0   # BHD [cm]
d03    = 26.8   # Durchmesser in 0.3 * H (= 7.2 m) [cm]
dt_max = 0.8    # Wipfeldurchmesser (z. B. 0.80 cm für Picea abies)
dr     = dbh_to_dr(dbh, H, dt_max)

# Optional: Rindenkoeffizienten (α, β, γ) [cm] nach Rössler (2008) einsetzen:
bark_params = nothing

# 1. Anwendung mit (H, dr) – Koeffizienten für PiAb aus Tabelle 2:
p1 = fit_taper_1pt(H, dr;
    dt_max  = dt_max,
    hip     = (1.8104, 0.3590),
    b_coef  = (-4.3246, 21.6553, 1.0848),
    c2_coef = (4.5067, -2.7016, 0.9344),
    bark    = bark_params
)

println("1-Punkt: d(1.3m) = ", round(diameter_at_height(p1, 1.3), digits=2), " cm | ",
        "V = ", round(total_volume(p1), digits=4), " m³ | ",
        "f_0.1H = ", round(form_factor_hohenadl(p1), digits=4))

# 2. Anwendung mit (H, dr, d03) – Koeffizienten für PiAb aus Tabelle 3:
p2 = fit_taper_2pt(H, dr, d03;
    dt_max      = dt_max,
    hip         = (1.8104, 0.3590),
    c2_2pt_coef = (-17.3262, -1.9630, 0.1407, 29.4127),
    bark        = bark_params
)

println("2-Punkt: d(1.3m) = ", round(diameter_at_height(p2, 1.3), digits=2), " cm | ",
        "d(0.3H) = ", round(diameter_at_height(p2, 0.3 * H), digits=2), " cm | ",
        "V = ", round(total_volume(p2), digits=4), " m³")

# Typische Messfehler (Standardabweichungen) stehender Waldinventurmessungen:
σ_H   = 0.8   # Höhenmessfehler [m] (ca. 3.3 %)
σ_dbh = 0.3   # BHD-Messfehler [cm] (ca. 1.0 %)
σ_d03 = 1.2   # d0.3H-Messfehler [cm] (ca. 4.5 %, z. B. Spiegelrelaskop)

# Relative Modellfehler (Liegendmessungen, PiAb aus Tabelle 2 & 3):
σ_mod1_rel = 0.0688
σ_mod2_rel = 0.0560

# Hilfsfunktionen für Volumenberechnung direkt aus (H, dbh) bzw. (H, dbh, d03):
vol_1pt(H_val, dbh_val) = total_volume(fit_taper_1pt(H_val, dbh_to_dr(dbh_val, H_val, dt_max);
    dt_max=dt_max, hip=(1.8104, 0.3590), b_coef=(-4.3246, 21.6553, 1.0848), c2_coef=(4.5067, -2.7016, 0.9344)))

vol_2pt(H_val, dbh_val, d03_val) = total_volume(fit_taper_2pt(H_val, dbh_to_dr(dbh_val, H_val, dt_max), d03_val;
    dt_max=dt_max, hip=(1.8104, 0.3590), c2_2pt_coef=(-17.3262, -1.9630, 0.1407, 29.4127)))

# Partielle Ableitungen (zentrale finite Differenzen):
ϵ = 1e-5
dV1_dH   = (vol_1pt(H + ϵ, dbh) - vol_1pt(H - ϵ, dbh)) / (2ϵ)
dV1_ddbh = (vol_1pt(H, dbh + ϵ) - vol_1pt(H, dbh - ϵ)) / (2ϵ)

dV2_dH   = (vol_2pt(H + ϵ, dbh, d03) - vol_2pt(H - ϵ, dbh, d03)) / (2ϵ)
dV2_ddbh = (vol_2pt(H, dbh + ϵ, d03) - vol_2pt(H, dbh - ϵ, d03)) / (2ϵ)
dV2_dd03 = (vol_2pt(H, dbh, d03 + ϵ) - vol_2pt(H, dbh, d03 - ϵ)) / (2ϵ)

# Fehlerfortpflanzung (1. Ordnung):
V1 = vol_1pt(H, dbh)
σ_mod1  = σ_mod1_rel * V1
σ_meas1 = sqrt((dV1_dH * σ_H)^2 + (dV1_ddbh * σ_dbh)^2)
σ_tot1  = sqrt(σ_mod1^2 + σ_meas1^2)

V2 = vol_2pt(H, dbh, d03)
σ_mod2  = σ_mod2_rel * V2
σ_meas2 = sqrt((dV2_dH * σ_H)^2 + (dV2_ddbh * σ_dbh)^2 + (dV2_dd03 * σ_d03)^2)
σ_tot2  = sqrt(σ_mod2^2 + σ_meas2^2)

println("\n--- Fehlerfortpflanzung (Worked Example) ---")
println("1-Punkt: V = ", round(V1, digits=4), " m³ | σ_mod = ", round(σ_mod1, digits=4),
        " | σ_meas = ", round(σ_meas1, digits=4), " | σ_tot = ", round(σ_tot1, digits=4),
        " (", round(100 * σ_tot1 / V1, digits=1), " %)")
println("2-Punkt: V = ", round(V2, digits=4), " m³ | σ_mod = ", round(σ_mod2, digits=4),
        " | σ_meas = ", round(σ_meas2, digits=4), " | σ_tot = ", round(σ_tot2, digits=4),
        " (", round(100 * σ_tot2 / V2, digits=1), " %)")


# Referenzprofil der wahren Schaftkurve (für Ablesung bei 0.3 * (H ± ϵ)):
p2_true = fit_taper_2pt(H, dbh_to_dr(dbh, H, dt_max), d03;
    dt_max=dt_max, hip=(1.8104, 0.3590), c2_2pt_coef=(-17.3262, -1.9630, 0.1407, 29.4127))

# Totalableitung nach H inkl. indirekter Verschiebung der Messhöhe 0.3*(H ± ϵ):
dV2_dH_tot = (vol_2pt(H + ϵ, dbh, diameter_at_height(p2_true, 0.3 * (H + ϵ))) -
              vol_2pt(H - ϵ, dbh, diameter_at_height(p2_true, 0.3 * (H - ϵ)))) / (2ϵ)

# Fehlerfortpflanzung (1. Ordnung) für das 2-Punkt-Modell:
σ_meas2 = sqrt((dV2_dH_tot * σ_H)^2 + (dV2_ddbh * σ_dbh)^2 + (dV2_dd03 * σ_d03)^2)
σ_tot2  = sqrt(σ_mod2^2 + σ_meas2^2)

println("2-Punkt (inkl. 0.3H-Höhenkopplung): V = ", round(V2, digits=4),
        " m³ | σ_mod = ", round(σ_mod2, digits=4),
        " | σ_meas = ", round(σ_meas2, digits=4),
        " | σ_tot = ", round(σ_tot2, digits=4),
        " (", round(100 * σ_tot2 / V2, digits=1), " %)")


# Optional: Rindenkoeffizienten (α, β, γ) [cm] nach Rössler (2008) für Picea abies:
bark_params = (0.145, 0.056, 0.0)
p1 = fit_taper_1pt(H, dr;
    dt_max  = dt_max,
    hip     = (1.8104, 0.3590),
    b_coef  = (-4.3246, 21.6553, 1.0848),
    c2_coef = (4.5067, -2.7016, 0.9344),
    bark    = bark_params
)
p2 = fit_taper_2pt(H, dr, d03;
    dt_max      = dt_max,
    hip         = (1.8104, 0.3590),
    c2_2pt_coef = (-17.3262, -1.9630, 0.1407, 29.4127),
    bark        = bark_params
)
println("Derbholzhöhe (d = 7 cm): h = ", round(height_at_diameter(p2, 7.0), digits=2), " m | ",
        "Volumen o. R. = ", round(total_volume(p2; under_bark=true), digits=4), " m³")

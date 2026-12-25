# julia -t auto
using DataFrames, CSV, CodecBzip2
using StatsBase, LsqFit, GLM, Interpolations, Integrals, Optim, Roots, LinearAlgebra, Random, Plots, Measures, PNGFiles, JpegTurbo
using Base.Threads

# ==============================================================================
# 1. HILFSFUNKTIONEN (Wipfel, Glättung, C1-Taper-Solver & Optimierung)
# ==============================================================================

_plogis(x::Float64) = 1.0 / (1.0 + exp(-clamp(x, -30.0, 30.0)))

function _terminal_d(H::Float64, dt_max::Float64)
    dt_0 = min(0.1, 0.25 * dt_max)
    return H >= 1.3 ? dt_max : dt_0 + (dt_max - dt_0) * (1.0 - ((1.3 - H) / 1.3)^2)
end

_ref_d(dbh::Float64, H::Float64, dt_max::Float64) =
    H >= 1.3 ? max(dbh, _terminal_d(H, dt_max)) + 1.3 : _terminal_d(H, dt_max) + H

function _smooth_merge(D::DataFrame, i::Vector{Int})
    isempty(i) && return D
    ip = i .+ 1
    cnt = countmap([i; ip])
    inv_cnt = Dict(k => 1.0 / v for (k, v) in cnt)
    w  = [inv_cnt[k] for k in i]
    wp = [inv_cnt[k] for k in ip]
    merged = DataFrame(
        h = (D.h[i] .* w .+ D.h[ip] .* wp) ./ (w .+ wp),
        d = (D.d[i] .* w .+ D.d[ip] .* wp) ./ (w .+ wp)
    )
    out = vcat(D[Not(unique([i; ip])), :], merged)
    return sort!(out, :h)
end

# 1-Punkt-Profil (C1-stetig, singularitätsfrei von Jungwuchs H <= 1.3 m bis Starkholz)
# Kernfunktion arbeitet direkt mit dem stetigen Referenzdurchmesser dr
function _eval_taper_1pt_dr(dr::Float64, H::Float64, hip_p::Vector{Float64}, b::Float64, c2::Float64, dt_max::Float64)
    dt   = _terminal_d(H, dt_max)
    hw   = clamp(hip_p[1] * (1.0 + H)^hip_p[2] - hip_p[1], 0.01 * H, 0.85 * H)
    c2_l = clamp(c2, 0.08, 0.92)
    b_l  = clamp(b,  0.08, 0.92)

    if H <= 1.3 + 1e-6
        # Unterhalb (und exakt bei) 1.3 m: dr = c0 ist der Durchmesser am Boden (h = 0)
        c0    = max(dt + 1e-4, dr)
        denom = 1.0 + (b_l * hw) / (c2_l * (H - hw))
        a     = (c0 - dt) / (denom * (H - hw)^b_l)
        dw    = a * (H - hw)^b_l + dt
        sw    = -a * b_l * (H - hw)^(b_l - 1.0)
        c1    = sw / (c2_l * hw^(c2_l - 1.0))
    else
        # Oberhalb 1.3 m: klassischer Ankerpunkt in Brusthöhe (h1 = 1.3 m, d1 = DBH >= dt)
        h1 = 1.3
        d1 = max(dt + 1e-4, dr - 1.3)
        if h1 >= hw
            a  = (d1 - dt) / (H - h1)^b_l
            dw = a * (H - hw)^b_l + dt
            sw = -a * b_l * (H - hw)^(b_l - 1.0)
            c1 = sw / (c2_l * hw^(c2_l - 1.0))
            c0 = dw - c1 * hw^c2_l
        else
            omega = (b_l * hw) / (c2_l * (H - hw)) * (1.0 - (h1 / hw)^c2_l)
            dw    = (d1 + dt * omega) / (1.0 + omega)
            a     = (dw - dt) / (H - hw)^b_l
            sw    = -a * b_l * (H - hw)^(b_l - 1.0)
            c1    = sw / (c2_l * hw^(c2_l - 1.0))
            c0    = dw - c1 * hw^c2_l
        end
    end
    return (H=H, hw=hw, c0=c0, dw=dw, dt=dt, a=a, b=b_l, c1=c1, c2=c2_l)
end

# Wrapper für Inventurdaten mit DBH
_eval_taper_1pt(dbh::Float64, H::Float64, hip_p::Vector{Float64}, b::Float64, c2::Float64, dt_max::Float64) =
    _eval_taper_1pt_dr(_ref_d(dbh, H, dt_max), H, hip_p, b, c2, dt_max)

# 2-Punkt-Profil (C1-stetig, ohne doppelte alpha-Dämpfung)
function _eval_taper_2pt(dbh::Float64, d2::Float64, h2::Float64, H::Float64, hip_p::Vector{Float64}, c2::Float64, dt_max::Float64;
                         hw_override::Float64 = NaN)
    dt      = _terminal_d(H, dt_max)
    hw_base = hip_p[1] * (1.0 + H)^hip_p[2] - hip_p[1]
    hw      = clamp(isnan(hw_override) ? hw_base : hw_override, 0.01 * H, 0.85 * H)
    c2_l    = clamp(c2, 0.12, 0.90)
    #c2_max = h2 < 2.5 ? clamp(0.20 + 0.28 * (h2 - 1.3), 0.25, 0.90) : 0.90
    #c2_l   = clamp(c2, 0.12, c2_max)

    if 1.3 < hw && h2 >= hw
        err_b(b_t) = begin
            a_t  = (d2 - dt) / max(1e-6, H - h2)^b_t
            dw_t = a_t * (H - hw)^b_t + dt
            sw_t = -a_t * b_t * (H - hw)^(b_t - 1.0)
            c1_t = sw_t / (c2_l * hw^(c2_l - 1.0))
            c0_t = dw_t - c1_t * hw^c2_l
            return (c0_t + c1_t * 1.3^c2_l) - dbh
        end
        el, eh = err_b(0.05), err_b(1.8)
        b_opt = (sign(el) != sign(eh)) ? find_zero(err_b, (0.05, 1.8), Bisection()) :
                clamp(log(max(1e-6, d2 - dt) / max(1e-6, dbh - dt)) / log((H - h2) / (H - 1.3)), 0.05, 1.2)
        a  = (d2 - dt) / max(1e-6, H - h2)^b_opt
        dw = a * (H - hw)^b_opt + dt
        sw = -a * b_opt * (H - hw)^(b_opt - 1.0)
        c1 = sw / (c2_l * hw^(c2_l - 1.0))
        c0 = dw - c1 * hw^c2_l
        return (H=H, hw=hw, c0=c0, dw=dw, dt=dt, a=a, b=b_opt, c1=c1, c2=c2_l)
    elseif 1.3 >= hw && h2 > 1.3
        num = max(1e-6, d2 - dt) / max(1e-6, dbh - dt)
        den = max(1e-6, H - h2)  / max(1e-6, H - 1.3)
       #b_max = h2 < 2.5 ? 0.95 : 1.5
       #b_opt = clamp(log(num) / log(den), 0.05, b_max)
        b_opt = clamp(log(num) / log(den), 0.05, 1.5)
        a  = (dbh - dt) / max(1e-6, H - 1.3)^b_opt
        dw = a * (H - hw)^b_opt + dt
        sw = -a * b_opt * (H - hw)^(b_opt - 1.0)
        c1 = sw / (c2_l * hw^(c2_l - 1.0))
        c0 = dw - c1 * hw^c2_l
        return (H=H, hw=hw, c0=c0, dw=dw, dt=dt, a=a, b=b_opt, c1=c1, c2=c2_l)
    elseif 1.3 < h2 < hw
        c1 = (d2 - dbh) / (h2^c2_l - 1.3^c2_l)
        c0 = dbh - c1 * 1.3^c2_l
        dw = c0 + c1 * hw^c2_l
        sw = c1 * c2_l * hw^(c2_l - 1.0)
        b_opt = clamp((-sw * (H - hw)) / max(1e-6, dw - dt), 0.08, 1.4)
        a  = (dw - dt) / max(1e-6, H - hw)^b_opt
        return (H=H, hw=hw, c0=c0, dw=dw, dt=dt, a=a, b=b_opt, c1=c1, c2=c2_l)
    else
        return _eval_taper_1pt(dbh, H, hip_p, 0.65, c2_l, dt_max)
    end
end

function _vol_cm(p)
    F_low(h) = p.c0^2 * h + (2.0 * p.c0 * p.c1 * h^(p.c2 + 1.0)) / (p.c2 + 1.0) +
               (p.c1^2 * h^(2.0 * p.c2 + 1.0)) / (2.0 * p.c2 + 1.0)
    F_up(h)  = p.dt^2 * h - (2.0 * p.a * p.dt * (p.H - h)^(p.b + 1.0)) / (p.b + 1.0) -
               (p.a^2 * (p.H - h)^(2.0 * p.b + 1.0)) / (2.0 * p.b + 1.0)
    return (pi / 40000.0) * ((F_low(p.hw) - F_low(0.0)) + (F_up(p.H) - F_up(p.hw)))
end

_d_at_h_cm(p, h) = h <= p.hw ? p.c0 + p.c1 * h^p.c2 : p.a * (p.H - h)^p.b + p.dt

function _balanced_dbh_weights(dbh::Vector{Float64}, mask::BitVector)
    w = zeros(Float64, length(dbh))
    idx = findall(mask)
    isempty(idx) && return w
    bins = round.(dbh[idx] ./ 5.0)
    cnt  = countmap(bins)
    for (k, i) in enumerate(idx)
        w[i] = clamp(15.0 / (Float64(cnt[bins[k]])^0.7), 0.15, 8.0)
    end
    return w ./ mean(w[idx])
end

function _stratified_subsample(active::Vector{Int}, max_n::Int; seed::Int = 42)
    length(active) <= max_n && return active
    rng = MersenneTwister(seed)
    return sort!(sample(rng, active, max_n; replace=false))
end

function _fit_penalized_robust_logit(X::Matrix{Float64}, y::Vector{Float64}, base_w::Vector{Float64};
                                     lambda::Float64 = 0.01, n_iter::Int = 6)
    p = size(X, 2)
    w = copy(base_w)
    y_clip = clamp.(y, 0.08, 0.92)
    z = log.(y_clip ./ (1.0 .- y_clip))
    W_init = Diagonal(w)
    pen_init = Diagonal([0.0; fill(lambda, p - 1)])
    beta = (X' * W_init * X + pen_init) \ (X' * W_init * z)

    for _ in 1:n_iter
        loss(b) = begin
            pred = _plogis.(X * b)
            sse  = sum(w .* (y .- pred).^2)
            pen  = lambda * sum(b[2:end].^2)
            return sse + pen
        end
        res_opt = optimize(loss, beta, LBFGS(), Optim.Options(iterations=400))
        beta = Optim.minimizer(res_opt)

        res = y .- _plogis.(X * beta)
        active = base_w .> 0
        mad_val = median(abs.(res[active] .- median(res[active]))) * 1.4826
        mad_val < 1e-6 && break
        u = res ./ (4.685 * mad_val)
        tukey = ifelse.(abs.(u) .< 1.0, (1.0 .- u.^2).^2, 0.0)
        w = base_w .* tukey
        sum(w .> 0.1) < 15 && break
    end
    return beta
end

function _refine_vol_1pt(X_b::Matrix{Float64}, X_c2::Matrix{Float64},
                         dbh::Vector{Float64}, H::Vector{Float64}, v_ref::Vector{Float64},
                         hip_p::Vector{Float64}, dt_max::Float64,
                         b_init::Vector{Float64}, c2_init::Vector{Float64}, base_w::Vector{Float64};
                         lambda_scale::Float64 = 1.5)
    nb = length(b_init)
    θ0 = vcat(b_init, c2_init)
    θ  = copy(θ0)
    w  = copy(base_w)
    active = findall(base_w .> 0.0)
    isempty(active) && return (b_init, c2_init)

    opt_idx = _stratified_subsample(active, 3000)
    # Adaptives Lambda zur Vermeidung von Overfitting bei kleinen Stichproben (z.B. AcSp, PiNi)
    #lambda = lambda_scale / max(10.0, sum(base_w[opt_idx]))
    n_eff_opt = max(10.0, sum(base_w[opt_idx]))
    lambda = lambda_scale / n_eff_opt
  
    for _ in 1:2
        loss(p) = begin
            bp  = p[1:nb]
            c2p = p[nb+1:end]
            s = 0.0
            @inbounds for i in opt_idx
                wi = w[i]
                wi <= 0.0 && continue
                b_val  = _plogis(dot(@view(X_b[i, :]), bp))
                c2_val = _plogis(dot(@view(X_c2[i, :]), c2p))
                prof   = _eval_taper_1pt(dbh[i], H[i], hip_p, b_val, c2_val, dt_max)
                vp     = _vol_cm(prof)
                err    = vp > 0.0 ? log(vp / v_ref[i]) : 2.0
                s     += wi * err^2
            end
            #pen = lambda * sum((p .- θ0).^2)
            #return s + pen
            #pen_anchor = lambda * sum((p .- θ0).^2)
            #pen_ridge  = 0.02 * (sum(bp[2:end].^2) + sum(c2p[2:end].^2))
            #return s + pen_anchor + pen_ridge
            pen_anchor = lambda * sum((p .- θ0).^2)
            #pen_ridge  = (2.0 / n_eff_opt) * (sum(bp[2:end].^2) + sum(c2p[2:end].^2))
            pen_ridge = (2.0 / n_eff_opt) * (sum(bp[2:end].^2) + sum(c2p[2:end].^2))
            return s + pen_anchor + pen_ridge
        end
        # LBFGS konvergiert im 6D-Raum schneller und genauer als NelderMead
        res_opt = optimize(loss, θ, LBFGS(), Optim.Options(iterations=150, f_reltol=1e-7))
        θ = Optim.minimizer(res_opt)

        bp, c2p = θ[1:nb], θ[nb+1:end]
        errs = [log(max(1e-8, _vol_cm(_eval_taper_1pt(dbh[i], H[i], hip_p, _plogis(dot(@view(X_b[i, :]), bp)), _plogis(dot(@view(X_c2[i, :]), c2p)), dt_max))) / v_ref[i]) for i in active]
        mad_v = median(abs.(errs .- median(errs))) * 1.4826
        mad_v < 1e-6 && break
        for (k, i) in enumerate(active)
            u = errs[k] / (4.685 * mad_v)
            w[i] = base_w[i] * (abs(u) < 1.0 ? (1.0 - u^2)^2 : 0.0)
        end
    end
    return (θ[1:nb], θ[nb+1:end])
end

# Zentriertes Shrinkage-Modell:
# - Für d0.3H: h2/H == 0.30 -> w2 hängt nur von kap0 ab (3 Parameter: gamma0, gamma1, kap0)
# - Für d7:    h2/H == 7/H  -> w2 hängt von kap0 + kap1 * (7/H - 0.30) ab (4 Parameter)
_c2_2pt(x::Float64) = 0.12 + 0.78 * _plogis(x)
_w2_weight(kap0::Float64, kap1::Float64, h2::Float64, H::Float64) =
    0.20 + 0.80 * _plogis(kap0 + kap1 * (h2 / H - 0.30))

function _refine_vol_2pt(X_c2::Matrix{Float64}, d2_1pt::Vector{Float64},
                         dbh::Vector{Float64}, d2::Vector{Float64}, h2::Vector{Float64},
                         H::Vector{Float64}, v_ref::Vector{Float64},
                         hip_p::Vector{Float64}, dt_max::Float64,
                         c2_init::Vector{Float64}, base_w::Vector{Float64};
                         fit_slope::Bool = false,
                         lambda_scale::Float64 = 0.5,
                         noise_sd::Float64 = 0.0,
                         n_mc::Int = 5)
    nc2 = size(X_c2, 2)
    θ0  = fit_slope ? vcat(c2_init, [1.5, 0.0]) : vcat(c2_init, [1.5])
    θ   = copy(θ0)
    w   = copy(base_w)

    active = findall(base_w .> 0.0)
    isempty(active) && return θ0

    opt_idx = _stratified_subsample(active, 3000)
    lambda = lambda_scale / max(10.0, sum(base_w[opt_idx]))

    rng = MersenneTwister(123)
    noise_mat = noise_sd > 0.0 ? randn(rng, length(opt_idx), n_mc) .* noise_sd : zeros(length(opt_idx), 1)
    reps = noise_sd > 0.0 ? n_mc : 1

    for _ in 1:2
        loss(p) = begin
            c2p  = p[1:nc2]
            kap0 = p[nc2 + 1]
            kap1 = fit_slope ? p[nc2 + 2] : 0.0
            s = 0.0
            @inbounds for (idx_pos, i) in enumerate(opt_idx)
                wi = w[i]
                wi <= 0.0 && continue
                c2_val = _c2_2pt(dot(@view(X_c2[i, :]), c2p))
                w2_val = _w2_weight(kap0, kap1, h2[i], H[i])
                s_tree = 0.0
                for m in 1:reps
                    d2_obs = max(dt_max + 0.1, d2[i] + noise_mat[idx_pos, m])
                    d2_eff = w2_val * d2_obs + (1.0 - w2_val) * d2_1pt[i]
                    prof   = _eval_taper_2pt(dbh[i], d2_eff, h2[i], H[i], hip_p, c2_val, dt_max)
                    vp     = _vol_cm(prof)
                    err    = vp > 0.0 ? log(vp / v_ref[i]) : 2.0
                    s_tree += err^2
                end
                s += wi * (s_tree / reps)
            end
           #pen_c2  = lambda * sum((c2p .- θ0[1:nc2]).^2)
           #pen_kap = lambda * (0.05 * (kap0 - 1.5)^2 + (fit_slope ? 0.25 * kap1^2 : 0.0))
           #pen_c2 = lambda * sum((c2p .- θ0[1:nc2]).^2) + 0.005 * c2p[2]^2
            ridge_c2 = max(0.005, 1.5 / max(10.0, sum(base_w[opt_idx])))
            pen_c2   = lambda * sum((c2p .- θ0[1:nc2]).^2) + ridge_c2 * c2p[2]^2
            pen_kap = lambda * (0.05 * (kap0 - 1.5)^2 + (fit_slope ? 0.25 * kap1^2 : 0.0))

            return s + pen_c2 + pen_kap
        end

        res_opt = optimize(loss, θ, LBFGS(), Optim.Options(iterations=200, f_reltol=1e-7))
        θ = Optim.minimizer(res_opt)

        c2p  = θ[1:nc2]
        kap0 = θ[nc2 + 1]
        kap1 = fit_slope ? θ[nc2 + 2] : 0.0
        errs = map(active) do i
            c2_val = _c2_2pt(dot(@view(X_c2[i, :]), c2p))
            w2_val = _w2_weight(kap0, kap1, h2[i], H[i])
            d2_eff = w2_val * d2[i] + (1.0 - w2_val) * d2_1pt[i]
            prof   = _eval_taper_2pt(dbh[i], d2_eff, h2[i], H[i], hip_p, c2_val, dt_max)
            return log(max(1e-8, _vol_cm(prof)) / v_ref[i])
        end
        mad_v = median(abs.(errs .- median(errs))) * 1.4826
        mad_v < 1e-6 && break
        for (k, i) in enumerate(active)
            u = errs[k] / (4.685 * mad_v)
            w[i] = base_w[i] * (abs(u) < 1.0 ? (1.0 - u^2)^2 : 0.0)
        end
    end
    return θ
end

# ==============================================================================
# 2. DATENAUFBEREITUNG, KOEFFIZIENTENSCHÄTZUNG & 5-FOLD CROSS-VALIDATION
# ==============================================================================

function _prepare_species_data(DF::DataFrame, species_id::Int, dt_max::Float64)
    req_cols = [:TreeSpecies, :H_total, :DBH, :L_coarsestem, :L_coarsestemfinal, :L_top]
    df = filter(DF) do r
        all(!ismissing(r[c]) for c in req_cols) &&
        r.TreeSpecies == species_id &&
        r.H_total >= 15 &&
        r.DBH > 0
    end

    df = filter(df) do r
        hd = (r.H_total / 10.0) / (r.DBH / 1000.0)
        25.0 <= hd <= 250.0
    end

    h_grid = [-1.0; 0.0; 0.65; 1.0; 1.3; 3.0:2.0:53.0]
    ht = df[:, [:H_total, :L_coarsestem, :L_coarsestemfinal, :L_top]]
    ht.hc = ht.L_coarsestem .- ht.L_coarsestemfinal ./ 2.0
    ht.ht = ht.L_coarsestem .+ ht.L_top ./ 2.0
    ht = disallowmissing(ht[:, [:hc, :L_coarsestem, :ht, :H_total]]) ./ 10.0

    d = df[:, Cols(:DBH, r"^DM", :D_coarsestemfinal, :D_top)] ./ 10.0
    d.DBH = disallowmissing(d.DBH)
    allowmissing!(d, [:D_coarsestemfinal, :D_top])
    replace!(d.D_coarsestemfinal, 0.0 => missing)
    replace!(d.D_top, 0.0 => missing)
    insertcols!(d, :D_top, :d7 => 7.0)
    d.dw .= dt_max

    d.d0  = Float64.(vec(maximum(coalesce.(Matrix(d[:, 2:end]), 0.0), dims=2)))
    d.du1 = Float64.(vec(maximum(coalesce.(Matrix(d), 0.0), dims=2)))
    select!(d, :du1, :d0, :DM065, :DM1, :)

    @. m_pow(h, p) = p[1] + p[2] * h^p[3]
    @. m_lin(h, p) = p[1] + p[2] * h
    x_mat = Matrix(coalesce.(d[:, [:DM065, :DM1, :DBH, :DM3, :DM5]], NaN))
    y_vec = 5.0 .- [0.65, 1.0, 1.3, 3.0, 5.0]

    d0 = map(eachrow(x_mat)) do r
        if all(.!isnan.(r)) && length(unique(r)) > 2 && issorted(r, rev=true)
            f1 = curve_fit(m_lin, y_vec, r, [r[end], 1.0])
            f2 = curve_fit(m_pow, y_vec, r, [coef(f1); 1.0])
            m_pow([6.0, 5.0, 3.70], coef(f2))
        else
            Union{Missing, Float64}[missing, missing, missing]
        end
    end |> stack

    d0[1, findall(coalesce.(d0[1, :] ./ d0[3, :] .> 3.0, false))] .= missing
    d0[2, findall(coalesce.(d0[2, :] ./ d0[3, :] .> 2.0, false))] .= missing
    d00 = copy(d0)
    D0 = disallowmissing(dropmissing(DataFrame(dbh=d00[3, :], d0=d00[2, :], h=ht.H_total, dD=d00[3, :])))
    if nrow(D0) >= 10
        D0.s = max.(0.001, (D0.d0 .- D0.dbh) ./ 130.0 .- 0.015)
        reg_d0 = glm(@formula(s ~ inv(h) + inv(dD)), D0, Gamma(), LogLink())
        s_d0 = predict(reg_d0, DataFrame(dD=d.DBH, h=ht.H_total))
    else
        s_d0 = fill(0.02, nrow(ht))
    end
    d0[2, :] .= d.DBH .+ (s_d0 .+ 0.015) .* 130.0

    Dm1 = disallowmissing(dropmissing(DataFrame(dbh=d00[3, :], d0=d00[2, :], dm1=d00[1, :], h=ht.H_total)))
    if nrow(Dm1) >= 10
        Dm1.s = max.(0.001, (Dm1.dm1 .- Dm1.dbh) ./ 230.0 .- (Dm1.d0 .- Dm1.dbh) ./ 130.0)
        reg_dm1 = glm(@formula(s ~ inv(h)), Dm1, Gamma(), LogLink())
        s_m1 = predict(reg_dm1, DataFrame(h=ht.H_total))
    else
        s_m1 = fill(0.01, nrow(ht))
    end
    d0[1, :] .= d.DBH .+ ((d0[2, :] .- d.DBH) ./ 130.0 .+ s_m1) .* 200.0

    d0  = round.(d0, digits=1)
    d00 = round.(d00, digits=1)
    d.du1 = d0[1, :]; i1 = .!ismissing.(d00[1, :]); d.du1[i1] .= d00[1, i1]
    d.d0  = d0[2, :]; i2 = .!ismissing.(d00[2, :]); d.d0[i2]  .= d00[2, i2]
    d.d0  = vec(maximum(coalesce.(Matrix(d[:, 2:end]), 0.0), dims=2))
    d.du1 = vec(maximum(coalesce.(Matrix(d), 0.0), dims=2))
    d.d0  = min.(d.d0,  max.(d.DBH .* 2.2, d.DBH .+ 15.0))
    d.du1 = min.(d.du1, max.(d.DBH .* 2.8, d.DBH .+ 25.0))

    x_s = coalesce.(collect(Matrix(d[:, 3:end])'), NaN)
    y_s = vcat(repeat(h_grid[3:end], 1, nrow(ht)), collect(Matrix(ht)'))
    y_s[isnan.(x_s)] .= NaN

    raw_slopes = map(eachcol(x_s), eachcol(y_s)) do xd, yh
        idx = findall(.!isnan.(xd))
        T = combine(groupby(DataFrame(h=yh[idx], d=xd[idx]), :h, sort=true), :d => mean => :d)
        dh = diff(T.h); s = diff(T.d) ./ 50.0 ./ dh
        rhs = (T.h[1:end-1] + dh ./ 2.0) ./ T.h[end]
        ds  = diff(s) ./ diff(rhs .* T.h[end])
        rhd = rhs[1:end-1] + diff(rhs) ./ 2.0
        mdh = min.(dh[1:end-1], dh[2:end])
        [s dh rhs [ds mdh rhd; NaN NaN NaN]]
    end |> x -> reduce(vcat, x)

    min_n = max(10, min(100, nrow(df) ÷ 5))

    t1 = combine(groupby(DataFrame(h=round.(raw_slopes[:, 3] .* 2.5, digits=1) ./ 2.5, s=raw_slopes[:, 1], w=raw_slopes[:, 2]), :h, sort=true),
                 [:s, :w] => ((s, w) -> [[quantile(s, weights(w), [0.025, 0.975]); length(s)]]) => [:l, :u, :n])
    filter!(:n => >(min_n), t1)
    env_s_lo = linear_interpolation(t1.h, t1.l, extrapolation_bc=Line())
    env_s_hi = linear_interpolation(t1.h, t1.u, extrapolation_bc=Line())

    t2 = subset(DataFrame(h=round.(raw_slopes[:, 6] .* 2.5, digits=1) ./ 2.5, s=raw_slopes[:, 4], w=raw_slopes[:, 5]), All() .=> ByRow(!isnan))
    t2 = combine(groupby(t2, :h, sort=true), [:s, :w] => ((s, w) -> [[quantile(s, weights(w), [0.025, 0.975]); length(s)]]) => [:l, :u, :n])
    filter!(:n => >(min_n), t2)
    env_ds_lo = linear_interpolation(t2.h, t2.l, extrapolation_bc=Line())
    env_ds_hi = linear_interpolation(t2.h, t2.u, extrapolation_bc=Line())

    smoothed = map(eachcol(x_s), eachcol(y_s), eachrow(Float64.(Matrix(d[:, 1:2])))) do xd, yh, d_base
        idx = findall(.!isnan.(xd))
        T = combine(groupby(DataFrame(h=yh[idx], d=xd[idx]), :h, sort=true), :d => mean => :d)
        dh = diff(T.h); s = diff(T.d) ./ 50.0 ./ dh; rhs = (T.h[1:end-1] + dh ./ 2.0) ./ T.h[end]
        T = _smooth_merge(T, findall(.!(env_s_lo.(rhs) .<= s .<= env_s_hi.(rhs))))
        dh = diff(T.h); s = diff(T.d) ./ 50.0 ./ dh; rhs = (T.h[1:end-1] + dh ./ 2.0) ./ T.h[end]
        ds = diff(s) ./ diff(rhs .* T.h[end]); rhd = rhs[1:end-1] + diff(rhs) ./ 2.0
        bad = findall(.!(env_ds_lo.(rhd) .<= ds .<= env_ds_hi.(rhd))) .+ 1
        T = _smooth_merge(T, unique([bad .- 1; bad]))
        combine(groupby(vcat(DataFrame(h=[-1.0, 0.0], d=d_base), T), :h, sort=true), :d => mean => :d)
    end

    wp = map(smoothed) do T
        dh = diff(T.h); s = diff(T.d) ./ 50.0 ./ dh; rhs = (T.h[1:end-1] + dh ./ 2.0) ./ T.h[end]
        ds = diff(s) ./ diff(rhs .* T.h[end]); rhd = rhs[1:end-1] + diff(rhs) ./ 2.0
        idx = findfirst(k -> ds[k] > 0 && ds[k+1] < 0, 1:length(ds)-1)
        (!isnothing(idx) && all(ds[1:idx] .> 0)) ? rhd[idx] - ds[idx] * (rhd[idx+1] - rhd[idx]) / (ds[idx+1] - ds[idx]) : missing
    end
    wp[coalesce.(wp .< 0.0, false)] .= missing
    valid_wp = .!ismissing.(wp) .& .!isnan.(wp)
    H_valid = ht.H_total[valid_wp]
    Hip_valid = Float64.(wp[valid_wp]) .* H_valid

    loss_hip(p) = begin
        a_t, b_t = p[1], p[2]
        (a_t <= 0.15 || a_t >= 8.0 || b_t <= 0.15 || b_t >= 0.95) && return 1e15
        (a_t * b_t > 0.85) && return 1e15
        hw_35 = a_t * (1.0 + 35.0)^b_t - a_t
        (hw_35 < 1.2 || hw_35 > 7.0) && return 1e15
        pred = a_t .* (1.0 .+ H_valid).^b_t .- a_t
        return sum((Hip_valid .- pred).^2)
    end
    res_hip = optimize(loss_hip, [1.5, 0.35], NelderMead(), Optim.Options(iterations=1200))
    hip_coef = round.(Optim.minimizer(res_hip), digits=4)

    v_mat = map(smoothed, Float64.(d.DBH)) do T, dbh_meas
        sp_int = interpolate(T.h, T.d, SteffenMonotonicInterpolation())
        H_t = T.h[end]
        v_tot = solve(IntegralProblem((h, p) -> sp_int(h)^2 * pi / 40000.0, (0.0, max(0.0, H_t))), QuadGKJL()).u
        dbh_val = H_t >= 1.3 ? sp_int(1.3) : dbh_meas
        d03_val = sp_int(clamp(0.3 * H_t, T.h[1], H_t))
        d7_val  = H_t >= 10.0 ? sp_int(7.0) : NaN
        [H_t, v_tot, sp_int(0.0), dbh_val, d03_val, d7_val]
    end |> stack

    # Plausibilitätsfilter gegen extreme Ausreißer (unechte Formzahl > 1.1)
    f_unecht    = v_mat[2, :] ./ ((pi / 40000.0) .* (v_mat[4, :].^2) .* v_mat[1, :])
    valid_trees = f_unecht .<= 1.1
    v_mat       = v_mat[:, valid_trees]
  
    tree_params_1pt = map(1:size(v_mat, 2)) do k
        H_t, v_tot, d0_m, dbh_m, _, _ = v_mat[:, k]
        function loss_1pt(p)
            (p[1] <= 0.08 || p[1] >= 0.92 || p[2] <= 0.08 || p[2] >= 0.92) && return 1e15
            prof = _eval_taper_1pt(dbh_m, H_t, hip_coef, p[1], p[2], dt_max)
            (prof.c0 <= prof.dw || prof.c1 >= 0.0) && return 1e15
            vp = _vol_cm(prof)
            vp <= 0.0 && return 1e15
            return (log(vp) - log(v_tot))^2 * 1e6 + (prof.c0 - d0_m)^2
        end
        res = optimize(loss_1pt, [0.55, 0.45], NelderMead(), Optim.Options(iterations=700))
        b_opt, c2_opt = clamp.(Optim.minimizer(res), 0.08, 0.92)
        vp = _vol_cm(_eval_taper_1pt(dbh_m, H_t, hip_coef, b_opt, c2_opt, dt_max))
        [b_opt, c2_opt, v_tot / vp]
    end |> stack

    tree_params_d03 = map(1:size(v_mat, 2)) do k
        H_t, v_tot, d0_m, dbh_m, d03_m, _ = v_mat[:, k]
        function loss_d03(c2_t)
            prof = _eval_taper_2pt(dbh_m, d03_m, 0.3 * H_t, H_t, hip_coef, c2_t, dt_max)
            (prof.c0 <= prof.dw || prof.c1 >= 0.0) && return 1e15
            vp = _vol_cm(prof)
            vp <= 0.0 && return 1e15
            return (log(vp) - log(v_tot))^2 * 1e6 + (prof.c0 - d0_m)^2
        end
        res = optimize(loss_d03, 0.12, 0.90, Brent())
        c2_opt = clamp(Optim.minimizer(res), 0.12, 0.90)
        vp = _vol_cm(_eval_taper_2pt(dbh_m, d03_m, 0.3 * H_t, H_t, hip_coef, c2_opt, dt_max))
        [c2_opt, v_tot / vp]
    end |> stack

    tree_params_d7 = map(1:size(v_mat, 2)) do k
        H_t, v_tot, d0_m, dbh_m, _, d7_m = v_mat[:, k]
        (isnan(d7_m) || H_t < 10.0 || d7_m <= dt_max) && return [NaN, NaN]
        function loss_d7(c2_t)
            prof = _eval_taper_2pt(dbh_m, d7_m, 7.0, H_t, hip_coef, c2_t, dt_max)
            (prof.c0 <= prof.dw || prof.c1 >= 0.0) && return 1e15
            vp = _vol_cm(prof)
            vp <= 0.0 && return 1e15
            return (log(vp) - log(v_tot))^2 * 1e6 + (prof.c0 - d0_m)^2
        end
        res = optimize(loss_d7, 0.12, 0.90, Brent())
        c2_opt = clamp(Optim.minimizer(res), 0.12, 0.90)
        vp = _vol_cm(_eval_taper_2pt(dbh_m, d7_m, 7.0, H_t, hip_coef, c2_opt, dt_max))
        [c2_opt, v_tot / vp]
    end |> stack

    D_fit = DataFrame(
        h      = v_mat[1, :],
        dbh    = v_mat[4, :],
        dRef   = _ref_d.(v_mat[4, :], v_mat[1, :], dt_max),
        v      = v_mat[2, :],
        d03    = v_mat[5, :],
        q03    = v_mat[5, :] ./ max.(1.0, v_mat[4, :]),
        d7     = v_mat[6, :],
        q7     = v_mat[6, :] ./ max.(1.0, v_mat[4, :]),
        b1     = tree_params_1pt[1, :],
        c2_1   = tree_params_1pt[2, :],
        r1     = tree_params_1pt[3, :],
        c2_d03 = tree_params_d03[1, :],
        r_d03  = tree_params_d03[2, :],
        c2_d7  = tree_params_d7[1, :],
        r_d7   = tree_params_d7[2, :]
    )
    return D_fit, hip_coef
end

function _calibrate_subset(D_fit::DataFrame, hip_coef::Vector{Float64}, dt_max::Float64;
                            simex_noise::Bool = false)
    valid_q03 = 0.45 .<= D_fit.q03 .<= 1.15
    bal_w03   = _balanced_dbh_weights(D_fit.dbh, valid_q03)

    w1       = bal_w03 .* Float64.(0.96 .<= D_fit.r1 .<= 1.04)
    wd03     = bal_w03 .* Float64.(0.94 .<= D_fit.r_d03 .<= 1.06)
    n_eff1   = max(10.0, sum(w1 .> 0))
    n_effd03 = max(10.0, sum(wd03 .> 0))

    lnH = log1p.(D_fit.h)
    lnD = log1p.(D_fit.dRef)

    X_b     = hcat(ones(nrow(D_fit)), 1.0 ./ max.(1.3, D_fit.h), lnD)
    X_c21   = hcat(ones(nrow(D_fit)), lnH, lnD)
    X_c2d03 = hcat(ones(nrow(D_fit)), lnH)

    #b1_init        = _fit_penalized_robust_logit(X_b, D_fit.b1, w1; lambda = 3.0 / n_eff1)
    #c21_init       = _fit_penalized_robust_logit(X_c21, D_fit.c2_1, w1; lambda = 3.0 / n_eff1)
    #b1_init  = _fit_penalized_robust_logit(X_b, D_fit.b1, w1; lambda = 0.05)
    #c21_init = _fit_penalized_robust_logit(X_c21, D_fit.c2_1, w1; lambda = 0.05)
   #b1_init  = _fit_penalized_robust_logit(X_b, D_fit.b1, w1; lambda = 15.0 / n_eff1)
   #c21_init = _fit_penalized_robust_logit(X_c21, D_fit.c2_1, w1; lambda = 15.0 / n_eff1)
    lam_1pt  = n_eff1 < 100.0 ? (150.0 / n_eff1) : (15.0 / n_eff1)
    b1_init  = _fit_penalized_robust_logit(X_b, D_fit.b1, w1; lambda = lam_1pt)
    c21_init = _fit_penalized_robust_logit(X_c21, D_fit.c2_1, w1; lambda = lam_1pt)

    y_c2d03_scaled = clamp.((D_fit.c2_d03 .- 0.12) ./ 0.78, 0.02, 0.98)
    #c2d03_init     = _fit_penalized_robust_logit(X_c2d03, y_c2d03_scaled, wd03; lambda = 5.0 / n_effd03)
    #c2d03_init = _fit_penalized_robust_logit(X_c2d03, y_c2d03_scaled, wd03; lambda = 0.01)
    c2d03_init = _fit_penalized_robust_logit(X_c2d03, y_c2d03_scaled, wd03; lambda = 25.0 / n_effd03)
  
    b1_ref, c21_ref = _refine_vol_1pt(X_b, X_c21, D_fit.dbh, D_fit.h, D_fit.v, hip_coef, dt_max,
                                      b1_init, c21_init, bal_w03; lambda_scale = 1.5)

    b1_all  = _plogis.(X_b * b1_ref)
    c21_all = _plogis.(X_c21 * c21_ref)
    d_1pt_all = map(1:nrow(D_fit)) do i
        prof = _eval_taper_1pt(D_fit.dbh[i], D_fit.h[i], hip_coef, b1_all[i], c21_all[i], dt_max)
        (_d_at_h_cm(prof, 0.3 * D_fit.h[i]),
         D_fit.h[i] >= 10.0 ? _d_at_h_cm(prof, 7.0) : NaN)
    end
    d03_1pt = first.(d_1pt_all)
    d7_1pt  = last.(d_1pt_all)

    # d0.3H: nur 3 Parameter [gamma0, gamma1, kap0] (fit_slope = false)
    res_d03 = _refine_vol_2pt(X_c2d03, d03_1pt, D_fit.dbh, D_fit.d03, 0.3 .* D_fit.h, D_fit.h, D_fit.v,
                              hip_coef, dt_max, c2d03_init, bal_w03;
                              fit_slope = false, lambda_scale = 0.5,
                              noise_sd = simex_noise ? 1.0 : 0.0)

    # d7 (H >= 10.0 m): 4 Parameter [delta0, delta1, kap0, kap1] (fit_slope = true)
    valid_q7 = (D_fit.h .>= 10.0) .& .!isnan.(D_fit.q7) .& .!isnan.(D_fit.c2_d7) .& (0.35 .<= D_fit.q7 .<= 1.15)
    D_d7     = D_fit[valid_q7, :]

    res_d7 = if nrow(D_d7) >= 8
        d7_1pt_sub = d7_1pt[valid_q7]
        bal_wd7    = _balanced_dbh_weights(D_d7.dbh, trues(nrow(D_d7)))
        wd7_init   = bal_wd7 .* Float64.(0.94 .<= D_d7.r_d7 .<= 1.06)
        n_effd7    = max(10.0, sum(wd7_init .> 0))

        lnH7          = log1p.(D_d7.h)
        X_c2d7        = hcat(ones(nrow(D_d7)), lnH7)
        y_c2d7_scaled = clamp.((D_d7.c2_d7 .- 0.12) ./ 0.78, 0.02, 0.98)
        c2d7_init     = _fit_penalized_robust_logit(X_c2d7, y_c2d7_scaled, wd7_init; lambda = 25.0 / n_effd7)

        _refine_vol_2pt(X_c2d7, d7_1pt_sub, D_d7.dbh, D_d7.d7, fill(7.0, nrow(D_d7)), D_d7.h, D_d7.v,
                        hip_coef, dt_max, c2d7_init, bal_wd7;
                        fit_slope = true, lambda_scale = 0.5,
                        noise_sd = simex_noise ? 0.4 : 0.0)
    else
        # Fallback bei zu wenig Bäumen >= 10 m (z. B. Pinus mugo)
        vcat(res_d03[1:2], [1.5, 0.0])
    end

    return (
        b1_coef    = b1_ref,
        c21_coef   = c21_ref,
        c2d03_coef = res_d03[1:2],
        kap0_d03   = res_d03[3],
        c2d7_coef  = res_d7[1:2],
        kap0_d7    = res_d7[3],
        kap1_d7    = res_d7[4]
    )
end

function _predict_subset(D_sub::DataFrame, hip_coef::Vector{Float64}, dt_max::Float64, pars)
    valid_q03 = 0.45 .<= D_sub.q03 .<= 1.15
    D_eval = D_sub[valid_q03, :]
    lnH_ev = log1p.(D_eval.h)
    lnD_ev = log1p.(D_eval.dRef)

    X_b_ev     = hcat(ones(nrow(D_eval)), 1.0 ./ max.(1.3, D_eval.h), lnD_ev)
    X_c21_ev   = hcat(ones(nrow(D_eval)), lnH_ev, lnD_ev)
    X_c2d03_ev = hcat(ones(nrow(D_eval)), lnH_ev)

    b1_est    = _plogis.(X_b_ev * pars.b1_coef)
    c21_est   = _plogis.(X_c21_ev * pars.c21_coef)
    c2d03_est = _c2_2pt.(X_c2d03_ev * pars.c2d03_coef)

    est_1pt = Tuple{Float64, Float64}[
        let prof = _eval_taper_1pt(D_eval.dbh[i], D_eval.h[i], hip_coef, b1_est[i], c21_est[i], dt_max)
            (_vol_cm(prof), _d_at_h_cm(prof, 0.3 * D_eval.h[i]))
        end for i in 1:nrow(D_eval)
    ]
    v1_est  = Float64[x[1] for x in est_1pt]
    d03_1pt = Float64[x[2] for x in est_1pt]

    est_d03 = Float64[
        let w2_i   = _w2_weight(pars.kap0_d03, 0.0, 0.3 * D_eval.h[i], D_eval.h[i]),
            d03_ef = w2_i * D_eval.d03[i] + (1.0 - w2_i) * d03_1pt[i],
            prof   = _eval_taper_2pt(D_eval.dbh[i], d03_ef, 0.3 * D_eval.h[i], D_eval.h[i], hip_coef, c2d03_est[i], dt_max)
            _vol_cm(prof)
        end for i in 1:nrow(D_eval)
    ]

    # Identisches Subset wie d7 (inkl. gültigem q03 für fairen 3-Wege-Vergleich)
    valid_q7 = valid_q03 .& (D_sub.h .>= 10.0) .& .!isnan.(D_sub.q7) .& .!isnan.(D_sub.c2_d7) .& (0.35 .<= D_sub.q7 .<= 1.15)
    D_d7 = D_sub[valid_q7, :]
    lnH7_ev   = log1p.(D_d7.h)
    lnD7_ev   = log1p.(D_d7.dRef)
    X_b7_ev   = hcat(ones(nrow(D_d7)), 1.0 ./ max.(1.3, D_d7.h), lnD7_ev)
    X_c217_ev = hcat(ones(nrow(D_d7)), lnH7_ev, lnD7_ev)
    X_c2d7_ev = hcat(ones(nrow(D_d7)), lnH7_ev)

    b1_7_est    = _plogis.(X_b7_ev * pars.b1_coef)
    c21_7_est   = _plogis.(X_c217_ev * pars.c21_coef)
    c2d03_7_est = _c2_2pt.(X_c2d7_ev * pars.c2d03_coef)
    c2d7_est    = _c2_2pt.(X_c2d7_ev * pars.c2d7_coef)

    # 3-Wege-Vergleich auf identischem D_d7-Subset: (v_1pt, v_d03, v_d7)
    est_d7_triplet = Tuple{Float64, Float64, Float64}[
        let prof1    = _eval_taper_1pt(D_d7.dbh[i], D_d7.h[i], hip_coef, b1_7_est[i], c21_7_est[i], dt_max),
            v1_7     = _vol_cm(prof1),
            # d0.3H auf D_d7
            d03_1p   = _d_at_h_cm(prof1, 0.3 * D_d7.h[i]),
            w2_03    = _w2_weight(pars.kap0_d03, 0.0, 0.3 * D_d7.h[i], D_d7.h[i]),
            d03_ef   = w2_03 * D_d7.d03[i] + (1.0 - w2_03) * d03_1p,
            prof_03  = _eval_taper_2pt(D_d7.dbh[i], d03_ef, 0.3 * D_d7.h[i], D_d7.h[i], hip_coef, c2d03_7_est[i], dt_max),
            # d7 auf D_d7
            d7_1p    = _d_at_h_cm(prof1, 7.0),
            w2_7     = _w2_weight(pars.kap0_d7, pars.kap1_d7, 7.0, D_d7.h[i]),
            d7_ef    = w2_7 * D_d7.d7[i] + (1.0 - w2_7) * d7_1p,
            prof_7   = _eval_taper_2pt(D_d7.dbh[i], d7_ef, 7.0, D_d7.h[i], hip_coef, c2d7_est[i], dt_max)
            (v1_7, _vol_cm(prof_03), _vol_cm(prof_7))
        end for i in 1:nrow(D_d7)
    ]

    v1_7_est  = Float64[x[1] for x in est_d7_triplet]
    vd03_7_est = Float64[x[2] for x in est_d7_triplet]
    vd7_est   = Float64[x[3] for x in est_d7_triplet]

    return D_eval, v1_est, d03_1pt, est_d03, D_d7, v1_7_est, vd03_7_est, vd7_est
end

function fit_taper_species(DF::DataFrame, species_id::Int;
                            species_code::String,
                            species_name::String,
                            dt_max::Float64 = 0.8,
                            k_folds::Int = 5,
                            simex_noise::Bool = false)

    println("=== Fitting $species_code ($species_name, ID=$species_id, dt_max=$dt_max cm) ===")

    D_fit, hip_coef = _prepare_species_data(DF, species_id, dt_max)

    # 5-Fold Cross-Validation (Out-of-Sample Güte)
    rng = MersenneTwister(42)
    perm = randperm(rng, nrow(D_fit))
    folds = [perm[i:k_folds:end] for i in 1:k_folds]

    cv_r_1pt    = Float64[]
    cv_r_d03    = Float64[]
    cv_r_1pt_d7 = Float64[]
    cv_r_d03_d7 = Float64[]
    cv_r_d7     = Float64[]

    for f in 1:k_folds
        test_idx  = folds[f]
        train_idx = setdiff(1:nrow(D_fit), test_idx)
        pars_cv   = _calibrate_subset(D_fit[train_idx, :], hip_coef, dt_max; simex_noise=simex_noise)
        D_ev_cv, v1_cv, _, vd03_cv, D_d7_cv, v1_7_cv, vd03_7_cv, vd7_cv = _predict_subset(D_fit[test_idx, :], hip_coef, dt_max, pars_cv)
        append!(cv_r_1pt,    D_ev_cv.v ./ v1_cv)
        append!(cv_r_d03,    D_ev_cv.v ./ vd03_cv)
        append!(cv_r_1pt_d7, D_d7_cv.v ./ v1_7_cv)
        append!(cv_r_d03_d7, D_d7_cv.v ./ vd03_7_cv)
        append!(cv_r_d7,     D_d7_cv.v ./ vd7_cv)
    end

    pars = _calibrate_subset(D_fit, hip_coef, dt_max; simex_noise=simex_noise)

    b1_coef    = round.(pars.b1_coef, digits=4)
    c21_coef   = round.(pars.c21_coef, digits=4)
    c2d03_coef = round.(pars.c2d03_coef, digits=4)
    kap0_d03   = round(pars.kap0_d03, digits=4)
    c2d7_coef  = round.(pars.c2d7_coef, digits=4)
    kap0_d7    = round(pars.kap0_d7, digits=4)
    kap1_d7    = round(pars.kap1_d7, digits=4)

    pars_rounded = (
        b1_coef = b1_coef, c21_coef = c21_coef,
        c2d03_coef = c2d03_coef, kap0_d03 = kap0_d03,
        c2d7_coef = c2d7_coef, kap0_d7 = kap0_d7, kap1_d7 = kap1_d7
    )

    D_eval, v1_est, d03_1pt_est, vd03_est, D_d7, v1_7_est, vd03_7_est, vd7_est = _predict_subset(D_fit, hip_coef, dt_max, pars_rounded)

    rob_std(x) = begin
        isempty(x) && return NaN
        ql, qh = quantile(x, [0.005, 0.995])
        round(std(x[ql .<= x .<= qh]), digits=4)
    end

    eval_df = vcat(
        DataFrame(code=species_code, mode="1-point (DBH, H)", dbh=D_eval.dbh, h=D_eval.h, q=D_eval.q03, v_ref=D_eval.v,
                  rel_err = 100.0 .* (v1_est .- D_eval.v) ./ D_eval.v),
        DataFrame(code=species_code, mode="2-point (d0.3H)", dbh=D_eval.dbh, h=D_eval.h, q=D_eval.q03, v_ref=D_eval.v,
                  rel_err = 100.0 .* (vd03_est .- D_eval.v) ./ D_eval.v),
        DataFrame(code=species_code, mode="2-point (d7)", dbh=D_d7.dbh, h=D_d7.h, q=D_d7.q7, v_ref=D_d7.v,
                  rel_err = 100.0 .* (vd7_est .- D_d7.v) ./ D_d7.v)
    )

    row_summary = (
        code             = species_code,
        species          = species_name,
        n                = nrow(D_eval),
        n_d7             = nrow(D_d7),
        dt_max           = dt_max,
        dbh_min          = round(minimum(D_eval.dbh), digits=1),
        dbh_max          = round(maximum(D_eval.dbh), digits=1),
        h_min            = round(minimum(D_eval.h), digits=1),
        h_max            = round(maximum(D_eval.h), digits=1),
        v_min            = round(minimum(D_eval.v), digits=4),
        v_max            = round(maximum(D_eval.v), digits=3),
        hip_a            = hip_coef[1],
        hip_b            = hip_coef[2],
        b_0              = b1_coef[1],
        b_1              = b1_coef[2],
        b_2              = b1_coef[3],
        c2_1pt_0         = c21_coef[1],
        c2_1pt_1         = c21_coef[2],
        c2_1pt_2         = c21_coef[3],
        c2_d03_0         = c2d03_coef[1],
        c2_d03_1         = c2d03_coef[2],
        kap0_d03         = kap0_d03,
        c2_d7_0          = c2d7_coef[1],
        c2_d7_1          = c2d7_coef[2],
        kap0_d7          = kap0_d7,
        kap1_d7          = kap1_d7,
        sigma_v_1pt       = rob_std(D_eval.v ./ v1_est),
        sigma_v_1pt_cv    = rob_std(cv_r_1pt),
        sigma_d03_1pt     = rob_std(D_eval.d03 ./ d03_1pt_est),
        sigma_v_d03       = rob_std(D_eval.v ./ vd03_est),
        sigma_v_d03_cv    = rob_std(cv_r_d03),
        sigma_v_1pt_d7    = rob_std(D_d7.v ./ v1_7_est),
        sigma_v_1pt_d7_cv = rob_std(cv_r_1pt_d7),
        sigma_v_d03_d7    = rob_std(D_d7.v ./ vd03_7_est),
        sigma_v_d03_d7_cv = rob_std(cv_r_d03_d7),
        sigma_v_d7        = rob_std(D_d7.v ./ vd7_est),
        sigma_v_d7_cv     = rob_std(cv_r_d7)
    )
    return row_summary, eval_df
end

# ==============================================================================
# 3. AUSFÜHRUNG FÜR ALLE 13 BAUMARTEN & CSV-SPEICHERUNG
# ==============================================================================

DF = open("stembranchchwood_2024-04-25.txt.bz2", "r") do io
    stream = Bzip2DecompressorStream(io)
    CSV.read(stream, DataFrame; missingstring="NA")
end

# Alle Durchmesser- und Längenspalten sicher auf Union{Missing, Float64} bringen
num_cols = names(DF, Cols(:DBH, r"^DM", :D_coarsestemfinal, :D_top, :H_total, :L_coarsestem, :L_coarsestemfinal, :L_top))
for c in num_cols
    DF[!, c] = Union{Missing, Float64}[ismissing(v) ? missing : Float64(v) for v in DF[!, c]]
end

species_list = [
    # --- Conifers (12 species, sorted by sample size n) ---
    (21, "PiAb", "Picea abies", 0.80),
    (22, "AbAl", "Abies alba", 0.80),
    (23, "PiSy", "Pinus sylvestris", 0.80),
    (24, "LaDe", "Larix decidua", 0.70),
    (25, "PiSt", "Pinus strobus", 0.80),
    (26, "PsMe", "Pseudotsuga menziesii", 0.80),
    (27, "PiCe", "Pinus cembra", 0.80),
    (30, "PiNi", "Pinus nigra", 0.80),
    (34, "ThPl", "Thuja plicata", 0.80),
    (28, "PiMu", "Pinus mugo", 0.80),
    (31, "AbGr", "Abies grandis", 0.80),
    (32, "ChSp", "Chamaecyparis", 0.80),
    # --- Broadleaves (8 species, sorted by sample size n) ---
    (41, "FaSy", "Fagus sylvatica", 0.35),
    (42, "QuSp", "Quercus petraea, Q. robur, Q. rubra", 0.50),
    (48, "JuRe", "Juglans regia", 0.45),
    (45, "PoTr", "Populus tremula", 0.35),
    (43, "FrSp", "Fraxinus americana, F. excelsior", 0.50),
    (47, "BePe", "Betula pendula", 0.35),
    (44, "AcSp", "Acer campestre, A. platanoides, A. pseudoplatanus", 0.40),
    (46, "CaSa", "Castanea sativa", 0.45),
]

# simex_noise = false -> Kalibrierung auf exakten Probestamm-Daten
# simex_noise = true  -> SIMEX-Kalibrierung unter realem Feld-Messrauschen
#results = DataFrame()
#all_residuals = DataFrame()
#for (id, code, name, dt_max) in species_list
#    try
#        row, ev_df = fit_taper_species(DF, id; species_code=code, species_name=name,
#                                       dt_max=dt_max, k_folds=5, simex_noise=false)
#        push!(results, row)
#        append!(all_residuals, ev_df)
#    catch e
#        @warn "Konnte $code ($name, ID=$id) nicht fitten" exception=e
#    end
#end

#println("Starte parallele Berechnung auf $(nthreads()) Threads...")

# Vorallozierte Container (thread-safe über Index i)
#species_outputs = Vector{Union{Nothing, Tuple{NamedTuple, DataFrame}}}(nothing, length(species_list))

#@threads for i in eachindex(species_list)
#    id, code, name, dt_max = species_list[i]
#    try
#        species_outputs[i] = fit_taper_species(DF, id; species_code=code, species_name=name,
#                                               dt_max=dt_max, k_folds=5, simex_noise=false)
#    catch e
#        @warn "Konnte $code ($name, ID=$id) nicht fitten" exception=e
#    end
#end

println("Starte parallele Berechnung auf $(nthreads()) Threads (große Arten zuerst)...")

# 1. Indizes absteigend nach Anzahl der Beobachtungen in DF sortieren
sorted_indices = sortperm(species_list, by = x -> count(r -> !ismissing(r.TreeSpecies) && r.TreeSpecies == x[1], eachrow(DF)), rev = true)

# 2. Tasks in dieser optimierten Reihenfolge spawnen, aber am Originalindex speichern
species_outputs = Vector{Union{Nothing, Tuple{NamedTuple, DataFrame}}}(nothing, length(species_list))

@sync for idx in sorted_indices
    Threads.@spawn begin
        id, code, name, dt_max = species_list[idx]
        try
            species_outputs[idx] = fit_taper_species(DF, id; species_code=code, species_name=name,
                                                     dt_max=dt_max, k_folds=5, simex_noise=false)
        catch e
            @warn "Konnte $code ($name, ID=$id) nicht fitten" exception=e
        end
    end
end

# Ergebnisse in der exakten Originalreihenfolge einsammeln
valid_outputs = filter(!isnothing, species_outputs)
results       = DataFrame(first.(valid_outputs))
all_residuals = reduce(vcat, last.(valid_outputs))

CSV.write("taper_coefficients.csv", results)

println("\n=== Vergleich In-Sample vs. 5-Fold Cross-Validation (rel. Std.-Abw.) ===")
show(results[:, [:code, :n, :kap0_d03, :kap0_d7, :kap1_d7,
                 :sigma_v_1pt, :sigma_v_1pt_cv,
                 :sigma_v_d03, :sigma_v_d03_cv,
                 :sigma_v_d7, :sigma_v_d7_cv]], allrows=true)
println("\n")

# ==============================================================================
# 4. RESIDUENPLOTS ÜBER DBH, H, FORMQUOTIENT q UND VOLUMEN (LOG-SKALA)
# ==============================================================================

function binned_quantiles(x::Vector{Float64}, y::Vector{Float64}; bin_width::Float64 = 5.0, min_count::Int = 15)
    bins = round.(x ./ bin_width) .* bin_width
    df = DataFrame(bin = bins, y = y)
    agg = combine(groupby(df, :bin, sort = true)) do g
        nrow(g) < min_count && return (n = 0, q05 = NaN, q25 = NaN, q50 = NaN, q75 = NaN, q95 = NaN)
        qs = quantile(g.y, (0.05, 0.25, 0.50, 0.75, 0.95))
        (n = nrow(g), q05 = qs[1], q25 = qs[2], q50 = qs[3], q75 = qs[4], q95 = qs[5])
    end
    return filter(r -> r.n >= min_count, agg)
end

function quantile_bins_5_95(x::Vector{Float64}, y::Vector{Float64}; n_bins::Int = 14, min_per_bin::Int = 30)
    n = length(x)
    k = min(n_bins, div(n, min_per_bin))
    ord = sortperm(x)
    xs, ys = x[ord], y[ord]
    edges = round.(Int, range(1, n + 1, length = k + 1))

    out = DataFrame(bin=Float64[], q05=Float64[], q50=Float64[], q95=Float64[])
    for j in 1:k
        i1, i2 = edges[j], edges[j+1] - 1
        i2 < i1 && continue
        qs = quantile(ys[i1:i2], (0.05, 0.50, 0.95))
        push!(out, (median(xs[i1:i2]), qs[1], qs[2], qs[3]))
    end
    return out
end

modes_order = ("1-point (DBH, H)", "2-point (d0.3H)", "2-point (d7)")
mode_colors = (:navy, :teal, :crimson)

function get_true_form_quotient(DF::DataFrame, species_id::Int, dt_max::Float64)
    req_cols = [:TreeSpecies, :H_total, :DBH, :L_coarsestem, :L_coarsestemfinal, :L_top]
    df = filter(r -> all(!ismissing(r[c]) for c in req_cols) && r.TreeSpecies == species_id && r.H_total >= 15 && r.DBH > 0, DF)
    df = filter(r -> 25.0 <= (r.H_total / 10.0) / (r.DBH / 1000.0) <= 250.0, df)

    h_grid = [0.65; 1.0; 1.3; 3.0:2.0:53.0]
    ht = DataFrame(
        hc = (df.L_coarsestem .- df.L_coarsestemfinal ./ 2.0) ./ 10.0,
        Lc = df.L_coarsestem ./ 10.0,
        ht = (df.L_coarsestem .+ df.L_top ./ 2.0) ./ 10.0,
        H  = df.H_total ./ 10.0
    )
    d = df[:, Cols(:DBH, r"^DM", :D_coarsestemfinal, :D_top)] ./ 10.0
    allowmissing!(d, [:D_coarsestemfinal, :D_top])
    replace!(d.D_coarsestemfinal, 0.0 => missing)
    replace!(d.D_top, 0.0 => missing)
    insertcols!(d, :D_top, :d7 => 7.0)
    d.dw .= dt_max

    x_s = coalesce.(collect(Matrix(d)'), NaN)
    y_s = vcat(repeat(h_grid, 1, nrow(ht)), collect(Matrix(ht)'))
    y_s[isnan.(x_s)] .= NaN

    out = map(eachcol(x_s), eachcol(y_s), ht.H, Float64.(df.DBH ./ 10.0)) do xd, yh, H_t, dbh_m
        idx = findall(.!isnan.(xd))
        T = combine(groupby(DataFrame(h = [0.0; yh[idx]], d = [max(xd[idx[1]] * 1.05, dbh_m * 1.15); xd[idx]]), :h, sort=true), :d => mean => :d)
        sp_int = interpolate(T.h, T.d, SteffenMonotonicInterpolation())
        dbh_v = H_t >= 1.3 ? sp_int(1.3) : dbh_m
        d01_v = sp_int(clamp(0.1 * H_t, 0.0, H_t))
        d06_v = sp_int(clamp(0.6 * H_t, 0.0, H_t))
        (dbh = dbh_v, h = H_t, q_true = d06_v / max(0.1, d01_v))
    end
    return DataFrame(out)
end

q_piab_df = get_true_form_quotient(DF, 21, 0.8)
res_piab  = filter(r -> r.code == "PiAb" && 2.0 <= r.dbh <= 75.0 && 2.0 <= r.h <= 40.0 && 0.03 <= r.v_ref <= 10.0, all_residuals)
res_piab  = leftjoin(res_piab, unique(q_piab_df, [:dbh, :h]), on = [:dbh, :h])
filter!(r -> !ismissing(r.q_true) && 0.25 <= r.q_true <= 0.75, res_piab)
res_piab.logV = log10.(res_piab.v_ref)

axis_specs = (
    (:dbh,    "DBH [cm]",                     4.0,  (5.0, 45.0),        :auto),
    (:h,      "H [m]",                        2.0,  (7.0, 37.0),        :auto),
    (:q_true, "Form quotient d₀.₆H/d₀.₁H [-]", 0.03, (0.55, 0.75),       :auto),
    (:logV,   "V [m³]",                       0.2, (log10(0.03), log10(4.)), (log10.([0.05, 0.1, 0.2, 0.5, 1.0, 2.0]), ["0.05", "0.1", "0.2", "0.5", "1", "2"]))
)

p_grid_piab = Vector{Plots.Plot}()
for (r_idx, (m_name, col)) in enumerate(zip(modes_order, mode_colors))
    sub = filter(r -> r.mode == m_name, res_piab)
    show_x = (r_idx == 3)
    for (c_idx, (sym, xl, bw, xlims, xticks_spec)) in enumerate(axis_specs)
        show_y = (c_idx == 1)
        xv = Float64.(sub[!, sym])
        p = scatter(
            xv, sub.rel_err,
            mc = col, ma = 0.12, ms = 1.6, msw = 0, label = "",
            title = r_idx == 1 ? xl : "",
            titlefont = font(9, "sans-serif"),
            xlabel = show_x ? xl : "",
            ylabel = show_y ? "$(m_name)\nRel. error [%]" : "",
            xlim = xlims, ylim = (-20, 20),
            xticks = xticks_spec,
            grid = true, gridalpha = 0.25
        )
        hline!(p, [0.0], color = :black, lw = 0.9, label = "")
        qdf = (sym == :logV) ? quantile_bins_5_95(xv, sub.rel_err; n_bins = 14) :
                       binned_quantiles(xv, sub.rel_err; bin_width = bw, min_count = 20)
        plot!(p, qdf.bin, qdf.q50, color = :black, lw = 1.8, label = "")
        plot!(p, qdf.bin, qdf.q05, color = :black, ls = :dash, lw = 1.0, label = "")
        plot!(p, qdf.bin, qdf.q95, color = :black, ls = :dash, lw = 1.0, label = "")
        push!(p_grid_piab, p)
    end
end

#plt_piab_4d = plot(p_grid_piab..., layout = (3, 4), size = (1450, 950), dpi = 150, margin = 1mm, top_margin = 1mm)
plt_piab_4d = plot(p_grid_piab..., layout = (3, 4), size = (1450, 950), left_margin = 5mm)
savefig(plt_piab_4d, "residuals_piab_4axes.png")

img = PNGFiles.load("residuals_piab_4axes.png")
jpeg_encode("residuals_piab_4axes.jpg", img; quality = 35)

# Saubere Quantil-Bin-Funktion (funktioniert für DBH, H und log10(V) gleichermaßen)
function quantile_bins_xy(x::Vector{Float64}, y::Vector{Float64}; n_bins::Int = 10, min_per_bin::Int = 8)
    n = length(x)
    n < min_per_bin * 2 && return DataFrame(x_med=Float64[], q25=Float64[], q50=Float64[], q75=Float64[])
    k = min(n_bins, div(n, min_per_bin))
    ord = sortperm(x)
    xs, ys = x[ord], y[ord]
    edges = round.(Int, range(1, n + 1, length = k + 1))

    out = DataFrame(x_med=Float64[], q25=Float64[], q50=Float64[], q75=Float64[])
    for j in 1:k
        i1, i2 = edges[j], edges[j+1] - 1
        i2 < i1 && continue
        qs = quantile(ys[i1:i2], (0.25, 0.50, 0.75))
        push!(out, (median(xs[i1:i2]), qs[1], qs[2], qs[3]))
    end
    return out
end

# 1. Residuen über DBH und H (X-Range exakt an die geplotteten Bin-Mediane angepasst, Y-Range [-10, 10])
for (sym, fname, xl) in (
    (:dbh, "residuals_all_dbh", "DBH [cm]"),
    (:h,   "residuals_all_h",   "H [m]")
)
    plots_sp = Vector{Plots.Plot}()
    for (idx, row) in enumerate(eachrow(results))
        col_idx = mod1(idx, 4)
        row_idx = cld(idx, 4)
        show_x  = (row_idx == 5)
        show_y  = (col_idx == 1)

        genus = first(split(row.species, " "))
        nb = row.n >= 500 ? 11 : (row.n >= 150 ? 7 : 5)
        mb = row.n >= 500 ? 20 : (row.n >= 150 ? 10 : 6)

        # Alle Bin-Kurven vorab berechnen, um den exakten X-Bereich ohne Ausreißer-Weißraum zu bestimmen
        mode_curves = []
        x_vals_used = Float64[]
        for (m_name, col) in zip(modes_order, mode_colors)
            sub = filter(r -> r.code == row.code && r.mode == m_name, all_residuals)
            q_df = quantile_bins_xy(Float64.(sub[!, sym]), sub.rel_err; n_bins = nb, min_per_bin = mb)
            if nrow(q_df) >= 2
                push!(mode_curves, (m_name, col, q_df))
                append!(x_vals_used, q_df.x_med)
            end
        end

        xmin, xmax = isempty(x_vals_used) ? (0.0, 10.0) : extrema(x_vals_used)
        pad = max(0.5, 0.06 * (xmax - xmin))

        p = plot(
            title                   = "$(row.code) ($genus)",
            titlefont               = font(9, "sans-serif"),
            xlabel                  = show_x ? xl : "",
            ylabel                  = show_y ? "Rel. error [%]" : "",
            xlim                    = (max(0.0, xmin - pad), xmax + pad),
            ylim                    = (-10, 10),
            yticks                  = [-10, -5, 0, 5, 10],
            legend                  = (idx == 1) ? :topright : false,
            legendfontsize          = 6,
            foreground_color_legend = :gray,
            grid                    = true,
            gridalpha               = 0.25
        )
        hline!(p, [0.0], color = :gray, lw = 0.8, label = "")

        for (m_name, col, q_df) in mode_curves
            lbl = (idx == 1) ? m_name : ""
            plot!(p, q_df.x_med, q_df.q50, ribbon = (q_df.q50 .- q_df.q25, q_df.q75 .- q_df.q50),
                  fillalpha = 0.14, color = col, lw = 1.6, label = lbl)
        end
        push!(plots_sp, p)
    end

    plt_out = plot(plots_sp..., layout = (5, 4), size = (1300, 1450), left_margin = 3mm, right_margin = 1mm, top_margin = 1mm, bottom_margin = 1mm)

    savefig(plt_out, "$(fname).pdf")
    savefig(plt_out, "$(fname).png")
end

# 2. Residuen über Volumen (ebenfalls dynamische Log-X-Range pro Art + Y-Range [-10, 10])
vol_tick_vals = [0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1.0, 2.0, 5.0, 10.0]
vol_tick_logs = log10.(vol_tick_vals)
vol_tick_lbls = ["0.005", "0.01", "0.02", "0.05", "0.1", "0.2", "0.5", "1", "2", "5", "10"]

plots_vol = Vector{Plots.Plot}()
for (idx, row) in enumerate(eachrow(results))
    col_idx = mod1(idx, 4)
    row_idx = cld(idx, 4)
    show_x  = (row_idx == 5)
    show_y  = (col_idx == 1)

    genus = first(split(row.species, " "))
    nb = row.n >= 500 ? 11 : (row.n >= 150 ? 7 : 5)
    mb = row.n >= 500 ? 20 : (row.n >= 150 ? 10 : 6)

    mode_curves = []
    x_vals_used = Float64[]
    for (m_name, col) in zip(modes_order, mode_colors)
        sub = filter(r -> r.code == row.code && r.mode == m_name && r.v_ref > 0.0, all_residuals)
        q_df = quantile_bins_xy(log10.(sub.v_ref), sub.rel_err; n_bins = nb, min_per_bin = mb)
        if nrow(q_df) >= 2
            push!(mode_curves, (m_name, col, q_df))
            append!(x_vals_used, q_df.x_med)
        end
    end

    xmin, xmax = isempty(x_vals_used) ? (-2.0, 1.0) : extrema(x_vals_used)
    pad = max(0.08, 0.07 * (xmax - xmin))
    xl_lo, xl_hi = xmin - pad, xmax + pad

    # Passende Ticks innerhalb des jeweiligen Volumenbereichs auswählen (max. 4-5 Ticks pro Panel)
    keep_t = findall(xl_lo .<= vol_tick_logs .<= xl_hi)
    if length(keep_t) > 5
        step = cld(length(keep_t), 4)
        keep_t = keep_t[1:step:end]
    end
    xticks_spec = isempty(keep_t) ? :auto : (vol_tick_logs[keep_t], vol_tick_lbls[keep_t])

    p = plot(
        title                   = "$(row.code) ($genus)",
        titlefont               = font(9, "sans-serif"),
        xlabel                  = show_x ? "V [m³]" : "",
        ylabel                  = show_y ? "Rel. error [%]" : "",
        xlim                    = (xl_lo, xl_hi),
        xticks                  = xticks_spec,
        ylim                    = (-10, 10),
        yticks                  = [-10, -5, 0, 5, 10],
        legend                  = (idx == 1) ? :topright : false,
        legendfontsize          = 6,
        foreground_color_legend = :gray,
        grid                    = true,
        gridalpha               = 0.25
    )
    hline!(p, [0.0], color = :gray, lw = 0.8, label = "")

    for (m_name, col, q_df) in mode_curves
        lbl = (idx == 1) ? m_name : ""
        plot!(p, q_df.x_med, q_df.q50, ribbon = (q_df.q50 .- q_df.q25, q_df.q75 .- q_df.q50),
              fillalpha = 0.14, color = col, lw = 1.6, label = lbl)
    end
    push!(plots_vol, p)
end

plt_res_vol = plot(plots_vol..., layout = (5, 4), size = (1300, 1450), left_margin = 3mm, right_margin = 1mm, top_margin = 1mm, bottom_margin = 1mm)
savefig(plt_res_vol, "residuals_all_vol.pdf")
savefig(plt_res_vol, "residuals_all_vol.png")

# ==============================================================================
# 5. FORMFAKTOR-PLOTS (form_factors_all_1pt, _d03, _d7)
# ==============================================================================

function _eval_taper_1pt_row(row, H::Float64, dr::Float64)
    dt_max = Float64(row.dt_max)
    hip_p  = [Float64(row.hip_a), Float64(row.hip_b)]
    b_p    = (Float64(row.b_0), Float64(row.b_1), Float64(row.b_2))
    c2_p   = (Float64(row.c2_1pt_0), Float64(row.c2_1pt_1), Float64(row.c2_1pt_2))

    H_eff  = max(1.3, H)
    lnD    = log1p(dr)
    b_exp  = _plogis(b_p[1]  + b_p[2]  / H_eff    + b_p[3]  * lnD)
    c2_exp = _plogis(c2_p[1] + c2_p[2] * log1p(H) + c2_p[3] * lnD)

    return _eval_taper_1pt_dr(dr, H, hip_p, b_exp, c2_exp, dt_max)
end

_ff_hohenadl_internal(prof) =
    _vol_cm(prof) / ((pi / 40000.0) * _d_at_h_cm(prof, 0.1 * prof.H)^2 * prof.H)

# Glatter Übergang von 100 (bei H <= 1.3 m) auf hd_target (ab H >= 4.0 m)
function _smooth_hd(H::Float64, hd_target::Float64)
    H <= 1.3 && return 100.0
    H >= 4.0 && return hd_target
    w = 0.5 * (1.0 - cos(pi * (H - 1.3) / (4.0 - 1.3)))
    return (1.0 - w) * 100.0 + w * hd_target
end

function _get_1pt_prof_for_plot(row, H::Float64, hd_target::Float64)
    dt_max = Float64(row.dt_max)
    dt     = _terminal_d(H, dt_max)

    # Unterhalb von 1.3 m existiert nur der Standardpfad dr = dt + H (entspricht HD = 100)
    if H <= 1.3
        return _eval_taper_1pt_row(row, H, dt + H)
    end

    # Ab 1.3 m: Zieldurchmesser bei 0.1*H über geglättetes HD_0.1H bestimmen
    hd_eff     = _smooth_hd(H, hd_target)
    d01_target = dt + (90.0 * H) / hd_eff

    dr_lo = dt + 1.3
    dr_hi = max(20.0, d01_target * 3.0 + 10.0)
    err_dr(dr_t) = _d_at_h_cm(_eval_taper_1pt_row(row, H, dr_t), 0.1 * H) - d01_target

    dr_opt = sign(err_dr(dr_lo)) != sign(err_dr(dr_hi)) ?
             find_zero(err_dr, (dr_lo, dr_hi), Bisection()) : dr_lo

    return _eval_taper_1pt_row(row, H, dr_opt)
end

# --- 1-Punkt Formfaktor-Plot ---
H_grid_juv = collect(0.2:0.05:1.3)
H_grid_mat = unique(round.([1.3:0.05:4.0; 4.25:0.25:10.0; 11.0:1.0:40.0], digits=2))

hd_ratios  = [150.0, 100.0, 65.0, 35.0]
hd_colors  = [:crimson, :goldenrod3, :teal, :midnightblue]

subplots_ff_1pt = Vector{Plots.Plot}()
for (idx, row) in enumerate(eachrow(results))
    col_idx   = mod1(idx, 4)
    row_idx   = cld(idx, 4)
    show_x    = (row_idx == 5)
    show_y    = (col_idx == 1)
    genus     = first(split(row.species, " "))
    h_max_obs = Float64(row.h_max)

    p = plot(
        title                   = "$(row.code) ($genus)",
        titlefont               = font(9, "sans-serif"),
        xlabel                  = show_x ? "H [m]" : "",
        ylabel                  = show_y ? "f₀.₁H [-]" : "",
        xlim                    = (0.0, 40.0),
        ylim                    = (0.36, 0.84),
        yticks                  = [0.4, 0.5, 0.6, 0.7, 0.8],
        legend                  = (idx == 1) ? :topright : false,
        legendfontsize          = 6,
        foreground_color_legend = :gray,
        grid                    = true,
        gridalpha               = 0.25
    )

    # 1. Gemeinsame Jungwuchskurve für H <= 1.3 m (dr = dt + H)
    ff_juv = [_ff_hohenadl_internal(_get_1pt_prof_for_plot(row, h, 100.0)) for h in H_grid_juv]
    plot!(p, H_grid_juv, ff_juv, color = :gray25, lw = 1.8, ls = :solid,
          label = (idx == 1) ? "H ≤ 1.3 m (dᵣ = dₜ + H)" : "")

    # 2. Auffächerung der 4 HD-Klassen ab H >= 1.3 m
    for (hd, col) in zip(hd_ratios, hd_colors)
        ff_vals  = [_ff_hohenadl_internal(_get_1pt_prof_for_plot(row, h, hd)) for h in H_grid_mat]
        mask_in  = H_grid_mat .<= h_max_obs
        mask_ext = H_grid_mat .>= (h_max_obs - 1.0)

        lbl = (idx == 1) ? "HD₀.₁H = $(Int(hd))" : ""
        any(mask_in)  && plot!(p, H_grid_mat[mask_in],  ff_vals[mask_in],  color = col, lw = 1.7, ls = :solid, label = lbl)
        any(mask_ext) && plot!(p, H_grid_mat[mask_ext], ff_vals[mask_ext], color = col, lw = 1.4, ls = :dash, linealpha = 0.8, label = "")
    end
    push!(subplots_ff_1pt, p)
end

plt_ff_1pt_all = plot(
    subplots_ff_1pt...,
    layout        = (5, 4),
    size          = (1300, 1450),
    left_margin   = 6mm,
    right_margin  = 2.5mm,
    top_margin    = 3mm,
    bottom_margin = 3mm
)

savefig(plt_ff_1pt_all, "form_factors_all_1pt.pdf")
savefig(plt_ff_1pt_all, "form_factors_all_1pt.png")

# --- 2-Punkt Formfaktor-Plots ---
function _eval_taper_2pt_safe(dr::Float64, H::Float64, h2::Float64, d2_eff::Float64,
                              hip_p::Vector{Float64}, c2_exp::Float64, dt_max::Float64)
    dt       = _terminal_d(H, dt_max)
    hw       = clamp(hip_p[1] * (1.0 + H)^hip_p[2] - hip_p[1], 0.01 * H, 0.85 * H)
    limit_c0 = 1.8 * dr
    h1       = 1.3
    d1       = max(dt + 0.05, dr - 1.3)
    d2_c     = clamp(d2_eff, dt + 0.02, max(dt + 0.05, d1 - 0.01))

    if h1 < hw && h2 >= hw
        err_b(b_t) = begin
            a_t  = (d2_c - dt) / max(1e-6, H - h2)^b_t
            dw_t = a_t * (H - hw)^b_t + dt
            sw_t = -a_t * b_t * (H - hw)^(b_t - 1.0)
            c1_t = sw_t / (c2_exp * hw^(c2_exp - 1.0))
            c0_t = dw_t - c1_t * hw^c2_exp
            return (c0_t + c1_t * h1^c2_exp) - d1
        end
        el, eh = err_b(1e-4), err_b(4.0)
        b_opt = sign(el) != sign(eh) ? find_zero(err_b, (1e-4, 4.0), Bisection()) : (abs(el) < abs(eh) ? 1e-4 : 4.0)
        a  = (d2_c - dt) / max(1e-6, H - h2)^b_opt
        dw = a * (H - hw)^b_opt + dt
        sw = -a * b_opt * (H - hw)^(b_opt - 1.0)
        c1 = sw / (c2_exp * hw^(c2_exp - 1.0))
        c0 = dw - c1 * hw^c2_exp
    elseif h1 >= hw
        b_opt = clamp(log(max(1e-6, d2_c - dt) / max(1e-6, d1 - dt)) / log((H - h2) / (H - h1)), 0.05, 1.5)
        a  = (d1 - dt) / max(1e-6, H - h1)^b_opt
        dw = a * (H - hw)^b_opt + dt
        sw = -a * b_opt * (H - hw)^(b_opt - 1.0)
        c1 = sw / (c2_exp * hw^(c2_exp - 1.0))
        c0 = dw - c1 * hw^c2_exp
    else
        c1 = (d2_c - d1) / (h2^c2_exp - h1^c2_exp)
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
    return (H=H, hw=hw, c0=c0, dw=dw, dt=dt, a=a, b=b_opt, c1=c1, c2=c2_exp)
end

form_devs   = [0.92, 1.00, 1.08]
form_styles = [:dot, :solid, :dash]

configs_2pt = (
    (
        fname  = "form_factors_all_d03",
        h_min  = 6.0,
        xlims  = (5.0, 40.0),
        h_grid = unique(round.([6.0:0.5:10.0; 11.0:1.0:40.0], digits=2)),
        eval_fn = (row, h, hd, mult) -> begin
            p1      = _get_1pt_prof_for_plot(row, h, hd)
            dt      = _terminal_d(h, Float64(row.dt_max))
            dr_val  = max(dt + 0.1, _d_at_h_cm(p1, 1.3)) + 1.3
            h2      = 0.3 * h
            d03_1pt = _d_at_h_cm(p1, h2)
            d03     = dt + mult * (d03_1pt - dt)
            w2      = _w2_weight(Float64(row.kap0_d03), 0.0, h2, h)
            d2_eff  = max(dt + 0.08, w2 * d03 + (1.0 - w2) * d03_1pt)
            c2_exp  = _c2_2pt(Float64(row.c2_d03_0) + Float64(row.c2_d03_1) * log1p(h))
            p2      = _eval_taper_2pt_safe(dr_val, h, h2, d2_eff, [Float64(row.hip_a), Float64(row.hip_b)], c2_exp, Float64(row.dt_max))
            return _ff_hohenadl_internal(p2)
        end
    ),
    (
        fname  = "form_factors_all_d7",
        h_min  = 10.0,
        xlims  = (9.0, 40.0),
        h_grid = collect(10.0:1.0:40.0),
        eval_fn = (row, h, hd, mult) -> begin
            p1     = _get_1pt_prof_for_plot(row, h, hd)
            dt     = _terminal_d(h, Float64(row.dt_max))
            dr_val = max(dt + 0.1, _d_at_h_cm(p1, 1.3)) + 1.3
            h2     = 7.0
            d7_1pt = _d_at_h_cm(p1, h2)
            d7     = dt + mult * (d7_1pt - dt)
            w2     = _w2_weight(Float64(row.kap0_d7), Float64(row.kap1_d7), h2, h)
            d2_eff = max(dt + 0.08, w2 * d7 + (1.0 - w2) * d7_1pt)
            c2_exp = _c2_2pt(Float64(row.c2_d7_0) + Float64(row.c2_d7_1) * log1p(h))
            p2     = _eval_taper_2pt_safe(dr_val, h, h2, d2_eff, [Float64(row.hip_a), Float64(row.hip_b)], c2_exp, Float64(row.dt_max))
            return _ff_hohenadl_internal(p2)
        end
    )
)

for cfg in configs_2pt
    subplots_2pt = Vector{Plots.Plot}()
    for (idx, row) in enumerate(eachrow(results))
        col_idx   = mod1(idx, 4)
        row_idx   = cld(idx, 4)
        show_x    = (row_idx == 5)
        show_y    = (col_idx == 1)
        genus     = first(split(row.species, " "))
        h_max_obs = Float64(row.h_max)

        p = plot(
            title                   = "$(row.code) ($genus)",
            titlefont               = font(9, "sans-serif"),
            xlabel                  = show_x ? "H [m]" : "",
            ylabel                  = show_y ? "f₀.₁H [-]" : "",
            xlim                    = cfg.xlims,
            ylim                    = (0.34, 0.72),
            yticks                  = [0.4, 0.5, 0.6, 0.7],
            legend                  = (idx == 1) ? :topright : false,
            legendfontsize          = 6,
            foreground_color_legend = :gray,
            grid                    = true,
            gridalpha               = 0.25
        )

        vline!(p, [cfg.h_min], color = :gray60, lw = 0.8, ls = :dashdot, label = "")

        for (hd, col) in zip(hd_ratios, hd_colors)
            for (mult, ls) in zip(form_devs, form_styles)
                ff_vals = [cfg.eval_fn(row, h, hd, mult) for h in cfg.h_grid]
                lw_val  = mult == 1.0 ? 1.6 : 1.0
                la_val  = mult == 1.0 ? 1.0 : 0.85

                lbl = (idx == 1 && mult == 1.0) ? "HD₀.₁H = $(Int(hd))" : ""

                mask_in  = cfg.h_grid .<= h_max_obs
                mask_ext = cfg.h_grid .>= (h_max_obs - 1.0)
                any(mask_in)  && plot!(p, cfg.h_grid[mask_in],  ff_vals[mask_in],  color = col, lw = lw_val, ls = ls, linealpha = la_val, label = lbl)
                any(mask_ext) && plot!(p, cfg.h_grid[mask_ext], ff_vals[mask_ext], color = col, lw = lw_val * 0.85, ls = ls, linealpha = 0.45, label = "")
            end
        end

        if idx == 1
            plot!(p, [0.0], [-1.0], color = :black, lw = 1.0, ls = :dot,  label = "d₂: −8 %")
            plot!(p, [0.0], [-1.0], color = :black, lw = 1.0, ls = :dash, label = "d₂: +8 %")
        end
        push!(subplots_2pt, p)
    end

    plt_2pt = plot(
        subplots_2pt...,
        layout        = (5, 4),
        size          = (1300, 1450),
        left_margin   = 6mm,
        right_margin  = 2.5mm,
        top_margin    = 3mm,
        bottom_margin = 3mm
    )
    savefig(plt_2pt, "$(cfg.fname).pdf")
    savefig(plt_2pt, "$(cfg.fname).png")
end

# ==============================================================================
# 6. AUTOMATISCHER KONSOLEN-CHECK AUF LINIENSCHNITTE (ALLE 20 BAUMARTEN)
# ==============================================================================
println("\n=== Monotonie- & Linienschnitt-Check (alle 20 Baumarten) ===")

function check_species_monotonicity(row)
    code    = row.code
    dt_m    = Float64(row.dt_max)
    hip_v   = [Float64(row.hip_a), Float64(row.hip_b)]
    c2_03   = [Float64(row.c2_d03_0), Float64(row.c2_d03_1)]
    kap0_03 = Float64(row.kap0_d03)
    c2_7    = [Float64(row.c2_d7_0), Float64(row.c2_d7_1)]
    kap0_7  = Float64(row.kap0_d7)
    kap1_7  = Float64(row.kap1_d7)

    hd_test  = [150.0, 100.0, 65.0, 35.0]
    dev_test = [0.90, 0.95, 1.00, 1.05, 1.10]

    crossings_03 = String[]
    for hd in hd_test, h in [6.0, 8.0, 12.0, 20.0, 35.0]
        p1      = _get_1pt_prof_for_plot(row, h, hd)
        dbh_1pt = _d_at_h_cm(p1, 1.3)
        dt      = _terminal_d(h, dt_m)
        d03_ref = _d_at_h_cm(p1, 0.3 * h)

        ff_seq = map(dev_test) do mult
            d03_v   = dt + mult * (d03_ref - dt)
            w2_v    = _w2_weight(kap0_03, 0.0, 0.3 * h, h)
            d03_eff = w2_v * d03_v + (1.0 - w2_v) * d03_ref
            c2_v    = _c2_2pt(c2_03[1] + c2_03[2] * log1p(h))
            p2      = _eval_taper_2pt(dbh_1pt, d03_eff, 0.3 * h, h, hip_v, c2_v, dt_m)
            return _ff_hohenadl_internal(p2)
        end
        if any(diff(ff_seq) .<= 0.0)
            push!(crossings_03, "H=$(h)m, hd=$(Int(hd))")
        end
    end

    crossings_7 = String[]
    for hd in hd_test, h in [10.0, 15.0, 22.0, 30.0, 38.0]
        p1      = _get_1pt_prof_for_plot(row, h, hd)
        dbh_1pt = _d_at_h_cm(p1, 1.3)
        dt      = _terminal_d(h, dt_m)
        d7_ref  = _d_at_h_cm(p1, 7.0)

        ff_seq = map(dev_test) do mult
            d7_v   = dt + mult * (d7_ref - dt)
            w2_v   = _w2_weight(kap0_7, kap1_7, 7.0, h)
            d7_eff = w2_v * d7_v + (1.0 - w2_v) * d7_ref
            c2_v   = _c2_2pt(c2_7[1] + c2_7[2] * log1p(h))
            p2     = _eval_taper_2pt(dbh_1pt, d7_eff, 7.0, h, hip_v, c2_v, dt_m)
            return _ff_hohenadl_internal(p2)
        end
        if any(diff(ff_seq) .<= 0.0)
            push!(crossings_7, "H=$(h)m, hd=$(Int(hd))")
        end
    end

    st_03 = isempty(crossings_03) ? "OK (0 Schnitte)" : "WARNUNG ($(length(crossings_03))x: $(join(crossings_03[1:min(2, end)], "; ")))"
    st_7  = isempty(crossings_7)  ? "OK (0 Schnitte)" : "WARNUNG ($(length(crossings_7))x: $(join(crossings_7[1:min(2, end)], "; ")))"
    println(rpad(code, 6), " | d0.3H: ", rpad(st_03, 36), " | d7: ", st_7)
end

for row in eachrow(results)
    check_species_monotonicity(row)
end

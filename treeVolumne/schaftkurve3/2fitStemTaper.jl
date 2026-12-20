using DataFrames, CSV, CodecBzip2
using StatsBase, LsqFit, GLM, Interpolations, Integrals, Optim, Roots, LinearAlgebra, Plots, Measures

# ==============================================================================
# 1. HILFSFUNKTIONEN (Wipfel, Glättung, 1-Punkt & 2-Punkt Solver, Penalized Logit)
# ==============================================================================

_plogis(x::Float64) = 1.0 / (1.0 + exp(-x))

function _terminal_d(H::Float64, dt_max::Float64)
    dt_0 = min(0.1, 0.25 * dt_max)
    return H >= 1.3 ? dt_max : dt_0 + (dt_max - dt_0) * (1.0 - ((1.3 - H) / 1.3)^2)
end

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

# 1-Punkt-Profil (exakt durch dbh bei 1.3 m)
function _eval_taper_1pt(dbh::Float64, H::Float64, hip_p::Vector{Float64}, b::Float64, c2::Float64, dt_max::Float64)
    dt   = _terminal_d(H, dt_max)
    hw   = clamp(hip_p[1] * (1.0 + H)^hip_p[2] - hip_p[1], 0.05, 0.85 * H)
    c2_l = clamp(c2, 0.05, 0.95)
    b_l  = clamp(b,  0.05, 0.95)

    if 1.3 >= hw
        a  = (dbh - dt) / max(1e-6, H - 1.3)^b_l
        dw = a * max(1e-6, H - hw)^b_l + dt
        sw = -a * b_l * max(1e-6, H - hw)^(b_l - 1.0)
        c1 = sw / (c2_l * hw^(c2_l - 1.0))
        c0 = dw - c1 * hw^c2_l
    else
        omega = (b_l * hw) / (c2_l * (H - hw)) * (1.0 - (1.3 / hw)^c2_l)
        dw = (dbh + dt * omega) / (1.0 + omega)
        a  = (dw - dt) / max(1e-6, H - hw)^b_l
        sw = -a * b_l * max(1e-6, H - hw)^(b_l - 1.0)
        c1 = sw / (c2_l * hw^(c2_l - 1.0))
        c0 = dw - c1 * hw^c2_l
    end
    return (H=H, hw=hw, c0=c0, dw=dw, dt=dt, a=a, b=b_l, c1=c1, c2=c2_l)
end

# 2-Punkt-Profil (exakt durch dbh bei 1.3 m UND d03 bei 0.3 * H für gegebenes c2)
function _eval_taper_2pt(dbh::Float64, d03::Float64, H::Float64, hip_p::Vector{Float64}, c2::Float64, dt_max::Float64)
    dt   = _terminal_d(H, dt_max)
    hw   = clamp(hip_p[1] * (1.0 + H)^hip_p[2] - hip_p[1], 0.05, 0.85 * H)
    c2_l = clamp(c2, 0.05, 0.95)
    h2   = 0.3 * H

    if 1.3 < hw && h2 >= hw
        err_b(b_t) = begin
            a_t  = (d03 - dt) / max(1e-6, H - h2)^b_t
            dw_t = a_t * (H - hw)^b_t + dt
            sw_t = -a_t * b_t * (H - hw)^(b_t - 1.0)
            c1_t = sw_t / (c2_l * hw^(c2_l - 1.0))
            c0_t = dw_t - c1_t * hw^c2_l
            return (c0_t + c1_t * 1.3^c2_l) - dbh
        end
        el, eh = err_b(0.05), err_b(1.5)
        b_opt = (sign(el) != sign(eh)) ? find_zero(err_b, (0.05, 1.5), Bisection()) : 0.6
        a  = (d03 - dt) / max(1e-6, H - h2)^b_opt
        dw = a * (H - hw)^b_opt + dt
        sw = -a * b_opt * (H - hw)^(b_opt - 1.0)
        c1 = sw / (c2_l * hw^(c2_l - 1.0))
        c0 = dw - c1 * hw^c2_l
        return (H=H, hw=hw, c0=c0, dw=dw, dt=dt, a=a, b=b_opt, c1=c1, c2=c2_l)
    elseif 1.3 >= hw && h2 > 1.3
        num = max(1e-6, d03 - dt) / max(1e-6, dbh - dt)
        den = max(1e-6, H - h2)   / max(1e-6, H - 1.3)
        b_opt = clamp(log(num) / log(den), 0.05, 1.2)
        a  = (dbh - dt) / max(1e-6, H - 1.3)^b_opt
        dw = a * (H - hw)^b_opt + dt
        sw = -a * b_opt * (H - hw)^(b_opt - 1.0)
        c1 = sw / (c2_l * hw^(c2_l - 1.0))
        c0 = dw - c1 * hw^c2_l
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

# ==============================================================================
# 2. HAUPTFUNKTION ZUM FITTEN EINER BAUMART
# ==============================================================================

function fit_taper_species(DF::DataFrame, species_id::Int;
                            species_code::String,
                            species_name::String,
                            dt_max::Float64 = 0.8)

    println("=== Fitting $species_code ($species_name, ID=$species_id, dt_max=$dt_max cm) ===")

    req_cols = [:TreeSpecies, :H_total, :DBH, :L_coarsestem, :L_coarsestemfinal, :L_top]
    df = filter(DF) do r
        all(!ismissing(r[c]) for c in req_cols) &&
        r.TreeSpecies == species_id &&
        r.H_total >= 15 &&
        r.DBH > 0
    end

    # Ausreißer-Vorfilterung (Schlankheitsgrad H/D in)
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

    # 1. Lokale Basaldurchmesser d(-1), d(0), d(1.3)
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
            [missing, missing, missing]
        end
    end |> stack

    d0[1, findall(coalesce.(d0[1, :] ./ d0[3, :] .> 3.0, false))] .= missing
    d0[2, findall(coalesce.(d0[2, :] ./ d0[3, :] .> 2.0, false))] .= missing
    d00 = copy(d0)

    # 2. GLM für d0 und d(-1)
    D0 = disallowmissing(dropmissing(DataFrame(dbh=d00[3, :], d0=d00[2, :], h=ht.H_total, dD=d00[3, :])))
    D0.s = max.(0.001, (D0.d0 .- D0.dbh) ./ 130.0 .- 0.015)
    reg_d0 = glm(@formula(s ~ inv(h) + inv(dD)), D0, Gamma(), LogLink())
    d0[2, :] .= d.DBH .+ (predict(reg_d0, DataFrame(dD=d.DBH, h=ht.H_total)) .+ 0.015) .* 130.0

    Dm1 = disallowmissing(dropmissing(DataFrame(dbh=d00[3, :], d0=d00[2, :], dm1=d00[1, :], h=ht.H_total)))
    Dm1.s = max.(0.001, (Dm1.dm1 .- Dm1.dbh) ./ 230.0 .- (Dm1.d0 .- Dm1.dbh) ./ 130.0)
    if nrow(Dm1) >= 10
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

    # 3. Glättung & Inflexionspunkt H_ip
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
(a_t <= 0.05 || a_t >= 20.0 || b_t <= 0.02 || b_t >= 1.15) && return 1e15
(a_t * b_t > 0.85) && return 1e15 + 1e6 * (a_t * b_t - 0.85)^2
pred = a_t .* (1.0 .+ H_valid).^b_t .- a_t
return sum((Hip_valid .- pred).^2)
end
res_hip = optimize(loss_hip, [1.5, 0.35], NelderMead(), Optim.Options(iterations=1200))
hip_coef = round.(Optim.minimizer(res_hip), digits=4)
# 4. Referenz-Volumina & Baum-spezifische Optimierung (1-Punkt & 2-Punkt)
v_mat = map(smoothed, Float64.(d.DBH)) do T, dbh_meas
sp_int = interpolate(T.h, T.d, SteffenMonotonicInterpolation())
H_t = T.h[end]
v_tot = solve(IntegralProblem((h, p) -> sp_int(h)^2 * pi / 40000.0, (0.0, max(0.0, H_t))), QuadGKJL()).u
dbh_val = H_t >= 1.3 ? sp_int(1.3) : dbh_meas
d03_val = sp_int(clamp(0.3 * H_t, T.h[1], H_t))
[H_t, v_tot, sp_int(0.0), dbh_val, d03_val]
end |> stack
tree_params_1pt = map(1:size(v_mat, 2)) do k
H_t, v_tot, d0_m, dbh_m, _ = v_mat[:, k]
function loss_1pt(p)
(p[1] <= 0.08 || p[1] >= 0.92 || p[2] <= 0.08 || p[2] >= 0.92) && return 1e15
prof = _eval_taper_1pt(dbh_m, H_t, hip_coef, p[1], p[2], dt_max)
(prof.c0 <= prof.dw || prof.c1 >= 0.0) && return 1e15
vp = _vol_cm(prof)
vp <= 0.0 && return 1e15
return (log(vp) - log(v_tot))^2 * 1e6 + (prof.c0 - d0_m)^2
end
res = optimize(loss_1pt, [0.55, 0.45], NelderMead(), Optim.Options(iterations=800))
b_opt, c2_opt = clamp.(Optim.minimizer(res), 0.08, 0.92)
vp = _vol_cm(_eval_taper_1pt(dbh_m, H_t, hip_coef, b_opt, c2_opt, dt_max))
[b_opt, c2_opt, v_tot / vp]
end |> stack
tree_params_2pt = map(1:size(v_mat, 2)) do k
H_t, v_tot, d0_m, dbh_m, d03_m = v_mat[:, k]
function loss_2pt(c2_t)
prof = _eval_taper_2pt(dbh_m, d03_m, H_t, hip_coef, c2_t, dt_max)
(prof.c0 <= prof.dw || prof.c1 >= 0.0) && return 1e15
vp = _vol_cm(prof)
vp <= 0.0 && return 1e15
return (log(vp) - log(v_tot))^2 * 1e6 + (prof.c0 - d0_m)^2
end
res = optimize(loss_2pt, 0.08, 0.92, Brent())
c2_opt = clamp(Optim.minimizer(res), 0.08, 0.92)
prof_opt = _eval_taper_2pt(dbh_m, d03_m, H_t, hip_coef, c2_opt, dt_max)
vp = _vol_cm(prof_opt)
[c2_opt, v_tot / vp]
end |> stack
D_fit = DataFrame(
h = v_mat[1, :],
dbh = v_mat[4, :],
dRef = v_mat[4, :] .+ 1.3,
v = v_mat[2, :],
d03 = v_mat[5, :],
q03 = v_mat[5, :] ./ (v_mat[4, :] .+ 1.3),
b1 = tree_params_1pt[1, :],
c2_1 = tree_params_1pt[2, :],
r1 = tree_params_1pt[3, :],
c2_2 = tree_params_2pt[1, :],
r2 = tree_params_2pt[2, :]
)
valid_q03 = 0.45 .<= D_fit.q03 .<= 1.15
w1 = Float64.((0.985 .<= D_fit.r1 .<= 1.015) .& valid_q03)
w2 = Float64.((0.985 .<= D_fit.r2 .<= 1.015) .& valid_q03)
n_eff1 = max(10.0, sum(w1 .> 0))
n_eff2 = max(10.0, sum(w2 .> 0))
X_b = hcat(ones(nrow(D_fit)), 1.0 ./ D_fit.h, log1p.(D_fit.dRef))
X_c21 = hcat(ones(nrow(D_fit)), log1p.(D_fit.h), log1p.(D_fit.dRef))
X_c22 = hcat(ones(nrow(D_fit)), log1p.(D_fit.h), log1p.(D_fit.dRef), D_fit.q03)
b1_coef = round.(_fit_penalized_robust_logit(X_b, D_fit.b1, w1; lambda = 3.0 / n_eff1), digits=4)
c21_coef = round.(_fit_penalized_robust_logit(X_c21, D_fit.c2_1, w1; lambda = 3.0 / n_eff1), digits=4)
c22_coef = round.(_fit_penalized_robust_logit(X_c22, D_fit.c2_2, w2; lambda = 4.0 / n_eff2), digits=4)
# 5. Gütemaße (99%-Quantilbereich der relativen Residuen)
D_eval = D_fit[valid_q03, :]
X_b_ev = hcat(ones(nrow(D_eval)), 1.0 ./ D_eval.h, log1p.(D_eval.dRef))
X_c21_ev = hcat(ones(nrow(D_eval)), log1p.(D_eval.h), log1p.(D_eval.dRef))
X_c22_ev = hcat(ones(nrow(D_eval)), log1p.(D_eval.h), log1p.(D_eval.dRef), D_eval.q03)
D_eval.b1_est = _plogis.(X_b_ev * b1_coef)
D_eval.c21_est = _plogis.(X_c21_ev * c21_coef)
D_eval.c22_est = _plogis.(X_c22_ev * c22_coef)
est_1pt = map(eachrow(D_eval)) do r
prof = _eval_taper_1pt(r.dbh, r.h, hip_coef, r.b1_est, r.c21_est, dt_max)
(_vol_cm(prof), _d_at_h_cm(prof, 0.3 * r.h))
end
est_2pt = map(eachrow(D_eval)) do r
prof = _eval_taper_2pt(r.dbh, r.d03, r.h, hip_coef, r.c22_est, dt_max)
_vol_cm(prof)
end
rv1 = D_eval.v ./ first.(est_1pt)
rd1 = D_eval.d03 ./ last.(est_1pt)
rv2 = D_eval.v ./ est_2pt
rob_std(x) = begin
ql, qh = quantile(x, [0.005, 0.995])
round(std(x[ql .<= x .<= qh]), digits=4)
end
return (
code = species_code,
species = species_name,
n = nrow(D_eval),
dt_max = dt_max,
dbh_min = round(minimum(D_eval.dbh), digits=1),
dbh_max = round(maximum(D_eval.dbh), digits=1),
h_min = round(minimum(D_eval.h), digits=1),
h_max = round(maximum(D_eval.h), digits=1),
v_min = round(minimum(D_eval.v), digits=4),
v_max = round(maximum(D_eval.v), digits=3),
hip_a = hip_coef[1],
hip_b = hip_coef[2],
b_0 = b1_coef[1],
b_1 = b1_coef[2],
b_2 = b1_coef[3],
c2_1pt_0 = c21_coef[1],
c2_1pt_1 = c21_coef[2],
c2_1pt_2 = c21_coef[3],
c2_2pt_0 = c22_coef[1],
c2_2pt_1 = c22_coef[2],
c2_2pt_2 = c22_coef[3],
c2_2pt_3 = c22_coef[4],
sigma_v_1pt = rob_std(rv1),
sigma_d03_1pt = rob_std(rd1),
sigma_v_2pt = rob_std(rv2)
)
end

# 3. AUSFÜHRUNG FÜR ALLE 13 BAUMARTEN & CSV-SPEICHERUNG

DF = open("stembranchchwood_2024-04-25.txt.bz2", "r") do io
stream = Bzip2DecompressorStream(io)
CSV.read(stream, DataFrame, missingstring="NA")
end
species_list = [
(21, "PiAb", "Picea abies", 0.8),
(22, "AbAl", "Abies alba", 0.8),
(23, "PiSy", "Pinus sylvestris", 0.8),
(24, "LaDe", "Larix decidua", 0.7),
(25, "PiSt", "Pinus strobus", 0.8),
(26, "PsMe", "Pseudotsuga menziesii", 0.8),
(27, "PiCe", "Pinus cembra", 0.8),
(30, "PiNi", "Pinus nigra", 0.8),
(41, "FaSy", "Fagus sylvatica", 0.35),
(42, "QuSp", "Quercus petraea, Q. robur, Q. rubra", 0.50),
(43, "FrSp", "Fraxinus americana, F. excelsior", 0.50),
(44, "AcSp", "Acer campestre, A. platanoides, A. pseudoplatanus", 0.40),
(45, "PoTr", "Populus tremula", 0.35),
]
results = DataFrame()
for (id, code, name, dt_max) in species_list
try
row = fit_taper_species(DF, id; species_code=code, species_name=name, dt_max=dt_max)
push!(results, row)
catch e
@warn "Konnte $code ($name, ID=$id) nicht fitten" exception=e
end
end
CSV.write("taper_coefficients.csv", results)


## Plot

function calc_form_factor_d01(row, H::Float64, hd_01::Float64)
    dt_max = Float64(row.dt_max)
    hip_p  = [Float64(row.hip_a), Float64(row.hip_b)]
    b_p    = [Float64(row.b_0),   Float64(row.b_1),   Float64(row.b_2)]
    c2_p   = [Float64(row.c2_1pt_0), Float64(row.c2_1pt_1), Float64(row.c2_1pt_2)]

    dt         = _terminal_d(H, dt_max)
    d01_target = dt + (100.0 * 0.9 * H) / hd_01
    h1         = min(1.3, (1.3 / 1.6) * H)

    eval_prof(dr_val) = begin
        hw     = clamp(hip_p[1] * (1.0 + H)^hip_p[2] - hip_p[1], 0.01 * H, 0.85 * H)
        H_eff  = max(1.3, H)
        b_exp  = _plogis(b_p[1]  + b_p[2]  / H_eff    + b_p[3]  * log1p(dr_val))
        c2_exp = _plogis(c2_p[1] + c2_p[2] * log1p(H) + c2_p[3] * log1p(dr_val))
        d1     = max(dt, dr_val - h1)

        if h1 >= hw
            a  = (d1 - dt) / (H - h1)^b_exp
            dw = a * (H - hw)^b_exp + dt
            sw = -a * b_exp * (H - hw)^(b_exp - 1.0)
            c1 = sw / (c2_exp * hw^(c2_exp - 1.0))
            c0 = dw - c1 * hw^c2_exp
        else
            omega = (b_exp * hw) / (c2_exp * (H - hw)) * (1.0 - (h1 / hw)^c2_exp)
            dw = (d1 + dt * omega) / (1.0 + omega)
            a  = (dw - dt) / (H - hw)^b_exp
            sw = -a * b_exp * (H - hw)^(b_exp - 1.0)
            c1 = sw / (c2_exp * hw^(c2_exp - 1.0))
            c0 = dw - c1 * hw^c2_exp
        end
        return (H=H, hw=hw, c0=c0, dw=dw, dt=dt, a=a, b=b_exp, c1=c1, c2=c2_exp)
    end

    dr_lo  = dt + h1 + 1e-4
    dr_hi  = max(20.0, d01_target * 3.0 + 10.0)
    err_dr(dr_t) = _d_at_h_cm(eval_prof(dr_t), 0.1 * H) - d01_target

    dr_opt = (sign(err_dr(dr_lo)) != sign(err_dr(dr_hi))) ?
             find_zero(err_dr, (dr_lo, dr_hi), Bisection()) : d01_target

    prof_opt = eval_prof(dr_opt)
    v_tot = _vol_cm(prof_opt)
    v_cyl = (pi / 40000.0) * d01_target^2 * H
    return v_tot / v_cyl
end


H_grid    = unique(round.([0.2:0.1:2.0; 2.2:0.2:5.0; 5.5:0.5:15.0; 16.0:1.0:40.0], digits=2))
hd_ratios = [150.0, 100.0, 65.0, 35.0]
colors    = [:crimson, :darkorange, :teal, :navy]

# ==============================================================================
# PLOT 1: Einzelplot für Picea abies (PiAb) inkl. Jungwuchsbereich bis 1.08
# ==============================================================================
row_piab = first(eachrow(filter(:code => ==("PiAb"), results)))

p_piab = plot(
    title       = "PiAb (Picea abies)",
    titlefont   = font(10, "sans-serif"),
    xlabel      = "H [m]",
    ylabel      = "f₀.₁H [-]",
    xlim        = (0.0, 40.0),
    ylim        = (0.4, 0.8),
    legend      = :topright,
    legendfontsize = 8,
    foreground_color_legend = :gray,
    grid        = true,
    gridalpha   = 0.25,
    size        = (520, 360),
    margin      = 3mm
)
hline!(p_piab, [1.0], color = :lightgray, linestyle = :dash, lw = 0.8, label = "")

for (hd, col) in zip(hd_ratios, colors)
    ff_vals = [round(calc_form_factor_d01(row_piab, h, hd), digits=4) for h in H_grid]
    plot!(p_piab, H_grid, ff_vals,
          color = col, lw = 1.8,
          label = "0.9 H / (d₀.₁H - dₜ) = $(Int(hd))")
end
display(p_piab)

savefig(p_piab, "form_factors_piab.pdf")
savefig(p_piab, "form_factors_piab.png")

# ==============================================================================
# PLOT 2: 4x3 Raster für die übrigen 12 Baumarten (ylim 0.4 bis 0.8)
# ==============================================================================
other_species = filter(:code => !=("PiAb"), results)
subplots = Plots.Plot[]

for (idx, row) in enumerate(eachrow(other_species))
    col_idx = mod1(idx, 3)   # 3 Spalten
    row_idx = cld(idx, 3)    # 4 Zeilen
    show_x  = (row_idx == 4)
    show_y  = (col_idx == 1)

    short_name = occursin(",", row.species) ? "$(first(split(row.species, " "))) spp." : row.species
    p = plot(
        title = "$(row.code) ($short_name)",
#        title            = "$(row.code) ($(first(split(row.species, ","))))",
        titlefont        = font(9, "sans-serif"),
        xlabel           = show_x ? "H [m]" : "",
        ylabel           = show_y ? "f₀.₁H [-]" : "",
        xticks           = :auto,
        yticks           = :auto,
        xformatter       = show_x ? :auto : (_ -> ""),
        yformatter       = show_y ? :auto : (_ -> ""),
        xlim             = (0.0, 40.0),
        ylim             = (0.4, 0.8),
        legend           = (idx == 1) ? :topright : false,
        legendfontsize   = 7,
        foreground_color_legend = :gray,
        grid             = true,
        gridalpha        = 0.25
    )

    for (hd, col) in zip(hd_ratios, colors)
        ff_vals = [round(calc_form_factor_d01(row, h, hd), digits=4) for h in H_grid]
        lbl = (idx == 1) ? "HD₀.₁H = $(Int(hd))" : ""
        plot!(p, H_grid, ff_vals, color = col, lw = 1.6, label = lbl)
    end
    push!(subplots, p)
end

plt_others = plot(subplots..., layout = (4, 3), size = (1050, 1100), margin = 2mm)
savefig(plt_others, "form_factors_others.pdf")
savefig(plt_others, "form_factors_others.png")







H_grid = unique(round.([0.2:0.1:2.0; 2.2:0.2:5.0; 5.5:0.5:15.0; 16.0:1.0:40.0], digits=2))
hd_ratios = [35.0, 65.0, 100.0, 150.0]
colors    = [:navy, :teal, :darkorange, :crimson]

subplots = Plots.Plot[]
for (idx, row) in enumerate(eachrow(results))
    col_idx = mod1(idx, 4)
    row_idx = cld(idx, 4)
    show_x  = (row_idx == 4) || (row_idx == 3 && col_idx >= 2)
    show_y  = (col_idx == 1)

    p = plot(
        title       = "$(row.code) ($(first(split(row.species, ","))))",
        titlefont = font(9, "sans-serif"),
        xlabel      = show_x ? "H [m]" : "",
        ylabel      = show_y ? "f_0.1H [-]" : "",
        ylim        = (0.35, 1.08),
        xlim        = (0.0, 40.0),
        legend      = false,
        grid        = true,
        gridalpha   = 0.25
    )
    hline!(p, [1.0], color = :lightgray, linestyle = :dash, lw = 0.7)
    for (hd, col) in zip(hd_ratios, colors)
        ff_vals = [calc_form_factor_d01(row, h, hd) for h in H_grid]
        plot!(p, H_grid, ff_vals, color = col, lw = 1.6)
    end
#   vline!(p, [1.3], color = :gray, linestyle = :dot, lw = 0.8)
    push!(subplots, p)
end

p_leg = plot(framestyle = :none, grid = false, showaxis = false, xlim = (0, 1), ylim = (0, 1))
for (hd, col) in zip(hd_ratios, colors)
    plot!(p_leg, [NaN], [NaN], label = "0.9 H / (d_0.1H - d_t) = $(Int(hd))", color = col, lw = 2.2)
end
plot!(p_leg, legend = :inside, legendfontsize = 10, foreground_color_legend = :gray)
push!(subplots, p_leg)

plt_all = plot(subplots..., layout = (4, 4), size = (1350, 1050), margin = 3Plots.mm)
savefig(plt_all, "form_factors_d01.pdf")
savefig(plt_all, "form_factors_d01.png")




function calc_form_factor_d01(row, H::Float64, hd_01::Float64)
    dt_max = Float64(row.dt_max)
    hip_p  = [Float64(row.hip_a), Float64(row.hip_b)]
    b_p    = [Float64(row.b_0),   Float64(row.b_1),   Float64(row.b_2)]
    c2_p   = [Float64(row.c2_1pt_0), Float64(row.c2_1pt_1), Float64(row.c2_1pt_2)]

    dt         = _terminal_d(H, dt_max)
    d01_target = dt + (100.0 * 0.9 * H) / hd_01

    eval_prof(dr_val) = begin
        hw     = clamp(hip_p[1] * (1.0 + H)^hip_p[2] - hip_p[1], 0.01 * H, 0.85 * H)
        H_eff  = max(1.3, H)
        b_exp  = clamp(_plogis(b_p[1]  + b_p[2]  / H_eff    + b_p[3]  * log1p(dr_val)), 0.05, 0.95)
        c2_exp = clamp(_plogis(c2_p[1] + c2_p[2] * log1p(H) + c2_p[3] * log1p(dr_val)), 0.05, 0.95)

        if H <= 1.3
            c0 = dr_val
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
            return (H=H, hw=hw, c0=c0, dw=dw, dt=dt, a=a, b=b_exp, c1=c1, c2=c2_exp)
        else
            dbh_val = max(dt, dr_val - 1.3)
            return _eval_taper_1pt(dbh_val, H, hip_p, b_exp, c2_exp, dt_max)
        end
    end

    dr_lo  = H <= 1.3 ? (dt + 1e-4) : (dt + 1.3 + 1e-4)
    dr_hi  = max(15.0, d01_target * 2.5 + 10.0)
    err_dr(dr_t) = _d_at_h_cm(eval_prof(dr_t), 0.1 * H) - d01_target

    dr_opt = (sign(err_dr(dr_lo)) != sign(err_dr(dr_hi))) ?
             find_zero(err_dr, (dr_lo, dr_hi), Bisection()) : d01_target

    prof_opt = eval_prof(dr_opt)
    v_tot = _vol_cm(prof_opt)
    v_cyl = (pi / 40000.0) * d01_target^2 * H
    return v_tot / v_cyl
end


function calc_form_factor_d01(row, H::Float64, hd_01::Float64)
    dt_max  = Float64(row.dt_max)
    hip_p   = [Float64(row.hip_a), Float64(row.hip_b)]
    b_p     = [Float64(row.b_0),   Float64(row.b_1),   Float64(row.b_2)]
    c2_p    = [Float64(row.c2_1pt_0), Float64(row.c2_1pt_1), Float64(row.c2_1pt_2)]

    dt      = _terminal_d(H, dt_max)
    d01_target = dt + (100.0 * 0.9 * H) / hd_01

    # Hilfsfunktion: erzeugt Profil aus gegebenem dr und gibt d(0.1H) zurück
    eval_prof(dr_val) = begin
        hw = clamp(hip_p[1] * (1.0 + H)^hip_p[2] - hip_p[1], 0.01 * H, 0.85 * H)
        H_eff  = max(1.3, H)
        b_exp  = clamp(_plogis(b_p[1]  + b_p[2]  / H_eff    + b_p[3]  * log1p(dr_val)), 0.05, 0.95)
        c2_exp = clamp(_plogis(c2_p[1] + c2_p[2] * log1p(H) + c2_p[3] * log1p(dr_val)), 0.05, 0.95)
        limit_c0 = 1.8 * dr_val

        if H < 1.3
            c0 = min(dr_val, limit_c0)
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
            return (H=H, hw=hw, c0=c0, dw=dw, dt=dt, a=a, b=b_exp, c1=c1, c2=c2_exp)
        else
            dbh_val = max(0.0, dr_val - 1.3)
            prof = _eval_taper_1pt(dbh_val, H, hip_p, b_exp, c2_exp, dt_max)
            if prof.c0 > limit_c0
                c0 = limit_c0
                c1 = (prof.dw - c0) / (hw^c2_exp)
                prof = (H=H, hw=hw, c0=c0, dw=prof.dw, dt=dt, a=prof.a, b=b_exp, c1=c1, c2=c2_exp)
            end
            return prof
        end
    end

    # Passendes dr suchen, sodass d(0.1H) == d01_target
    err_dr(dr_t) = _d_at_h_cm(eval_prof(dr_t), 0.1 * H) - d01_target
    dr_lo = dt + 1e-4
    dr_hi = max(10.0, d01_target * 2.5 + 5.0)
    dr_opt = (sign(err_dr(dr_lo)) != sign(err_dr(dr_hi))) ?
             find_zero(err_dr, (dr_lo, dr_hi), Bisection()) : d01_target

    prof_opt = eval_prof(dr_opt)
    v_tot = _vol_cm(prof_opt)
    v_cyl = (pi / 40000.0) * d01_target^2 * H
    return v_tot / v_cyl
end



function calc_form_factor_smooth(row, H::Float64, hd_ratio::Float64)
    dt_max = Float64(row.dt_max)
    hip_p  = [Float64(row.hip_a), Float64(row.hip_b)]
    b_p    = [Float64(row.b_0),   Float64(row.b_1),   Float64(row.b_2)]
    c2_p   = [Float64(row.c2_1pt_0), Float64(row.c2_1pt_1), Float64(row.c2_1pt_2)]

    dt = _terminal_d(H, dt_max)
    hw = clamp(hip_p[1] * (1.0 + H)^hip_p[2] - hip_p[1], 0.01 * H, 0.85 * H)

    if H < 1.3
        # Gemeinsamer, stetiger Jungwuchs-Ast bis zur Brusthöhe 1.3 m
        dr  = dt + H
        dbh = 0.0
    else
        # Ab H >= 1.3 m fächern sich alle H/D-Kurven knickfrei aus (1.3, dt) auf!
        dr  = dt + 1.3 + (100.0 * (H - 1.3)) / hd_ratio
        dbh = dr - 1.3
    end

    H_eff  = max(1.3, H)
    b_exp  = clamp(_plogis(b_p[1]  + b_p[2]  / H_eff    + b_p[3]  * log1p(dr)), 0.05, 0.95)
    c2_exp = clamp(_plogis(c2_p[1] + c2_p[2] * log1p(H) + c2_p[3] * log1p(dr)), 0.05, 0.95)
    limit_c0 = 1.8 * dr

    if H < 1.3
        c0 = min(dr, limit_c0)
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
        prof = (H=H, hw=hw, c0=c0, dw=dw, dt=dt, a=a, b=b_exp, c1=c1, c2=c2_exp)
    else
        prof = _eval_taper_1pt(dbh, H, hip_p, b_exp, c2_exp, dt_max)
        if prof.c0 > limit_c0
            c0 = limit_c0
            c1 = (prof.dw - c0) / (hw^c2_exp)
            prof = (H=H, hw=hw, c0=c0, dw=prof.dw, dt=dt, a=prof.a, b=b_exp, c1=c1, c2=c2_exp)
        end
    end

    v_tot = _vol_cm(prof)
    d_01H = _d_at_h_cm(prof, 0.1 * H)
    v_cyl = (pi / 40000.0) * d_01H^2 * H
    return v_tot / v_cyl
end


"""
Experimental-design construction and optimization (C3), on top of the Fisher information of a fitted model.

A design is an allocation of cells to candidate conditions. Each candidate condition c carries a per-cell
information matrix M_c = J_c' J_c / sigma^2 computed from one virtual cell measured on a fixed RPT schedule. The
information of an allocation n = (n_1, ..., n_C) on top of existing data with information M_0 is

    M(n) = M_0 + sum_c n_c M_c,

so every criterion below is a function of the allocation only, and the continuous relaxation over weights
w = n / N on the simplex is smooth. Weights are parameterized by a softmax so the simplex constraint is implicit
and Optim's L-BFGS with ForwardDiff gradients can be used directly; the result is rounded with Pukelsheim's
efficient rounding and polished by one-cell exchange steps.

Criteria (all minimized)
  crit_D(M)           -logdet M                      D-optimality
  crit_A(M)           tr M^-1                        A-optimality
  crit_pi(M, idx)     sum_{i in idx} (M^-1)_ii        parameter-individual (pi-OED; Stroebl Eq. 12, 15, 22)
  bayesian            E_theta[crit] over prior draws (Chaloner & Verdinelli 1995), prior = S1 bootstrap draws
  maximin             max_m crit_m(w) / crit_m(w*_m) over a model family, smoothed by log-sum-exp
  compromise          a fixed fraction of cells reserved for a validation allocation (Lim & Yum 2011 style)
"""
module Designs

using LinearAlgebra, Statistics, Random, ForwardDiff, Optim
using ..CalendarModel
using ..CalendarModel: T_REF, SOC_REF
using ..StroeblModels

export calendar_candidates, cycle_candidates, cell_design_calendar, cell_design_cycle, per_cell_info,
       information, crit_D, crit_A, crit_pi, optimize_weights, optimize_bayesian, optimize_maximin,
       round_design, exchange_improve, predicted_sd, lhs_allocation, allocation_to_design, design_from_allocation,
       rpt_schedule

# ---------------------------------------------------------------- candidate sets

"""Calendar candidates: all (T, SoC) pairs; returns factors (C x 2) and labels."""
function calendar_candidates(; temps=[10.0, 23.0, 45.0], socs=[0.05, 0.2, 0.5, 0.8, 1.0])
    rows = [(T, s) for T in temps for s in socs]
    F = [r[k] for r in rows, k in 1:2]
    labels = [string(Int(r[1])) * "C/" * string(r[2]) for r in rows]
    return F, labels
end

"""Cycle candidates: a grid over (T, SoCmax, Cch, Cdch, DoD) inside the Stroebl ranges; returns factors (C x 5)."""
function cycle_candidates(; temps=[23.0, 35.0, 45.0], socs=[0.2, 0.4, 0.6, 0.8], cchs=[0.05, 0.35, 0.65, 1.0],
                          cdchs=[0.05, 0.7, 1.35, 2.0], dods=[0.2, 0.4, 0.6])
    rows = [(T, s, a, b, d) for T in temps for s in socs for a in cchs for b in cdchs for d in dods]
    F = [r[k] for r in rows, k in 1:5]
    labels = [join(string.(r), "/") for r in rows]
    return F, labels
end

"""
Check-up schedule of the most-measured cell of `D`: [x0, x_1, ..., x_m] where x is time in years (`:t`) or
throughput in EFC (`:efc`). Used as the RPT schedule of virtual cells.
"""
function rpt_schedule(D; time=:t)
    counts = zeros(Int, length(D.cell_ids))
    for c in D.cell counts[c] += 1 end
    c = argmax(counts)
    rows = findall(==(c), D.cell)
    x = getfield(D, time)[rows]
    x0 = getfield(D, time == :t ? :t0 : :efc0)[rows[1]]
    return vcat(x0, sort(x))
end

# ---------------------------------------------------------------- virtual single-cell designs

"""
One virtual calendar cell at (T_degC, soc) with check-ups at `times` (years; the first is the reference t0).
`levels` must match the data design when the per-SoC model is used; for the published model any SoC works.
"""
function cell_design_calendar(T_degC, soc, times; levels=[0.05, 0.2, 0.8, 1.0])
    t = collect(Float64, times[2:end])
    n = length(t)
    s = round(soc; digits=2)
    lvl = s == SOC_REF ? 0 : something(findfirst(==(s), levels), 0)
    # an SoC outside `levels` gets level index 0; the per-level model then treats it as the reference level,
    # while the published models read the continuous SoC from `socv`
    return CalendarModel.Design(zeros(n), t, fill(Float64(times[1]), n), fill(1 / (T_degC + 273.15) - 1 / T_REF, n),
                                fill(lvl, n), ones(Int, n), ones(Int, n), levels, ["virtual"], ["virtual"],
                                fill(Float64(soc), n))
end

"""One virtual cycle cell at factor row [T, SoCmax, Cch, Cdch, DoD] with check-ups at throughputs `efcs`."""
function cell_design_cycle(factors, efcs)
    e = collect(Float64, efcs[2:end])
    n = length(e)
    T, s, a, b, d = factors
    return StroeblModels.CycleDesign(zeros(n), e, fill(Float64(efcs[1]), n), fill(1 / (T + 273.15) - 1 / T_REF, n),
                                     fill(s, n), fill(a, n), fill(b, n), fill(d, n), ones(Int, n), ones(Int, n),
                                     ["virtual"], ["virtual"], reshape(Float64[T, s, a, b, d], 1, 5))
end

"""Per-cell information matrices for every candidate row of `F`; `builder(row, schedule)` makes the virtual cell."""
function per_cell_info(F, builder, schedule, model, theta, sigma2)
    return [CalendarModel.fim(builder(F[c, :], schedule), theta; model=model, sigma2=sigma2) for c in 1:size(F, 1)]
end

information(M0, Ms, n) = M0 + sum(n[c] * Ms[c] for c in eachindex(Ms))

# ---------------------------------------------------------------- criteria

# Plain (non-LAPACK) linear algebra throughout, so that ForwardDiff duals pass through the criteria
sym(M) = (M + M') / 2

function crit_D(M)
    l, s = logabsdet(sym(M))
    return s > 0 ? -l : convert(typeof(l), Inf)
end
crit_A(M) = tr(inv(sym(M)))
crit_pi(M, idx) = (Mi = inv(sym(M)); sum(Mi[i, i] for i in idx))

"""Predicted SD of each parameter from an information matrix."""
predicted_sd(M) = sqrt.(diag(inv(sym(M))))

# ---------------------------------------------------------------- continuous optimization

softmax(a) = (e = exp.(a .- maximum(a)); e ./ sum(e))

# L-BFGS with an explicit ForwardDiff gradient (independent of Optim's autodiff keyword, which changed across versions)
function lbfgs_fd(obj, a0; iters=500, g_abstol=1e-8)
    g!(G, a) = ForwardDiff.gradient!(G, obj, a)
    return optimize(obj, g!, a0, LBFGS(), Optim.Options(iterations=iters, g_abstol=g_abstol))
end

"""
Minimize `crit(M)` over weights on the simplex for N new cells on top of M0.

`fixed` is an optional allocation (cell counts per candidate) that is always included, which is how a
compromise design reserves validation cells. Returns the optimal weights of the free cells and the criterion.
"""
function optimize_weights(Ms, M0, N, crit; fixed=nothing, restarts=5, rng=Xoshiro(1), iters=500)
    C = length(Ms)
    Mfix = fixed === nothing ? M0 : information(M0, Ms, fixed)
    obj(a) = crit(information(Mfix, Ms, N .* softmax(a)))
    best_a, best_v = zeros(C), Inf
    for r in 1:restarts
        a0 = r == 1 ? zeros(C) : randn(rng, C)
        res = lbfgs_fd(obj, a0; iters=iters)
        if Optim.minimum(res) < best_v
            best_a, best_v = Optim.minimizer(res), Optim.minimum(res)
        end
    end
    return softmax(best_a), best_v
end

"""
Bayesian criterion: average of `crit` over prior draws. `Ms_draws[b]` and `M0_draws[b]` are the information
matrices evaluated at prior draw b (e.g. the S1 bootstrap draws).
"""
function optimize_bayesian(Ms_draws, M0_draws, N, crit; restarts=5, iters=500)
    B = length(Ms_draws)
    C = length(Ms_draws[1])
    obj(a) = (w = N .* softmax(a); mean(crit(information(M0_draws[b], Ms_draws[b], w)) for b in 1:B))
    best_a, best_v = zeros(C), Inf
    rng = Xoshiro(1)
    for r in 1:restarts
        a0 = r == 1 ? zeros(C) : randn(rng, C)
        res = lbfgs_fd(obj, a0; iters=iters)
        if Optim.minimum(res) < best_v
            best_a, best_v = Optim.minimizer(res), Optim.minimum(res)
        end
    end
    return softmax(best_a), best_v
end

"""
Maximin-efficiency design over a model family.

`family` is a vector of NamedTuples (Ms, M0, crit, best) where `best` is the criterion value of that model's own
optimal design; the objective is the log-sum-exp (temperature `beta`) of the relative inefficiencies
crit_m(w) / best_m, which approaches the maximum as beta grows. Returns weights and the exact worst-case ratio.
"""
function optimize_maximin(family, N; beta=50.0, restarts=5, iters=500)
    C = length(family[1].Ms)
    function ratios(w)
        [f.crit(information(f.M0, f.Ms, w)) / f.best for f in family]
    end
    function obj(a)
        r = ratios(N .* softmax(a))
        m = maximum(r)
        return m + log(sum(exp.(beta .* (r .- m)))) / beta
    end
    best_a, best_v = zeros(C), Inf
    rng = Xoshiro(1)
    for k in 1:restarts
        a0 = k == 1 ? zeros(C) : randn(rng, C)
        res = lbfgs_fd(obj, a0; iters=iters)
        if Optim.minimum(res) < best_v
            best_a, best_v = Optim.minimizer(res), Optim.minimum(res)
        end
    end
    w = softmax(best_a)
    return w, maximum(ratios(N .* w))
end

# ---------------------------------------------------------------- exact designs

"""Pukelsheim's efficient rounding of weights to N integer cells."""
function round_design(w, N)
    n = floor.(Int, w .* N)
    frac = w .* N .- n
    while sum(n) < N
        c = argmax(frac)
        n[c] += 1
        frac[c] = -1.0
    end
    return n
end

"""Move single cells between candidates while the criterion improves (first-improvement exchange)."""
function exchange_improve(n, Ms, M0, crit; max_passes=50)
    n = copy(n)
    val = crit(information(M0, Ms, n))
    for _ in 1:max_passes
        improved = false
        for from in findall(>(0), n), to in eachindex(n)
            from == to && continue
            n[from] -= 1; n[to] += 1
            v = crit(information(M0, Ms, n))
            if v < val - 1e-12
                val = v; improved = true
            else
                n[from] += 1; n[to] -= 1
            end
        end
        improved || break
    end
    return n, val
end

# ---------------------------------------------------------------- non-optimized designs and realization

"""Latin-hypercube-like allocation of `ncond` conditions, each with `reps` cells, over candidate rows (indices)."""
function lhs_allocation(F, ncond, reps, rng)
    C = size(F, 1)
    k = size(F, 2)
    # stratify on the first factor, then pick uniformly within strata; good enough as a cLH stand-in on a grid
    order = sortperm(F[:, 1])
    picks = Int[]
    for s in 1:ncond
        lo = floor(Int, (s - 1) / ncond * C) + 1
        hi = max(lo, floor(Int, s / ncond * C))
        push!(picks, order[rand(rng, lo:hi)])
    end
    n = zeros(Int, C)
    for c in picks n[c] += reps end
    return n
end

"""
Realize an allocation as a multi-cell design (rows for every cell and check-up) for simulation.

`builder(row, schedule)` makes one virtual cell; cells are numbered consecutively and each candidate row with
n_c > 0 becomes one condition. Works for calendar and cycle designs through `vcat_designs`.
"""
function allocation_to_design(F, n, builder, schedule, vcat_designs)
    parts = []
    cell_no, cond_no = 0, 0
    for c in findall(>(0), n)
        cond_no += 1
        for _ in 1:n[c]
            cell_no += 1
            push!(parts, (builder(F[c, :], schedule), cell_no, cond_no))
        end
    end
    return vcat_designs(parts)
end

"""Concatenate virtual calendar cells into one `CalendarModel.Design` (conditions labeled by their index)."""
function vcat_calendar(parts)
    y = Float64[]; t = Float64[]; t0 = Float64[]; arr = Float64[]; lvl = Int[]; cell = Int[]; cond = Int[]
    socv = Float64[]
    levels = parts[1][1].levels
    for (d, ci, co) in parts
        append!(y, d.y); append!(t, d.t); append!(t0, d.t0); append!(arr, d.arr); append!(lvl, d.lvl)
        append!(socv, d.socv)
        append!(cell, fill(ci, length(d.y))); append!(cond, fill(co, length(d.y)))
    end
    ncell, ncond = maximum(cell), maximum(cond)
    return CalendarModel.Design(y, t, t0, arr, lvl, cell, cond, levels, ["c" * string(i) for i in 1:ncell],
                                ["cond" * string(i) for i in 1:ncond], socv)
end

"""Concatenate virtual cycle cells into one `CycleDesign`."""
function vcat_cycle(parts)
    fields = (y=Float64[], efc=Float64[], efc0=Float64[], arr=Float64[], soc=Float64[], cch=Float64[],
              cdch=Float64[], dod=Float64[])
    cell = Int[]; cond = Int[]; factors = Vector{Vector{Float64}}()
    for (d, ci, co) in parts
        for k in keys(fields) append!(fields[k], getfield(d, k)) end
        append!(cell, fill(ci, length(d.y))); append!(cond, fill(co, length(d.y)))
        length(factors) < co && push!(factors, vec(d.factors[1, :]))
    end
    ncell, ncond = maximum(cell), maximum(cond)
    return StroeblModels.CycleDesign(fields.y, fields.efc, fields.efc0, fields.arr, fields.soc, fields.cch,
                                     fields.cdch, fields.dod, cell, cond, ["c" * string(i) for i in 1:ncell],
                                     ["cond" * string(i) for i in 1:ncond], reduce(vcat, (f' for f in factors)))
end

design_from_allocation(F, n, schedule; kind=:calendar, levels=[0.05, 0.2, 0.8, 1.0]) =
    kind == :calendar ?
        allocation_to_design(F, n, (row, s) -> cell_design_calendar(row[1], row[2], s; levels=levels), schedule, vcat_calendar) :
        allocation_to_design(F, n, cell_design_cycle, schedule, vcat_cycle)

end # module

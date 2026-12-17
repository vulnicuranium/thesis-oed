"""
Published Stroebl et al. (2026) aging models, in the parameterization of their Eqs. (18) and (21), and the
cycle-aging design loader.

Calendar (Eq. 18):  loss = A * exp(-th0 (1/T - 1/T_ref)) * (SoC/SoC_ref)^(1/th1) * (t/t_ref)^th2
Cycle    (Eq. 21):  loss = A * exp(-th0 (1/T - 1/T_ref)) * (SoCmax/SoC_ref)^(1/th1) * (Cch/Cch_ref)^th2
                           * (Cdch/Cdch_ref)^th3 * (DoD/DoD_ref)^th4 * (EFC/EFC_ref)^th5

Two deliberate departures from the paper, both documented in the thesis:
  * The amplitude A is a free parameter (log A) instead of the fixed (1 - EOLC) / t_ref^th2 constant. With A
    free, the published exponents th0 (K), 1/th1, th2, ... are invariant to the reference values, so the choice
    of SoC_ref, Cch_ref, ... below only moves log A. Comparisons with Tables D.2-D.3 are therefore made on the
    exponents, not on A.
  * The SoC exponent is estimated as p1 = 1/th1 (better conditioned near th1 ~ 1); th1 = 1/p1 is reported.
  * Capacity is relative to each cell's first regular check-up (time t0 / throughput EFC0), so the model is
    written for the loss accrued after t0: A g(x) (t^th2 - t0^th2).

Parameter vectors
  calendar:  theta = [logA, th0_K, p1, th2]
  cycle:     theta = [logA, th0_K, p1, th2, th3, th4, th5]
  cycle, reduced (no current-rate terms, Eq. 23):  theta = [logA, th0_K, p1, th4, th5]
"""
module StroeblModels

using DataFrames, Parquet2, LinearAlgebra, Statistics
using ..CalendarModel
using ..CalendarModel: T_REF, SOC_REF, REGULAR, soc, powdiff, entry_capacity

export CycleDesign, load_cycle, fade_cal_pub, fade_cal_pub_q, fade_cal_pub_ea, fade_cyc_pub, fade_cyc_reduced,
       fade_cyc_inter, fade_cyc_saturated, cal_pub_names, cyc_pub_names, cyc_reduced_names, cycle_factors,
       published_D2, published_D3

const CCH_REF = 0.5
const CDCH_REF = 1.0
const DOD_REF = 0.4
const EFC_REF = 1000.0

# ---------------------------------------------------------------- calendar, published form

cal_pub_names() = ["logA", "theta0_K", "p1_invtheta1", "theta2"]

"""Published calendar model on a `CalendarModel.Design` (time in years, t_ref = 1 year)."""
function fade_cal_pub(theta::AbstractVector{T}, D::CalendarModel.Design) where {T}
    s = soc(D)
    out = Vector{T}(undef, length(D.y))
    for i in eachindex(out)
        g = exp(theta[1] - theta[2] * D.arr[i]) * (s[i] / SOC_REF)^theta[3]
        out[i] = g * powdiff(D.t[i], D.t0[i], theta[4])
    end
    return out
end

"""Published calendar model plus a quadratic SoC term exp(q (SoC - 0.5)^2): theta = [logA, th0, p1, th2, q]."""
function fade_cal_pub_q(theta::AbstractVector{T}, D::CalendarModel.Design) where {T}
    s = soc(D)
    out = Vector{T}(undef, length(D.y))
    for i in eachindex(out)
        g = exp(theta[1] - theta[2] * D.arr[i] + theta[5] * (s[i] - SOC_REF)^2) * (s[i] / SOC_REF)^theta[3]
        out[i] = g * powdiff(D.t[i], D.t0[i], theta[4])
    end
    return out
end

"""Published calendar model with SoC-dependent activation energy th0 + gamma (SoC - 0.5): theta = [logA, th0, p1, th2, gamma]."""
function fade_cal_pub_ea(theta::AbstractVector{T}, D::CalendarModel.Design) where {T}
    s = soc(D)
    out = Vector{T}(undef, length(D.y))
    for i in eachindex(out)
        g = exp(theta[1] - (theta[2] + theta[5] * (s[i] - SOC_REF)) * D.arr[i]) * (s[i] / SOC_REF)^theta[3]
        out[i] = g * powdiff(D.t[i], D.t0[i], theta[4])
    end
    return out
end

# ---------------------------------------------------------------- cycle design

"""
Cycle-aging observations in model-ready form. Throughput is in equivalent full cycles (EFC); `efc0` is the EFC at
the cell's first regular check-up. `factors` holds one row per condition: [T_degC, SoCmax, Cch, Cdch, DoD].
"""
struct CycleDesign
    y::Vector{Float64}
    efc::Vector{Float64}
    efc0::Vector{Float64}
    arr::Vector{Float64}          # 1/T - 1/T_ref
    soc::Vector{Float64}
    cch::Vector{Float64}
    cdch::Vector{Float64}
    dod::Vector{Float64}
    cell::Vector{Int}
    cond::Vector{Int}
    cell_ids::Vector{String}
    conds::Vector{String}
    factors::Matrix{Float64}
end

CalendarModel.with_y(D::CycleDesign, y) = CycleDesign(y, D.efc, D.efc0, D.arr, D.soc, D.cch, D.cdch, D.dod,
                                                      D.cell, D.cond, D.cell_ids, D.conds, D.factors)

function CalendarModel.subset_rows(D::CycleDesign, rows)
    CycleDesign(D.y[rows], D.efc[rows], D.efc0[rows], D.arr[rows], D.soc[rows], D.cch[rows], D.cdch[rows],
                D.dod[rows], D.cell[rows], D.cond[rows], D.cell_ids, D.conds, D.factors)
end

"""Factor matrix of the conditions actually present (one row per condition)."""
cycle_factors(D::CycleDesign) = D.factors

"""
Regular check-ups of one cycle arm as a `CycleDesign`.

A condition is a test point (`tp`) within a stage and sampling; its factor values are read from the metadata
columns attached by notebook 03. Rows before or at the first regular check-up are dropped, as in `load_calendar`.
"""
function load_cycle(path; stage=1, sampling="cLH", arms=nothing, min_efc_gain=1.0, reference=:first_cu)
    reference in (:first_cu, :entry) || error("reference must be :first_cu or :entry")
    cap = DataFrame(Parquet2.Dataset(path); copycols=true)
    arms = arms === nothing ? [(stage, sampling)] : arms
    in_arm = [any(a -> cap.stage[i] == a[1] && cap.sampling[i] == a[2], arms) for i in 1:nrow(cap)]
    entry = entry_capacity(cap)
    keep = (cap.type .== "z") .& in_arm .&
           in.(cap.kind, Ref(REGULAR)) .& (cap.n_dis_rows .> 0) .& isfinite.(coalesce.(cap.EFC, NaN))
    d = cap[keep, :]
    d.EFC = Float64.(coalesce.(d.EFC, NaN))
    sort!(d, [:cell_id, :EFC])
    efc = Float64.(d.EFC)
    if reference == :entry
        # capacity relative to the entry test, throughput counted from zero (convention of Stroebl et al. 2026)
        q0 = [get(entry, c, NaN) for c in d.cell_id]
        efc0 = zeros(length(efc))
        use = (efc .> min_efc_gain) .& isfinite.(q0)
    else
        first_idx = Dict{String,Int}()
        for (i, c) in enumerate(d.cell_id)
            haskey(first_idx, c) || (first_idx[c] = i)
        end
        q0 = [d.Q_Ah[first_idx[c]] for c in d.cell_id]
        efc0 = [Float64(d.EFC[first_idx[c]]) for c in d.cell_id]
        use = efc .> efc0 .+ min_efc_gain
    end
    d, q0, efc, efc0 = d[use, :], q0[use], efc[use], efc0[use]

    cond_label = ["s" * string(d.stage[i]) * "_" * string(d.sampling[i]) * "_tp" * lpad(string(d.tp[i]), 2, '0')
                  for i in 1:nrow(d)]
    conds = sort(unique(cond_label))
    cond = [findfirst(==(c), conds) for c in cond_label]
    cell_ids = sort(unique(d.cell_id))
    factors = zeros(length(conds), 5)
    for (i, c) in enumerate(cond)
        factors[c, :] .= (d.amb_temp_tp[i], d.soc_max_tp[i], d.c_ch_tp[i], d.c_dch_tp[i], d.dod_tp[i])
    end
    return CycleDesign(d.Q_Ah ./ q0, efc, efc0, 1 ./ (d.amb_temp_tp .+ 273.15) .- 1 / T_REF,
                       Float64.(d.soc_max_tp), Float64.(d.c_ch_tp), Float64.(d.c_dch_tp), Float64.(d.dod_tp),
                       [searchsortedfirst(cell_ids, c) for c in d.cell_id], cond, cell_ids, conds, factors)
end

# ---------------------------------------------------------------- cycle models

cyc_pub_names() = ["logA", "theta0_K", "p1_invtheta1", "theta2_Cch", "theta3_Cdch", "theta4_DoD", "theta5_EFC"]
cyc_reduced_names() = ["logA", "theta0_K", "p1_invtheta1", "theta4_DoD", "theta5_EFC"]

"""Published cycle model (Eq. 21) with free amplitude; loss accrued after the reference check-up."""
function fade_cyc_pub(theta::AbstractVector{T}, D::CycleDesign) where {T}
    out = Vector{T}(undef, length(D.y))
    z = theta[7]
    for i in eachindex(out)
        g = exp(theta[1] - theta[2] * D.arr[i]) * (D.soc[i] / SOC_REF)^theta[3] * (D.cch[i] / CCH_REF)^theta[4] *
            (D.cdch[i] / CDCH_REF)^theta[5] * (D.dod[i] / DOD_REF)^theta[6]
        out[i] = g * powdiff(D.efc[i] / EFC_REF, D.efc0[i] / EFC_REF, z)
    end
    return out
end

"""Reduced cycle model without current-rate terms (Eq. 23 of Stroebl et al. 2026)."""
function fade_cyc_reduced(theta::AbstractVector{T}, D::CycleDesign) where {T}
    out = Vector{T}(undef, length(D.y))
    z = theta[5]
    for i in eachindex(out)
        g = exp(theta[1] - theta[2] * D.arr[i]) * (D.soc[i] / SOC_REF)^theta[3] * (D.dod[i] / DOD_REF)^theta[4]
        out[i] = g * powdiff(D.efc[i] / EFC_REF, D.efc0[i] / EFC_REF, z)
    end
    return out
end

"""
Published cycle model with a charge-rate x temperature interaction, th0 + th6 log(Cch / Cch_ref) in the Arrhenius
term: theta = [logA, th0, p1, th2, th3, th4, th5, th6]. A member of the maximin model family (C3).
"""
function fade_cyc_inter(theta::AbstractVector{T}, D::CycleDesign) where {T}
    out = Vector{T}(undef, length(D.y))
    z = theta[7]
    for i in eachindex(out)
        lc = log(D.cch[i] / CCH_REF)
        g = exp(theta[1] - (theta[2] + theta[8] * lc) * D.arr[i]) * (D.soc[i] / SOC_REF)^theta[3] *
            (D.cch[i] / CCH_REF)^theta[4] * (D.cdch[i] / CDCH_REF)^theta[5] * (D.dod[i] / DOD_REF)^theta[6]
        out[i] = g * powdiff(D.efc[i] / EFC_REF, D.efc0[i] / EFC_REF, z)
    end
    return out
end

"""Saturated cycle model: one free log rate per condition, shared throughput exponent. theta = [log_k_cond..., z]."""
function fade_cyc_saturated(theta::AbstractVector{T}, D::CycleDesign) where {T}
    z = theta[end]
    return [exp(theta[D.cond[i]]) * powdiff(D.efc[i] / EFC_REF, D.efc0[i] / EFC_REF, z) for i in eachindex(D.y)]
end

# ---------------------------------------------------------------- published values (Stroebl et al. 2026, Appendix D)

"""Table D.2: calendar parameters (theta0 in K, theta1, theta2) and blockwise-bootstrap SDs for Cases 1-3."""
published_D2() = DataFrame(case=[1, 2, 3], data=["S1", "S1+S2a", "S1+S2b"],
                           theta0=[4894.0, 3701.0, 3941.0], sd0=[103.6, 89.01, 63.78],
                           theta1=[0.840, 0.800, 0.820], sd1=[0.025, 0.025, 0.024],
                           theta2=[0.580, 0.610, 0.580], sd2=[0.015, 0.017, 0.012])

"""Table D.3: cycle parameters and blockwise-bootstrap SDs for Cases 1-3."""
published_D3() = DataFrame(case=[1, 2, 3], data=["S1", "S1+S2a", "S1+S2b"],
                           theta0=[1318.0, 1537.0, 1115.0], sd0=[59.42, 62.54, 72.27],
                           theta1=[0.940, 1.230, 0.870], sd1=[0.037, 0.050, 0.043],
                           theta2=[19.05, 9.550, 14.10], sd2=[57.60, 2.099, 38.03],
                           theta3=[-12.81, -21.63, -284.6], sd3=[2.721, 32.51, 399.6],
                           theta4=[2.07, 2.500, 1.500], sd4=[0.090, 0.117, 0.084],
                           theta5=[0.600, 0.520, 0.510], sd5=[0.013, 0.014, 0.008])

end # module

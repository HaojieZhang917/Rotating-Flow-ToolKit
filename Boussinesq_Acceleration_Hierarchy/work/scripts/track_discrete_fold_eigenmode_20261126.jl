#!/usr/bin/env julia

"""
Track the localized discrete saddle-node eigenmode across both sides of:
  1. Traditional Ro = -1.0 Fold 1 (Winf_c1 = -0.5327615, Tw_c1 = 1.04802173)
  2. Consistent Ro = -0.60 Fold (Winf_c = -0.1850831, Tw_c = 1.8208614) for both
     Lopez (2013) and Blackburn (2021) temporal mass matrices,
by maximizing modal overlap (MAC) with the fold nullvector on the near-wall/core nodes,
cleanly separating the discrete bifurcating mode from the far-field continuous spectrum.
"""

using LinearAlgebra
using Printf

const ROOT = normpath(joinpath(@__DIR__, "..", ".."))
include(joinpath(ROOT, "work", "src", "BEKIsothermal.jl"))
include(joinpath(ROOT, "work", "src", "BEKUnifiedPhysics.jl"))
using .BEKIsothermal, .BEKUnifiedPhysics

const OUT = joinpath(ROOT, "work", "results", "three_additions_physics_20261126")

function pick_tracked_mode(spec, ref_vec)
    best_idx = 1
    best_mac = -1.0
    n_ref = norm(ref_vec)
    for k in eachindex(spec.values)
        abs(imag(spec.values[k])) > 1e-5 && continue
        abs(real(spec.values[k])) > 0.25 && continue
        vk = view(spec.vectors, :, k)
        mac = abs(dot(ref_vec, vk)) / (n_ref * max(norm(vk), 1e-30))
        if mac > best_mac
            best_mac = mac
            best_idx = k
        end
    end
    return real(spec.values[best_idx]), best_mac, collect(view(spec.vectors, :, best_idx))
end

function main()
    # 1. Traditional Ro = -1.0 Fold 1 (degree = 140)
    deg = 140
    m_trad = unified_traditional_model()
    curr = solve_unified_isothermal(-1.0; model=m_trad, degree=deg)
    for wt in collect(-0.85:0.05:-0.60)
        curr = solve_unified_fixed_w(wt, curr; tolerance=1e-10)
    end
    sol_fold1 = solve_unified_fixed_w(-0.5327615, curr; tolerance=1e-10)
    sp_f1 = similarity_temporal_spectrum(sol_fold1; mass_model=:lopez)
    # At exact fold, discrete zero mode has |lambda| < 1e-6 and O(1) wall-shear/interior energy
    idx0 = argmin(abs.(sp_f1.values))
    v_ref_trad = real.(sp_f1.vectors[:, idx0])

    w_trad = collect(-0.565:0.0025:-0.500)
    c_scan = curr
    open(joinpath(OUT, "tracked_fold_mode_traditional_ro_m1.csv"), "w") do io
        println(io, "Winf,Tw,lambda_sn,mac")
        for wt in w_trad
            c_scan = solve_unified_fixed_w(wt, c_scan; tolerance=1e-10)
            sp = similarity_temporal_spectrum(c_scan; mass_model=:lopez)
            lam, mac, v_new = pick_tracked_mode(sp, v_ref_trad)
            mac > 0.85 && (v_ref_trad = real.(v_new))
            @printf(io, "%.10f,%.10f,%.10e,%.6f\n", c_scan.Winf, c_scan.Tw, lam, mac)
        end
    end

    # 2. Consistent Ro = -0.60 Fold (degree = 140), Lopez vs Blackburn
    m_cons = unified_consistent_model()
    c0 = solve_unified_isothermal(-0.60; model=m_cons, degree=deg)
    for tw_s in (1.20, 1.40, 1.60)
        c0 = solve_unified_fixed_tw(tw_s, c0; tolerance=1e-10)
    end
    for wt in collect(range(c0.Winf + 0.03, -0.22; length=6))
        c0 = solve_unified_fixed_w(wt, c0; tolerance=1e-10)
    end
    sol_cf = solve_unified_fixed_w(-0.18508314, c0; tolerance=1e-10)
    sp_cf_l = similarity_temporal_spectrum(sol_cf; mass_model=:lopez)
    idx_cf = argmin(abs.(sp_cf_l.values))
    v_ref_lop = real.(sp_cf_l.vectors[:, idx_cf])
    v_ref_blk = copy(v_ref_lop)

    w_cons = collect(-0.215:0.0025:-0.155)
    c_scan2 = c0
    open(joinpath(OUT, "tracked_fold_mode_consistent_ro_m060.csv"), "w") do io
        println(io, "Winf,Hinf,Tw,lambda_lopez,mac_lopez,lambda_blackburn,mac_blackburn")
        for wt in w_cons
            c_scan2 = solve_unified_fixed_w(wt, c_scan2; tolerance=1e-10)
            sp_l = similarity_temporal_spectrum(c_scan2; mass_model=:lopez)
            sp_b = similarity_temporal_spectrum(c_scan2; mass_model=:blackburn)
            lam_l, mac_l, vl = pick_tracked_mode(sp_l, v_ref_lop)
            lam_b, mac_b, vb = pick_tracked_mode(sp_b, v_ref_blk)
            mac_l > 0.85 && (v_ref_lop = real.(vl))
            mac_b > 0.85 && (v_ref_blk = real.(vb))
            @printf(io, "%.10f,%.10f,%.10f,%.10e,%.6f,%.10e,%.6f\n",
                    c_scan2.Winf, c_scan2.Winf / 0.60, c_scan2.Tw, lam_l, mac_l, lam_b, mac_b)
        end
    end
    println("Tracked discrete saddle-node modes written cleanly!")
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && main()

# Bandwidth selection (Calonico, Cattaneo and Titiunik 2014; Calonico, Cattaneo and Farrell 2020),
# as rdrobust 11.1.1 computes it: pilot fits on each side give the MSE-optimal bandwidths of three
# families (one bandwidth for both sides, rd; one for each side, two; one for the sum, sum),
# their combinations, and the coverage-error-optimal versions.

struct Selection
    h::Dict{Symbol,NTuple{2,Float64}}    # each selector's main bandwidth, (left, right)
    b::Dict{Symbol,NTuple{2,Float64}}    # and its bias bandwidth
    masspoints_found::Bool
    M_l::Int                             # distinct values of x on each side
    M_r::Int
end

struct BWOptions
    p::Int
    q::Int
    deriv::Int
    kernel::RDKernel
    vce::RDVariance
    scaleregul::Float64
    masspoints::Symbol
    bwcheck::Int
    bwrestrict::Bool
    covs_drop_coll::Int
end

# One side's pilot fits. All the fits for the variance share the first pilot bandwidth hV, so
# they share one pass of moments, and each (order, derivative) is fitted once.
struct Pilot
    side::Side
    vars::Vector{Int}                    # outcome, treatment (unless the pilots treat the design as sharp), covariates
    dT::Int
    dZ::Int
    hV::Float64
    MV::Moments
    o::BWOptions
    cache::Dict{Tuple{Int,Int},Tuple{Float64,Float64,Vector{Float64}}}
    nnres::Dict{Int,Matrix{Float64}}     # nearest-neighbour residuals by window: they do not depend on the fit
end

function Pilot(s::Side, vars::Vector{Int}, dT::Int, dZ::Int, hV::Float64, o::BWOptions)
    MV = moments(s, o.kernel, hV, 2 * (o.q + 1) + 1, o.q + 1; cross = dZ > 0)
    return Pilot(s, vars, dT, dZ, hV, MV, o, Dict{Tuple{Int,Int},Tuple{Float64,Float64,Vector{Float64}}}(),
                 Dict{Int,Matrix{Float64}}())
end

# The residuals of a pilot fit on rows 1:n.
function pilotresiduals(P::Pilot, n::Int, F::LPFit)
    P.o.vce isa NearestNeighbour || return residuals(P.side, n, P.vars, P.o.vce, F, F, P.o.kernel, F.o + 1)
    return get!(() -> residuals(P.side, n, P.vars, P.o.vce, F, F, P.o.kernel, F.o + 1), P.nnres, n)
end

# The fit at hV of order o for derivative nu (rdrobust_bw, its first half): the variance of the
# nu-th coefficient, the constant of its leading bias, and the weights s that combine outcome,
# treatment and covariates. NaN when the window holds too few distinct values of x.
function variancestep(P::Pilot, o::Int, nu::Int)
    get!(P.cache, (o, nu)) do
        M = P.MV
        distinctvalues(P.side, M.n) < o + 1 && return (NaN, NaN, [1.0])
        F = lpfit(M, o, P.vars; fallback = true)
        s = weightsfor(P, M, F, nu)
        res = pilotresiduals(P, M.n, F)
        Vs = F.invG * meat(P.side, P.o.kernel, P.hV, o, combine(res, s), P.o.vce, F.invG) * F.invG
        V_V = Vs[nu+1, nu+1] / P.hV^(2nu)
        BConst = (F.invG*M.m[o+2:2o+2])[nu+1]
        (V_V, BConst, s)
    end
end

# The weights s of a pilot fit (rdrobust_bw): the covariates' coefficients and, in a fuzzy
# design, the derivative of the ratio of the two jumps.
function weightsfor(P::Pilot, M::Moments, F::LPFit, nu::Int)
    ny = 1 + P.dT
    s = [1.0]
    gamma = zeros(0, 0)
    if P.dZ > 0
        ZWZ, ZWY = covariateparts(M, F, P.vars, ny)
        gamma = covariate_coefficients(ZWZ, ZWY, P.o.covs_drop_coll)
        s = vcat(1.0, -gamma[:, 1])
    end
    P.dT == 0 && return s
    f = factorial(nu)
    colsZ = 3:2+P.dZ
    if P.dZ == 0
        tau_Y = f * coefficient(F, nu, 1)
        tau_T = f * coefficient(F, nu, 2)
        return [1 / tau_T, -(tau_Y / tau_T^2)]
    end
    tau_Y = f * dot(s, [coefficient(F, nu, v) for v in (1, colsZ...)])
    tau_T = f * dot(vcat(1.0, -gamma[:, 2]), [coefficient(F, nu, v) for v in (2, colsZ...)])
    return vcat(1 / tau_T, -(tau_Y / tau_T^2), -(1 / tau_T) .* gamma[:, 1] .+ (tau_Y / tau_T^2) .* gamma[:, 2])
end

# rdrobust_bw(): (V, B, R, rate) for a pilot of order o and derivative nu with the bias fitted
# at h_B by a polynomial of order o_B; NaN where Stata returns missing.
function pilot(P::Pilot, o::Int, nu::Int, o_B::Int, h_B::Float64, scale::Float64)
    undefined = (NaN, NaN, NaN, 1 / (2o + 3))
    V_V, BConst, s = variancestep(P, o, nu)
    isnan(V_V) && return undefined
    (ismiss(h_B) || h_B <= 0) && return undefined
    M = moments(P.side, P.o.kernel, h_B, 2o_B, o_B)
    distinctvalues(P.side, M.n) < o_B + 1 && return undefined
    F = lpfit(M, o_B, P.vars; fallback = true)
    BWreg = 0.0
    if scale > 0
        res = pilotresiduals(P, M.n, F)
        Vs = F.invG * meat(P.side, P.o.kernel, h_B, o_B, combine(res, s), P.o.vce, F.invG) * F.invG
        BWreg = 3 * BConst^2 * Vs[o+2, o+2] / h_B^(2 * (o + 1))
    end
    B = sqrt(2 * (o + 1 - nu)) * BConst * dot(s, [coefficient(F, o + 1, v) for v in eachindex(P.vars)])
    V = (2nu + 1) * P.hV^(2nu + 1) * V_V
    R = scale * (2 * (o + 1 - nu)) * BWreg
    return (V, B, R, 1 / (2o + 3))
end

# The selection (rdrobust.ado, lines 557 to 772; rdbwselect.ado, lines 394 to 743) for the
# families asked for. `sharp` leaves the treatment out of the pilots (perfect compliance on a
# side, or `sharpbw`).
function select_bandwidths(D::RDDesign, o::BWOptions; families::Set{Symbol}, sharp::Bool)
    L, R = D.left, D.right
    BWp = min(D.x_sd, D.x_iq / 1.349)
    range_l = L.a[end]; range_r = R.a[end]
    M_l = distinctvalues(L, length(L)); M_r = distinctvalues(R, length(R))
    bwcheck = o.bwcheck
    found = false
    if o.masspoints in (:check, :adjust) && (1 - M_l / length(L) >= 0.2 || 1 - M_r / length(R) >= 0.2)
        found = true
        @warn "Mass points detected in the running variable." * (o.masspoints === :check ? " Try using masspoints = :adjust." : "")
        o.masspoints === :adjust && bwcheck == 0 && (bwcheck = 10)
    end
    C_c = bwconstant(o.kernel)
    c_bw = C_c * BWp * (o.masspoints === :adjust ? M_l + M_r : D.N)^(-1 / 5)
    bw_max = max(range_l, range_r)
    o.bwrestrict && (c_bw = mmin(c_bw, bw_max))
    bw_min_l = bw_min_r = NaN
    if bwcheck > 0
        bw_min_l = distinctdistance(L, min(bwcheck, M_l)) * (1 + SQRT_EPS)
        bw_min_r = distinctdistance(R, min(bwcheck, M_r)) * (1 + SQRT_EPS)
        c_bw = mmax(c_bw, bw_min_l, bw_min_r)
    end

    nv = 1 + D.dT + D.dZ
    vars = sharp && D.dT == 1 ? [1; 3:nv] : collect(1:nv)
    dT = sharp ? 0 : D.dT
    PL, PR = bothsides(() -> Pilot(L, vars, dT, D.dZ, c_bw, o), () -> Pilot(R, vars, dT, D.dZ, c_bw, o), D.N)
    p, q, deriv, sr = o.p, o.q, o.deriv, o.scaleregul
    undefined = Ref(false)
    # The same pilot on both sides; each side's bias bandwidth may differ.
    function run(ord, nu, o_B, hB_l, hB_r, scale)
        rl, rr = bothsides(() -> pilot(PL, ord, nu, o_B, hB_l, scale), () -> pilot(PR, ord, nu, o_B, hB_r, scale), D.N)
        undefined[] |= any(ismiss, rl[1:3]) || any(ismiss, rr[1:3])
        return rl, rr
    end
    clip(h, lim) = o.bwrestrict ? mmin(h, lim) : h
    rate(C) = C[4]

    # The pilot for the bias bandwidth.
    C_d_l, C_d_r = run(q + 1, q + 1, q + 2, range_l * (1 + SQRT_EPS), range_r * (1 + SQRT_EPS), 0.0)
    poor(C1, C2) = any(v -> v == 0 || ismiss(v), (C1[1], C1[2], C2[1], C2[2])) || ismiss(C1[3]) || ismiss(C2[3])
    poor(C_d_l, C_d_r) && @warn "Not enough variability to compute the preliminary bandwidth. Check for mass points with masspoints = :check."
    C_b_l = C_b_r = C_h_l = C_h_r = (NaN, NaN, NaN, NaN)
    sel = Dict{Symbol,NTuple{4,Float64}}()

    if :two in families
        d_l = clip((C_d_l[1] / C_d_l[2]^2)^rate(C_d_l), range_l)
        d_r = clip((C_d_r[1] / C_d_r[2]^2)^rate(C_d_r), range_r)
        if bwcheck > 0
            d_l = mmax(d_l, bw_min_l); d_r = mmax(d_r, bw_min_r)
        end
        C_b_l, C_b_r = run(q, p + 1, q + 1, d_l, d_r, sr)
        b_l = clip((C_b_l[1] / (C_b_l[2]^2 + sr * C_b_l[3]))^rate(C_b_l), range_l)
        b_r = clip((C_b_r[1] / (C_b_r[2]^2 + sr * C_b_r[3]))^rate(C_b_r), range_r)
        C_h_l, C_h_r = run(p, deriv, q, b_l, b_r, sr)
        h_l = clip((C_h_l[1] / (C_h_l[2]^2 + sr * C_h_l[3]))^rate(C_h_l), range_l)
        h_r = clip((C_h_r[1] / (C_h_r[2]^2 + sr * C_h_r[3]))^rate(C_h_r), range_r)
        sel[:two] = (h_l, h_r, b_l, b_r)
    end
    # The sum and rd families differ only in the sign joining the two sides' biases.
    for (fam, sgn) in ((:sum, 1.0), (:rd, -1.0))
        fam in families || continue
        d = clip(((C_d_l[1] + C_d_r[1]) / (C_d_r[2] + sgn * C_d_l[2])^2)^rate(C_d_l), bw_max)
        bwcheck > 0 && (d = mmax(d, bw_min_l, bw_min_r))
        C_b_l, C_b_r = run(q, p + 1, q + 1, d, d, sr)
        b = clip(((C_b_l[1] + C_b_r[1]) / ((C_b_r[2] + sgn * C_b_l[2])^2 + sr * (C_b_r[3] + C_b_l[3])))^rate(C_b_l), bw_max)
        C_h_l, C_h_r = run(p, deriv, q, b, b, sr)
        h = clip(((C_h_l[1] + C_h_r[1]) / ((C_h_r[2] + sgn * C_h_l[2])^2 + sr * (C_h_r[3] + C_h_l[3])))^rate(C_h_l), bw_max)
        sel[fam] = (h, h, b, b)
    end
    poor(C_b_l, C_b_r) && @warn "Not enough variability to compute the bias bandwidth (b). Check for mass points with masspoints = :check."
    poor(C_h_l, C_h_r) && @warn "Not enough variability to compute the loc. poly. bandwidth (h). Check for mass points with masspoints = :check."
    undefined[] && fail("Not enough variability in the running variable to compute the bandwidth. Check for mass " *
                      "points with masspoints = :check; if the running variable is discrete, an RD design may not " *
                      "be identified at this sample size.")

    # The selectors and their combinations (rdbwselect.ado, lines 636 to 743).
    h = Dict{Symbol,NTuple{2,Float64}}(); b = Dict{Symbol,NTuple{2,Float64}}()
    for (fam, name) in ((:rd, :mserd), (:sum, :msesum), (:two, :msetwo))
        haskey(sel, fam) || continue
        s = sel[fam]
        h[name] = (s[1], s[2]); b[name] = (s[3], s[4])
    end
    if haskey(sel, :rd) && haskey(sel, :sum)
        hc = mmin(h[:mserd][1], h[:msesum][1]); bc = mmin(b[:mserd][1], b[:msesum][1])
        h[:msecomb1] = (hc, hc); b[:msecomb1] = (bc, bc)
        if haskey(sel, :two)
            mid(x, y, z) = sort([x, y, z])[2]
            h[:msecomb2] = (mid(h[:mserd][1], h[:msesum][1], h[:msetwo][1]), mid(h[:mserd][1], h[:msesum][1], h[:msetwo][2]))
            b[:msecomb2] = (mid(b[:mserd][1], b[:msesum][1], b[:msetwo][1]), mid(b[:mserd][1], b[:msesum][1], b[:msetwo][2]))
        end
    end
    cer_h = (D.left.G + D.right.G > 0 ? D.left.G + D.right.G : D.N)^(-(o.p / ((3 + o.p) * (3 + 2 * o.p))))
    for (mse, cer) in ((:mserd, :cerrd), (:msesum, :cersum), (:msetwo, :certwo), (:msecomb1, :cercomb1), (:msecomb2, :cercomb2))
        haskey(h, mse) || continue
        h[cer] = (h[mse][1] * cer_h, h[mse][2] * cer_h)
        b[cer] = b[mse]
    end
    return Selection(h, b, found, M_l, M_r)
end

# The families a selector needs (rdrobust.ado, lines 630, 667 and 689).
function families(bwselect::Symbol)
    f = Set{Symbol}()
    bwselect in (:msetwo, :certwo, :msecomb2, :cercomb2) && push!(f, :two)
    bwselect in (:msesum, :cersum, :msecomb1, :msecomb2, :cercomb1, :cercomb2) && push!(f, :sum)
    bwselect in (:mserd, :cerrd, :msecomb1, :msecomb2, :cercomb1, :cercomb2) && push!(f, :rd)
    return f
end

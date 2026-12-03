# Bandwidth selection: the block rdrobust.ado (lines 557 to 772) and rdbwselect.ado (lines 394
# to 743) share. Pilot fits on each side give the MSE-optimal bandwidths of the three families
# (one common bandwidth, rd; one for each side, two; one for the sum, sum), their
# combinations, and the coverage-error-optimal versions.
# Ported from the Stata package rdrobust 11.1.1 by Calonico, Cattaneo, Farrell and Titiunik (GPL-3).

struct Selection
    h::Dict{Symbol,NTuple{2,Float64}}    # each selector's main bandwidth, (left, right), on x's scale
    b::Dict{Symbol,NTuple{2,Float64}}    # and its bias bandwidth
    masspoints_found::Bool
    M_l::Int                             # distinct values of x on each side
    M_r::Int
    x_sd::Float64                        # the scales x and y were divided by (1 without stdvars)
    y_sd::Float64
end

# The options selection needs.
struct BWOptions
    c::Float64
    p::Int
    q::Int
    deriv::Int
    kernel::Symbol
    vce::VCEChoice
    nnmatch::Int
    scaleregul::Float64
    masspoints::Symbol
    bwcheck::Int
    bwrestrict::Bool
    stdvars::Bool
    covs_drop_coll::Int
end

# The sides of the cutoff as Stata splits them: x < c on the left.
leftrows(x::Vector{Float64}, c::Float64) = findall(<(c), x)
rightrows(x::Vector{Float64}, c::Float64) = findall(>=(c), x)

# Runs the selection on `inp` for the families asked for. `sharp` drops the treatment from the
# pilots (perfect compliance on a side, or `sharpbw`). `x_sd` and `x_iq` are the standard
# deviation and interquartile range of x over the whole sample, as Stata's summarize gives them.
function select_bandwidths(inp::RDInput, o::BWOptions; families::Set{Symbol}, sharp::Bool)
    c0 = o.c
    X = inp.x; Y = inp.y
    N = length(X)
    sorted = sort(X)
    x_sd = sqrt(stata_var(X))
    x_iq = stata_pctile(sorted, 75) - stata_pctile(sorted, 25)
    BWp = min(x_sd, x_iq / 1.349)
    xs = ys = 1.0
    c = c0
    il = leftrows(X, c0); ir = rightrows(X, c0)
    X_l = X[il]; X_r = X[ir]; Y_l = Y[il]; Y_r = Y[ir]
    if o.stdvars
        ys = sqrt(stata_var(Y))
        xs = sqrt(stata_var(X))
        X_l = X_l ./ xs; X_r = X_r ./ xs
        Y_l = Y_l ./ ys; Y_r = Y_r ./ ys
        c = c0 / xs
        BWp = min(1.0, (x_iq / xs) / 1.349)
    end
    range_l = c - minimum(X_l)
    range_r = maximum(X_r) - c

    uniq_l = sort(unique(X_l); rev = true)
    uniq_r = sort(unique(X_r))
    M_l = length(uniq_l); M_r = length(uniq_r)
    M = M_l + M_r
    bwcheck = o.bwcheck
    found = false
    if o.masspoints in (:check, :adjust)
        if 1 - M_l / length(X_l) >= 0.2 || 1 - M_r / length(X_r) >= 0.2
            found = true
            @warn "Mass points detected in the running variable." *
                  (o.masspoints === :check ? " Try using masspoints = :adjust." : "")
            o.masspoints === :adjust && bwcheck == 0 && (bwcheck = 10)
        end
    end

    C_c = kernelconstant(o.kernel)
    c_bw = C_c * BWp * N^(-1 / 5)
    o.masspoints === :adjust && (c_bw = C_c * BWp * M^(-1 / 5))
    bw_max = mmax(range_l, range_r)
    o.bwrestrict && (c_bw = mmin(c_bw, bw_max))
    bw_min_l = bw_min_r = NaN
    if bwcheck > 0
        bw_min_l = abs(uniq_l[min(bwcheck, M_l)] - c) * (1 + SQRT_EPS)
        bw_min_r = abs(uniq_r[min(bwcheck, M_r)] - c) * (1 + SQRT_EPS)
        c_bw = mmax(c_bw, bw_min_l, bw_min_r)
    end

    T = sharp ? Float64[] : inp.t
    side(rows, Xs, Ys) = BWSide(Ys, Xs, isempty(T) ? Float64[] : T[rows], inp.z[rows, :],
                                isempty(inp.cl) ? Int[] : inp.cl[rows], isempty(inp.w) ? Float64[] : inp.w[rows],
                                isempty(inp.dups) ? Int[] : inp.dups[rows], isempty(inp.dupsid) ? Int[] : inp.dupsid[rows])
    L = side(il, X_l, Y_l); R = side(ir, X_r, Y_r)
    set = BWSettings(o.vce.select, o.vce.crmethod, o.nnmatch, o.kernel, o.covs_drop_coll)
    cache_l = Dict{Tuple{Int,Int},Any}(); cache_r = Dict{Tuple{Int,Int},Any}()
    undefined = false
    function pilot(s, cache, ord, nu, o_B, h_B, scale)
        r = rd_bw(s, c, ord, nu, o_B, c_bw, h_B, scale, set, cache)
        undefined |= any(ismiss, r[1:3])
        return r
    end
    p, q, deriv, sr = o.p, o.q, o.deriv, o.scaleregul
    clip(h, lim) = o.bwrestrict ? mmin(h, lim) : h

    # Step 1: the pilot for the bias bandwidth.
    C_d_l = pilot(L, cache_l, q + 1, q + 1, q + 2, range_l * (1 + SQRT_EPS), 0.0)
    C_d_r = pilot(R, cache_r, q + 1, q + 1, q + 2, range_r * (1 + SQRT_EPS), 0.0)
    if any(v -> v == 0 || ismiss(v), (C_d_l[1], C_d_l[2], C_d_r[1], C_d_r[2])) || any(ismiss, (C_d_l[3], C_d_r[3]))
        @warn "Not enough variability to compute the preliminary bandwidth. Consider standardising the running " *
              "variable (stdvars = true, the default), or check for mass points with masspoints = :check."
    end
    C_b_l = C_b_r = C_h_l = C_h_r = (NaN, NaN, NaN, NaN)
    rate(Cv) = Cv[4]
    sel = Dict{Symbol,NTuple{4,Float64}}()       # standardised (h_l, h_r, b_l, b_r) by family

    if :two in families
        d_l = (C_d_l[1] / C_d_l[2]^2)^rate(C_d_l)
        d_r = (C_d_r[1] / C_d_r[2]^2)^rate(C_d_r)
        d_l = clip(d_l, range_l); d_r = clip(d_r, range_r)
        if bwcheck > 0
            d_l = mmax(d_l, bw_min_l); d_r = mmax(d_r, bw_min_r)
        end
        C_b_l = pilot(L, cache_l, q, p + 1, q + 1, d_l, sr)
        b_l = (C_b_l[1] / (C_b_l[2]^2 + sr * C_b_l[3]))^rate(C_b_l)
        C_b_r = pilot(R, cache_r, q, p + 1, q + 1, d_r, sr)
        b_r = (C_b_r[1] / (C_b_r[2]^2 + sr * C_b_r[3]))^rate(C_b_r)
        b_l = clip(b_l, range_l); b_r = clip(b_r, range_r)
        C_h_l = pilot(L, cache_l, p, deriv, q, b_l, sr)
        h_l = (C_h_l[1] / (C_h_l[2]^2 + sr * C_h_l[3]))^rate(C_h_l)
        C_h_r = pilot(R, cache_r, p, deriv, q, b_r, sr)
        h_r = (C_h_r[1] / (C_h_r[2]^2 + sr * C_h_r[3]))^rate(C_h_r)
        h_l = clip(h_l, range_l); h_r = clip(h_r, range_r)
        sel[:two] = (h_l, h_r, b_l, b_r)
    end
    if :sum in families
        d = ((C_d_l[1] + C_d_r[1]) / (C_d_r[2] + C_d_l[2])^2)^rate(C_d_l)
        d = clip(d, bw_max)
        bwcheck > 0 && (d = mmax(d, bw_min_l, bw_min_r))
        C_b_l = pilot(L, cache_l, q, p + 1, q + 1, d, sr)
        C_b_r = pilot(R, cache_r, q, p + 1, q + 1, d, sr)
        b = ((C_b_l[1] + C_b_r[1]) / ((C_b_r[2] + C_b_l[2])^2 + sr * (C_b_r[3] + C_b_l[3])))^rate(C_b_l)
        b = clip(b, bw_max)
        C_h_l = pilot(L, cache_l, p, deriv, q, b, sr)
        C_h_r = pilot(R, cache_r, p, deriv, q, b, sr)
        h = ((C_h_l[1] + C_h_r[1]) / ((C_h_r[2] + C_h_l[2])^2 + sr * (C_h_r[3] + C_h_l[3])))^rate(C_h_l)
        h = clip(h, bw_max)
        sel[:sum] = (h, h, b, b)
    end
    if :rd in families
        d = ((C_d_l[1] + C_d_r[1]) / (C_d_r[2] - C_d_l[2])^2)^rate(C_d_l)
        d = clip(d, bw_max)
        bwcheck > 0 && (d = mmax(d, bw_min_l, bw_min_r))
        C_b_l = pilot(L, cache_l, q, p + 1, q + 1, d, sr)
        C_b_r = pilot(R, cache_r, q, p + 1, q + 1, d, sr)
        b = ((C_b_l[1] + C_b_r[1]) / ((C_b_r[2] - C_b_l[2])^2 + sr * (C_b_r[3] + C_b_l[3])))^rate(C_b_l)
        b = clip(b, bw_max)
        C_h_l = pilot(L, cache_l, p, deriv, q, b, sr)
        C_h_r = pilot(R, cache_r, p, deriv, q, b, sr)
        h = ((C_h_l[1] + C_h_r[1]) / ((C_h_r[2] - C_h_l[2])^2 + sr * (C_h_r[3] + C_h_l[3])))^rate(C_h_l)
        h = clip(h, bw_max)
        sel[:rd] = (h, h, b, b)
    end
    poor(C1, C2) = any(v -> v == 0 || ismiss(v), (C1[1], C1[2], C2[1], C2[2])) || ismiss(C1[3]) || ismiss(C2[3])
    poor(C_b_l, C_b_r) && @warn "Not enough variability to compute the bias bandwidth (b). Consider standardising " *
        "the running variable (stdvars = true, the default), or check for mass points with masspoints = :check."
    poor(C_h_l, C_h_r) && @warn "Not enough variability to compute the loc. poly. bandwidth (h). Consider " *
        "standardising the running variable (stdvars = true, the default), or check for mass points with masspoints = :check."
    undefined && fail("Not enough variability in the running variable to compute the bandwidth. Check for mass " *
                      "points with masspoints = :check; if the running variable is discrete, an RD design may not " *
                      "be identified at this sample size.")

    # Back to x's scale, and the combinations (rdbwselect.ado, lines 636 to 743).
    h = Dict{Symbol,NTuple{2,Float64}}(); b = Dict{Symbol,NTuple{2,Float64}}()
    if haskey(sel, :rd)
        s = sel[:rd]; h[:mserd] = (xs * s[1], xs * s[2]); b[:mserd] = (xs * s[3], xs * s[4])
    end
    if haskey(sel, :sum)
        s = sel[:sum]; h[:msesum] = (xs * s[1], xs * s[2]); b[:msesum] = (xs * s[3], xs * s[4])
    end
    if haskey(sel, :two)
        s = sel[:two]; h[:msetwo] = (xs * s[1], xs * s[2]); b[:msetwo] = (xs * s[3], xs * s[4])
    end
    if haskey(sel, :rd) && haskey(sel, :sum)
        h[:msecomb1] = (mmin(h[:mserd][1], h[:msesum][1]), mmin(h[:mserd][1], h[:msesum][1]))
        b[:msecomb1] = (mmin(b[:mserd][1], b[:msesum][1]), mmin(b[:mserd][1], b[:msesum][1]))
        if haskey(sel, :two)
            mid(a, bb, cc) = sort([a, bb, cc])[2]
            h[:msecomb2] = (mid(h[:mserd][1], h[:msesum][1], h[:msetwo][1]), mid(h[:mserd][1], h[:msesum][1], h[:msetwo][2]))
            b[:msecomb2] = (mid(b[:mserd][1], b[:msesum][1], b[:msetwo][1]), mid(b[:mserd][1], b[:msesum][1], b[:msetwo][2]))
        end
    end
    groups = isempty(inp.cl) ? 0 : length(unique(inp.cl[il])) + length(unique(inp.cl[ir]))
    cer_h = (isempty(inp.cl) ? N : groups)^(-(o.p / ((3 + o.p) * (3 + 2 * o.p))))
    for (mse, cer) in ((:mserd, :cerrd), (:msesum, :cersum), (:msetwo, :certwo), (:msecomb1, :cercomb1), (:msecomb2, :cercomb2))
        haskey(h, mse) || continue
        h[cer] = (h[mse][1] * cer_h, h[mse][2] * cer_h)
        b[cer] = b[mse]
    end
    return Selection(h, b, found, M_l, M_r, xs, ys)
end

# The families a selector needs (rdrobust.ado, lines 630, 667 and 689).
function families(bwselect::Symbol)
    f = Set{Symbol}()
    bwselect in (:msetwo, :certwo, :msecomb2, :cercomb2) && push!(f, :two)
    bwselect in (:msesum, :cersum, :msecomb1, :msecomb2, :cercomb1, :cercomb2) && push!(f, :sum)
    bwselect in (:mserd, :cerrd, :msecomb1, :msecomb2, :cercomb1, :cercomb2) && push!(f, :rd)
    return f
end

# The manipulation-test plot, ported from the plot and histogram sections of rddensity.ado
# (rddensity 3.0, by Matias D. Cattaneo, Michael Jansson and Xinwei Ma, free software under the
# GNU General Public License, version 3, as is this port).

"""
    RDDensityPlot

Result of [`rdplotdensity`](@ref): the density estimates on each side of the cutoff with their
confidence intervals, as the variables Stata's `genvars()` option creates. It is a Tables.jl
table with the columns `grid`, `bw`, `f` (the estimate), `cil` and `cir` (the interval, robust
bias-corrected when `q > p`) and `group` (1 at and above the cutoff, 0 below); `hist` holds the
histogram, a named tuple of vectors `width`, `center`, `height`, `group`, `endl` and `endr`
(`nothing` with `histogram = false`). `plot(pl)` draws it with Plots.jl.
"""
struct RDDensityPlot
    grid::Vector{Float64}
    bw::Vector{Float64}
    f::Vector{Float64}
    cil::Vector{Float64}
    cir::Vector{Float64}
    group::Vector{Int}
    hist::Union{Nothing,NamedTuple}
    c::Float64
    level::Float64
    runningvar::String
end

Tables.istable(::Type{RDDensityPlot}) = true
Tables.columnaccess(::Type{RDDensityPlot}) = true
Tables.columns(pl::RDDensityPlot) =
    (grid = pl.grid, bw = pl.bw, f = pl.f, cil = pl.cil, cir = pl.cir, group = pl.group)

"""
    rdplotdensity(r::RDDensity; kw...)

The density of the running variable on each side of the cutoff, estimated by
[`lpdensity`](@ref) at a grid of points with the bandwidths and orders of the test `r`, with
confidence intervals and a histogram: what Stata's `rddensity, plot` draws. Returns an
[`RDDensityPlot`](@ref); `plot(pl)` draws it, as does `plot(r)` with the defaults. At a grid
point with too few distinct values within the bandwidth for a fit (the grid follows
`plot_range`, and may end where the observations are few) the estimate or its interval is NaN,
and a warning names the point.

Keywords, as Stata's options:

- `plot_range`: the `(left, right)` ends of the grid, by default three bandwidths from the
  cutoff within the range of the data; `plot_n = 10` points on each side (a number or a pair);
  `plot_grid = :es` (evenly spaced) or `:qs` (at evenly spaced quantiles);
- `plot_bwselect`: choose the bandwidth at each point with [`lpbwdensity`](@ref) (`:mse_dpi`,
  `:imse_dpi`, `:mse_rot`, `:imse_rot`) instead of using the test's;
- `level = 95`; `plot_ciuniform = false`, a uniform band, simulated from `plot_cisimul = 2000`
  draws of `rng`;
- `histogram = true`, `hist_range` (as `plot_range`), `hist_n` (bars on each side, by default
  the smaller of the square root and ten times the log10 of the observations in the range) and
  `hist_width` (used when `hist_n` is not given).

In `plot`, the attributes `citype = :region` (`:line`, `:ebar`, `:all`, `:none`), `estype =
:line` (`:point`, `:both`, `:none`) and `histogram = true` choose what is drawn.
"""
function rdplotdensity(r::RDDensity; plot_range = nothing, plot_n = 10, plot_grid = :es,
                       plot_bwselect = nothing, plot_ciuniform::Bool = false,
                       plot_cisimul::Integer = 2000, level::Real = 95, histogram::Bool = true,
                       hist_range = nothing, hist_n = nothing, hist_width = nothing,
                       rng::AbstractRNG = Random.default_rng())
    x, c, prec = r.x, r.c, r.precision
    r.q > 7 && fail("q(): has to be integer between $(r.p) and 7 for lpdensity, which draws the plot")
    range_l, range_r = plot_ends(r, plot_range, "plot_range()")
    n_l, n_r = counts_pair(plot_n, "plot_n()")
    plot_grid = option_symbol(plot_grid)
    plot_grid in (:es, :qs) || fail("plot_grid() incorrectly specified.")
    0 < level < 100 || fail("level(): incorrectly specified")
    if plot_bwselect !== nothing
        plot_bwselect = option_symbol(plot_bwselect)
        plot_bwselect in LP_BWSELECT || fail("bwselect(): incorrectly specified: options(mse-dpi, imse-dpi, mse-rot, imse-rot)")
    end

    # The grid (ado lines 971-997): the cutoff ends both sides.
    if plot_grid === :es
        grid = [mata_rangen(range_l, c - (c - range_l) / (n_l - 1), n_l - 1); c; c;
                mata_rangen(c + (range_r - c) / (n_r - 1), range_r, n_r - 1)]
    else
        t1, t2, t3 = ((searchsortedlast(x, e; lt = <)) / length(x) for e in (range_l, c, range_r))
        grid = [mata_rangen(t1, t2 - (t2 - t1) / (n_l - 1), n_l - 1); t2; t2;
                mata_rangen(t2 + (t3 - t2) / (n_r - 1), t3, n_r - 1)]
        grid = [mata_quantile(x, g) for g in grid]
        grid[n_l] = c
        grid[n_l+1] = c
    end
    grid = stata_store(grid, prec)
    bw = stata_store([fill(r.h_l, n_l); fill(r.h_r, n_r)], prec)

    # lpdensity on each side (ado lines 1000-1094), scaled by the share of the observations.
    N = r.N_l + r.N_r
    Nl = count(<(c), x)
    sides = ((x[1:Nl], 1:n_l, stata_macro(r.N_l / (N - 1))),
             (x[Nl+1:end], n_l+1:n_l+n_r, stata_macro(r.N_r / (N - 1))))
    f, cil, cir = similar(grid), similar(grid), similar(grid)
    for (data, rows, scale) in sides
        ones_ = ones(length(data))
        L = LPSample(data, ones_, ones_, r.masspoints)
        if plot_bwselect !== nothing
            bw[rows] = stata_store(lp_bandwidths(L, grid[rows], r.p, 1, plot_bwselect, r.kernel, true,
                                                 r.regularize, r.nlocalmin, r.nuniquemin), prec)
        end
        res = lpdensity_fn(L, grid[rows], bw[rows], r.p, r.q, 1, r.kernel, scale, 1 - level / 100,
                           plot_ciuniform, Int(plot_cisimul), rng, false)
        bw[rows] = stata_store(res[:, 2], prec)
        f[rows] = stata_store(res[:, 4], prec)
        cil[rows] = stata_store(res[:, 8], prec)
        cir[rows] = stata_store(res[:, 9], prec)
    end
    group = [zeros(Int, n_l); ones(Int, n_r)]
    hist = histogram ? density_histogram(r, hist_range, hist_n, hist_width) : nothing
    return RDDensityPlot(grid, bw, f, cil, cir, group, hist, c, Float64(level), r.runningvar)
end

# The observations of the sorted x with a <= x < b, or a <= x <= b.
nbetween(x::Vector{Float64}, a::Real, b::Real, closed::Bool) =
    (closed ? searchsortedlast(x, b; lt = <) : searchsortedfirst(x, b; lt = <) - 1) - (searchsortedfirst(x, a; lt = <) - 1)

# plot_range() and hist_range(): as given, or three bandwidths from the cutoff within the data.
function plot_ends(r::RDDensity, given, name)
    if given === nothing
        lo, hi = extrema(r.x)
        return (stata_macro(r.c - 3 * r.h_l < lo ? lo : r.c - 3 * r.h_l),
                stata_macro(r.c + 3 * r.h_r > hi ? hi : r.c + 3 * r.h_r))
    end
    (given isa Union{Tuple,AbstractVector} && length(given) == 2) || fail("$name takes two inputs.")
    all(v -> v isa Real && isfinite(v), given) || fail("$name: incorrectly specified (should be two finite numbers)")
    return Float64(given[1]), Float64(given[2])
end

# plot_n() and hist_n(): a positive integer or a pair of them.
function counts_pair(n, name)
    l, r = option_pair(n, name)
    (l <= 0 || r <= 0 || !isinteger(l) || !isinteger(r)) &&
        fail("$name: incorrectly specified (should be positive integers)")
    return Int(l), Int(r)
end

# The histogram section of rddensity.ado (lines 1115-1285).
function density_histogram(r::RDDensity, hist_range, hist_n, hist_width)
    x, c, prec = r.x, r.c, r.precision
    range_l, range_r = plot_ends(r, hist_range, "hist_range()")
    (range_l < c < range_r) || fail("hist_range(): incorrectly specified (the cutoff should lie within the range)")
    if hist_n !== nothing
        n_l, n_r = counts_pair(hist_n, "hist_n()")
    elseif hist_width === nothing
        # Stata's rule gives a side with fewer than two observations no bar at all, and its Mata
        # code then stops on vectors of different lengths; here the error says why.
        n_l, n_r = map((nbetween(x, range_l, c, false), nbetween(x, c, range_r, true))) do m
            m >= 2 ? ceil(Int, min(sqrt(m), 10 * log(m) / log(10))) : 0
        end
        n_l > 0 || fail("hist_range(): fewer than two observations lie between its left end and the cutoff; " *
                        "widen it, or set hist_n() or hist_width()")
        n_r > 0 || fail("hist_range(): fewer than two observations lie between the cutoff and its right end; " *
                        "widen it, or set hist_n() or hist_width()")
    end
    if hist_width === nothing || hist_n !== nothing
        width_l = stata_macro((c - range_l) / n_l)
        width_r = stata_macro((range_r - c) / n_r)
    else
        width_l, width_r = option_pair(hist_width, "hist_width()")
        (width_l <= 0 || width_r <= 0) && fail("hist_width(): incorrectly specified (should be positive numbers)")
        n_l = ceil(Int, (c - range_l) / width_l)
        n_r = ceil(Int, (range_r - c) / width_r)
    end

    kl, kr = n_l:-1:1, 1:n_r
    width = [fill(width_l, n_l); fill(width_r, n_r)]
    center = [c .- (kl .- 0.5) .* width_l; c .+ (kr .- 0.5) .* width_r]
    endl = [c .- kl .* width_l; c .+ (kr .- 1) .* width_r]
    endr = [c .- (kl .- 1) .* width_l; c .+ kr .* width_r]
    N = r.N_l + r.N_r
    height = [nbetween(x, endl[j], endr[j], false) / N / width[j] for j in eachindex(width)]
    group = [zeros(Int, n_l); ones(Int, n_r)]
    return (width = stata_store(width, prec), center = stata_store(center, prec), height = stata_store(height, prec),
            group = group, endl = stata_store(endl, prec), endr = stata_store(endr, prec))
end

# `plot(pl)`: Stata's figure, the histogram, the confidence regions and the estimates, red below
# the cutoff and blue above.
@recipe function f(pl::RDDensityPlot; citype = :region, estype = :line, histogram = true)
    legend --> false
    title --> "Manipulation Testing Plot"
    xguide --> pl.runningvar
    sides = ((0, :red), (1, :blue))
    if histogram && pl.hist !== nothing
        for (side, colour) in sides
            rows = findall(==(side), pl.hist.group)
            @series begin
                seriestype := :bar
                bar_width := pl.hist.width[rows]
                fillcolor --> colour
                fillalpha --> 0.2
                linewidth --> 0
                label := ""
                pl.hist.center[rows], pl.hist.height[rows]
            end
        end
    end
    for (side, colour) in sides
        rows = findall(==(side), pl.group)
        x, est, lo, hi = pl.grid[rows], pl.f[rows], pl.cil[rows], pl.cir[rows]
        if citype in (:region, :all)
            @series begin
                seriestype := :path
                fillrange := lo
                fillcolor --> colour
                fillalpha --> 0.3
                linealpha := 0
                label := ""
                x, hi
            end
        end
        if citype in (:line, :all)
            for bound in (lo, hi)
                @series begin
                    seriestype := :path
                    linecolor --> colour
                    linealpha --> 0.7
                    label := ""
                    x, bound
                end
            end
        end
        if citype in (:ebar, :all)
            @series begin
                seriestype := :scatter
                markeralpha := 0
                yerror := (est .- lo, hi .- est)
                markerstrokecolor --> colour
                label := ""
                x, est
            end
        end
        if estype in (:line, :both)
            @series begin
                seriestype := :path
                linecolor --> colour
                label := ""
                x, est
            end
        end
        if estype in (:point, :both)
            @series begin
                seriestype := :scatter
                markercolor --> colour
                label := ""
                x, est
            end
        end
    end
    @series begin
        seriestype := :vline
        linecolor --> :black
        label := ""
        [pl.c]
    end
end

# `plot(r)` with the defaults of rdplotdensity.
@recipe f(r::RDDensity) = rdplotdensity(r)

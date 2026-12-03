# Ported from binsreg 2.2 (Cattaneo, Crump, Farrell and Feng), the display sections of
# binsregselect.ado, binsreg.ado, binstest.ado and binspwc.ado. GNU General Public License,
# version 3.
#
# The tables Stata prints, and the binscatter plot as a Plots.jl recipe.

# Stata's %7.0f and %7.3f, with "." for a missing value.
f0(v) = ismissing(v) || (v isa AbstractFloat && isnan(v)) ? @sprintf("%7s", ".") : @sprintf("%7.0f", v)
f3(v) = ismissing(v) || (v isa AbstractFloat && isnan(v)) ? @sprintf("%7s", ".") : @sprintf("%7.3f", v)
hline(n) = "-"^n

function Base.show(io::IO, ::MIME"text/plain", r::BinsregSelect)
    println(io, "Bin selection for binscatter estimates")
    println(io, "Method: ", r.method)
    println(io, "Position: ", r.placement)
    println(io)
    row(label, v) = println(io, lpad(label, 27), " | ", f0(v))
    println(io, hline(28), "+", hline(10))
    row("# of observations", r.N)
    row("# of distinct values", r.Ndist)
    row("# of clusters", r.Nclust)
    row("eff. sample size", r.useeffn === nothing ? r.eN : r.useeffn)
    println(io, hline(28), "+", hline(10))
    df(p, s, J) = ismissing(J) ? missing : (p - s + 1) * (J - 1) + p + 1
    if r.selectJ
        row("Degree of polynomial", r.m_p[1])
        row("# of smoothness constraint", r.m_s[1])
        println(io, hline(28), "+", hline(10))
        println(io)
        println(io, hline(14), "+", hline(12), "+", hline(10), "+", hline(14), "+", hline(14))
        println(io, lpad("method", 13), " | ", " # of bins ", "|", lpad("df", 9), " |", " imse, bias^2 |", "   imse, var.")
        println(io, hline(14), "+", hline(12), "+", hline(10), "+", hline(14), "+", hline(14))
        p, s = r.m_p[1], r.m_s[1]
        for (nm, J, b, v) in (("ROT-POLY", r.nbinsrot_poly, r.imse_bsq_rot, r.imse_var_rot),
                              ("ROT-REGUL", r.nbinsrot_regul, NaN, NaN), ("ROT-UKNOT", r.nbinsrot_uknot, NaN, NaN),
                              ("DPI", r.nbinsdpi, r.imse_bsq_dpi, r.imse_var_dpi), ("DPI-UKNOT", r.nbinsdpi_uknot, NaN, NaN))
            println(io, lpad(nm, 13), " | ", f0(J), "    |", f0(df(p, s, J)), "   |  ", f3(b), "     |  ", f3(v))
        end
        println(io, hline(14), "+", hline(12), "+", hline(10), "+", hline(14), "+", hline(14))
        print(io, "df: degrees of freedom.")
    else
        row("# of bins", r.nbins)
        println(io, hline(28), "+", hline(10))
        println(io)
        println(io, hline(14), "+", hline(8), "+", hline(7), "+", hline(7), "+", hline(15), "+", hline(14))
        println(io, lpad("method", 13), " |    p   |   s   |   df  |  imse, bias^2 |   imse, var.")
        println(io, hline(14), "+", hline(8), "+", hline(7), "+", hline(7), "+", hline(15), "+", hline(14))
        for (nm, p, s, b, v) in (("ROT-POLY", r.prot_poly, r.srot_poly, r.imse_bsq_rot, r.imse_var_rot),
                                 ("ROT-REGUL", r.prot_regul, r.srot_regul, NaN, NaN),
                                 ("ROT-UKNOT", r.prot_uknot, r.srot_uknot, NaN, NaN),
                                 ("DPI", r.pdpi, r.sdpi, r.imse_bsq_dpi, r.imse_var_dpi),
                                 ("DPI-UKNOT", r.pdpi_uknot, r.sdpi_uknot, NaN, NaN))
            println(io, lpad(nm, 13), " | ", @sprintf("%4s", p), "   | ", @sprintf("%4s", s), "  |",
                    @sprintf("%5s", df(p, s, r.nbins)), "  |  ", f3(b), "      |  ", f3(v))
        end
        println(io, hline(14), "+", hline(8), "+", hline(7), "+", hline(7), "+", hline(15), "+", hline(14))
        print(io, "p: degree of polynomial. s: # of smoothness constraints. df: degrees of freedom.")
    end
end

# The lines above the table: binsreg's title here, binsglm's in glm.jl.
showtitle(io::IO, ::Binsreg) = println(io, "Binscatter plot")

function Base.show(io::IO, ::MIME"text/plain", r::Binscatter)
    showtitle(io, r)
    println(io, "Bin selection method: ", r.selectmethod)
    println(io, "Placement: ", r.placement)
    print(io, "Derivative: ", r.deriv)
    for (gi, g) in enumerate(r.groups)
        println(io)
        r.byname === nothing || (println(io); print(io, "Group: ", r.byname, " = ", g.value))
        println(io)
        row(label, v; left = true) = println(io, left ? rpad(label, 29) : lpad(label, 29), " | ", v)
        println(io, hline(30), "+", hline(15))
        row("# of observations", f0(g.N))
        row("# of distinct values", f0(g.Ndist))
        row("# of clusters", f0(g.Nclust))
        println(io, hline(30), "+", hline(15))
        row("Bin/Degree selection:", "")
        p, s = r.selection === :P ? (r.binsp, r.binss) : (g.dots_p, g.dots_s)
        row("Degree of polynomial", f0(p); left = false)
        row("# of smoothness constraints", f0(s); left = false)
        row("# of bins", f0(g.nbins); left = false)
        if r.selectmethod != "User-specified"
            b, v = isnan(g.imse_bsq_dpi) ? (g.imse_bsq_rot, g.imse_var_rot) : (g.imse_bsq_dpi, g.imse_var_dpi)
            row("imse, bias^2", f3(b); left = false)
            row("imse, var.", f3(v); left = false)
        end
        println(io, hline(30), "+", hline(15))
        println(io)
        println(io, hline(9), "+", hline(30))
        println(io, " "^9, "|", " "^6, "p", " "^7, "s", " "^7, "df")
        println(io, hline(9), "+", hline(30))
        line(nm, p, s) = println(io, rpad(" " * nm, 9), "|", " "^6, rpad(string(p), 8), rpad(string(s), 8),
                                 (p - s + 1) * (g.nbins - 1) + p + 1)
        g.dots === nothing || line("dots", g.dots_p, g.dots_s)
        g.line === nothing || line("line", g.line_p, g.line_s)
        g.ci === nothing || line("CI", g.ci_p, g.ci_s)
        g.cb === nothing || line("CB", g.cb_p, g.cb_s)
        g.poly === nothing || println(io, rpad(" polyreg", 9), "|", " "^6, rpad(string(g.polyreg), 8), rpad("NA", 8), g.polyreg + 1)
        print(io, hline(9), "+", hline(30))
    end
end

function Base.show(io::IO, ::MIME"text/plain", r::Binstest)
    println(io, "Hypothesis tests based on binscatter estimates")
    println(io, "Estimation method: reg")
    println(io, "Bin selection method: ", r.selectmethod)
    println(io, "Placement: ", r.placement)
    println(io, "Derivative: ", r.deriv)
    println(io)
    row(label, v; left = true) = println(io, left ? rpad(label, 29) : lpad(label, 29), " | ", v)
    println(io, hline(30), "+", hline(15))
    row("# of observations", f0(r.N))
    row("# of distinct values", f0(r.Ndist))
    row("# of clusters", f0(r.Nclust))
    println(io, hline(30), "+", hline(15))
    row("Bin/Degree selection:", "")
    row("Degree of polynomial", f0(r.p); left = false)
    row("# of smoothness constraints", f0(r.s); left = false)
    row("# of bins", f0(r.nbins); left = false)
    print(io, hline(30), "+", hline(15))
    norm = isinf(r.lp) ? "sup |T|" : "L$(r.lp) of T"
    function table(h0, statname, labels, stats, pvals)
        println(io); println(io)
        println(io, hline(19), "+", hline(30))
        println(io, rpad(h0, 19), "| ", rpad(statname, 18), "p value")
        println(io, hline(19), "+", hline(30))
        for (l, st, pv) in zip(labels, stats, pvals)
            println(io, rpad(string(l), 19), "| ", rpad(f3(st), 18), f3(pv))
        end
        print(io, hline(19), "+", hline(30))
    end
    if !ismissing(r.testshape_p)
        println(io); println(io)
        print(io, "Shape Restriction Tests:\nDegree: ", r.testshape_p, "    # of smoothness constraints: ", r.testshape_s)
        isempty(r.testvalueL) || table("H0: sup mu <=", "sup T", r.testvalueL, r.stat_shapeL, r.pval_shapeL)
        isempty(r.testvalueR) || table("H0: inf mu >=", "inf T", r.testvalueR, r.stat_shapeR, r.pval_shapeR)
        isempty(r.testvalue2) || table("H0: mu =", norm, r.testvalue2, r.stat_shape2, r.pval_shape2)
    end
    if !ismissing(r.testmodel_p)
        println(io); println(io)
        print(io, "Model specification Tests:\nDegree: ", r.testmodel_p, "    # of smoothness constraints: ", r.testmodel_s)
        ismissing(r.testpolyp) || table("H0: mu =", norm, ["poly. degree  $(r.testpolyp)"], [r.stat_poly], [r.pval_poly])
        isempty(r.testvarlist) || table("H0: mu =", norm, r.testvarlist, r.stat_model, r.pval_model)
    end
end

function Base.show(io::IO, ::MIME"text/plain", r::Binspwc)
    println(io, "Pairwise group comparison based on binscatter estimates")
    println(io, "Estimation method: reg")
    println(io, "Derivative: ", r.deriv)
    println(io, "Group variable: ", r.byname)
    println(io, "Bin/Degree selection method: ", r.selectmethod)
    print(io, "Placement: ", r.placement)
    for i in axes(r.stat, 1)
        g1, g2 = Int(r.stat[i, 2]), Int(r.stat[i, 3])
        n1, n2 = string(r.byvalue[g1]), string(r.byvalue[g2])
        println(io); println(io)
        println(io, "Group ", n1, " vs. Group ", n2)
        println(io, hline(30), "+", hline(10), "+", hline(10))
        println(io, rpad("Group " * r.byname * "=", 30), "|", lpad(n1, 9), " |", lpad(n2, 9))
        println(io, hline(30), "+", hline(10), "+", hline(10))
        row(label, a, b) = println(io, rpad(label, 30), "| ", a, "  | ", b)
        row("# of observations", f0(r.N_by[g1]), f0(r.N_by[g2]))
        row("# of distinct values", f0(r.Ndist_by[g1]), f0(r.Ndist_by[g2]))
        row("# of clusters", f0(r.Nclust_by[g1]), f0(r.Nclust_by[g2]))
        row("Degree of polynomial", f0(r.pwc_plist[g1]), f0(r.pwc_plist[g2]))
        row("# of smoothness constraints", f0(r.pwc_slist[g1]), f0(r.pwc_slist[g2]))
        row("# of bins", f0(r.nbins_by[g1]), f0(r.nbins_by[g2]))
        println(io, hline(30), "+", hline(21))
        println(io)
        println(io, "diff = group ", n1, " - group ", n2)
        h0, nm, stat = r.testtype === :l ? ("diff<=0", "sup T", "H0:") : r.testtype === :r ? ("diff>=0", "inf T", "H0:") :
                       ("diff=0", isinf(r.lp) ? "sup |T|" : "L$(r.lp) of T", "H0:")
        println(io, hline(19), "+", hline(30))
        println(io, rpad("H0:", 19), "| ", rpad(nm, 18), "p value")
        println(io, hline(19), "+", hline(30))
        println(io, rpad(h0, 19), "| ", rpad(f3(r.stat[i, 1]), 18), f3(r.pval[i]))
        print(io, hline(19), "+", hline(30))
    end
end

# ----------------------------------------------------------------------------------------
# The plot

# Stata's default colours for groups, by name in Colors.jl.
const BYCOLORS = [:navy, :maroon, :forestgreen, :darkorange, :teal, :crimson, :lavender, :khaki,
                  :sienna, :steelblue, :seagreen, :brown, :salmon, :gold, :slategray]

# Vertical segments from lo to hi at each x, separated by NaN, for Stata's rcap.
function capsegments(x, lo, hi)
    xs, ys = Float64[], Float64[]
    for (a, l, h) in zip(x, lo, hi)
        (isnan(l) || isnan(h)) && continue
        append!(xs, (a, a, NaN))
        append!(ys, (l, h, NaN))
    end
    return xs, ys
end

@recipe function f(r::Binscatter)
    xguide --> r.xname
    yguide --> r.yname
    legend --> (r.byname !== nothing)
    for (gi, g) in enumerate(r.groups)
        col = BYCOLORS[mod1(gi, length(BYCOLORS))]
        label = r.byname === nothing ? "" : "$(r.byname)=$(g.value)"
        if g.cb !== nothing
            @series begin
                seriestype := :path
                fillrange := g.cb.l
                fillalpha --> 0.5
                linealpha := 0
                seriescolor := col
                primary := false
                g.cb.x, g.cb.r
            end
        end
        if g.dots !== nothing
            @series begin
                seriestype := :scatter
                seriescolor := col
                markerstrokewidth --> 0
                label := label
                g.dots.x, g.dots.fit
            end
        end
        for t in (g.line, g.poly)
            t === nothing && continue
            @series begin
                seriestype := :path
                seriescolor := col
                primary := false
                t.x, t.fit
            end
        end
        for t in (g.ci, g.polyci)
            t === nothing && continue
            @series begin
                seriestype := :path
                seriescolor := col
                primary := false
                capsegments(t.x, t.l, t.r)
            end
        end
    end
end

for T in (BinsregSelect, Binsreg, Binstest, Binspwc)
    @eval Base.show(io::IO, r::$T) = show(io, MIME"text/plain"(), r)
    @eval StatsAPI.nobs(r::$T) = r.N
end

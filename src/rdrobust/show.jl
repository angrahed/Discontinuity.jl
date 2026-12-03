# Printing rdrobust's and rdbwselect's results as Stata prints them (rdrobust.ado, lines 1171 to
# 1292; rdbwselect.ado, lines 755 to 858).

# A number in about `w` characters with as many significant digits as fit, as Stata's %w.0g.
function gfmt(x::Real, w::Int)
    isnan(x) && return lpad(".", w)
    for d in (w - 2):-1:1
        s = @sprintf("%.*g", d, x)
        length(s) <= w && return lpad(s, w)
    end
    return lpad(@sprintf("%.1g", x), w)
end
ffmt(x::Real, w::Int, d::Int) = isnan(x) ? lpad(".", w) : lpad(@sprintf("%.*f", d, x), w)

const RULE = "─"^19 * "┬" * "─"^60

function rdtitle(fuzzy::Bool, covs::Bool, deriv::Int; prefix = "")
    kind = fuzzy ? "Fuzzy" : "Sharp"
    kink = deriv == 1 ? " Kink" : ""
    s = (covs ? "Covariate-adjusted " : "") * "$kind$kink RD estimates using local polynomial regression."
    deriv > 1 && (s = s[1:end-1] * ". Derivative of order $deriv.")
    return s
end

function show_estimates(io::IO, display::Symbol, level, quant, b_cl, b_bc, se_cl, se_rb)
    lv = isinteger(level) ? string(Int(level)) : string(level)
    pv(z) = 2 * normcdf(-abs(z))
    println(io, RULE)
    if display === :all || display === :detail
        println(io, lpad("Method", 18), " │ ", "    Coef.  Std. Err.       z    P>|z|    [$lv% Conf. Interval]")
        println(io, "─"^19 * "┼" * "─"^60)
        row(name, b, se) = println(io, lpad(name, 18), " │ ", gfmt(b, 9), " ", gfmt(se, 9), " ", ffmt(b / se, 8, 4),
                                   " ", ffmt(pv(b / se), 7, 3), "  ", gfmt(b - quant * se, 10), " ", gfmt(b + quant * se, 10))
        row("Conventional", b_cl, se_cl)
        display === :all && row("Bias-corrected", b_bc, se_cl)
        if display === :all
            row("Robust", b_bc, se_rb)
        else
            println(io, lpad("Robust", 18), " │ ", lpad("-", 9), " ", lpad("-", 9), " ", ffmt(b_bc / se_rb, 8, 4), " ",
                    ffmt(pv(b_bc / se_rb), 7, 3), "  ", gfmt(b_bc - quant * se_rb, 10), " ", gfmt(b_bc + quant * se_rb, 10))
        end
    else
        println(io, lpad("", 18), " │ Point      │ Robust Inference")
        println(io, lpad("", 18), " │ Estimate   │   z-stat    P>|z|    [$lv% Conf. Interval]")
        println(io, "─"^19 * "┼" * "─"^60)
        println(io, lpad("RD Effect", 18), " │ ", gfmt(b_cl, 10), " │ ", ffmt(b_bc / se_rb, 8, 4), " ",
                ffmt(pv(b_bc / se_rb), 8, 3), "  ", gfmt(b_bc - quant * se_rb, 10), " ", gfmt(b_bc + quant * se_rb, 10))
    end
    println(io, "─"^19 * "┴" * "─"^60)
end

function Base.show(io::IO, ::MIME"text/plain", m::RDRobust)
    fuzzy = !isempty(m.fuzzyvar)
    println(io, rdtitle(fuzzy, !isempty(m.covs), m.deriv))
    println(io)
    cl = isinteger(m.c) ? string(Int(m.c)) : string(m.c)
    side(label, l, r; f = x -> lpad(string(x), 9)) = string(lpad(label, 18), " │ ", f(l), "   ", f(r))
    num3(x) = ffmt(x, 9, 3)
    right = ["Number of obs = " * lpad(string(m.N), 10), "BW type       = " * lpad(m.bwselect, 10),
             "Kernel        = " * lpad(m.kernel, 10), "VCE method    = " * lpad(m.vce_type, 10)]
    lines = [string(lpad("Cutoff c = $cl", 18), " │ Left of c   Right of c"),
             "─"^19 * "┼" * "─"^22,
             side("Number of obs", m.N_l, m.N_r),
             side("Eff. Number of obs", m.N_h_l, m.N_h_r),
             side("Order est. (p)", m.p, m.p),
             side("Order bias (q)", m.q, m.q),
             side("BW est. (h)", m.h_l, m.h_r; f = num3),
             side("BW bias (b)", m.b_l, m.b_r; f = num3),
             side("rho (h/b)", m.h_l / m.b_l, m.h_r / m.b_r; f = num3)]
    (m.masspoints === :check || m.masspoints_found) && push!(lines, side("Unique obs", m.M_l, m.M_r))
    isempty(m.clustvar) || push!(lines, side("Number of clusters", m.g_l, m.g_r))
    for (i, l) in enumerate(lines)
        println(io, i <= length(right) ? rpad(l, 54) * right[i] : l)
    end
    println(io)
    quant = -norminvcdf(abs((1 - m.level / 100) / 2))
    if fuzzy
        println(io, "First-stage estimates. Outcome: $(m.fuzzyvar). Running variable: $(m.runningvar).")
        show_estimates(io, m.display, m.level, quant, m.tau_T_cl, m.tau_T_bc, m.se_tau_T_cl, m.se_tau_T_rb)
        println(io)
        println(io, "Treatment effect estimates. Outcome: $(m.depvar). Running variable: $(m.runningvar). Treatment Status: $(m.fuzzyvar).")
    else
        println(io, "Outcome: $(m.depvar). Running variable: $(m.runningvar).")
    end
    show_estimates(io, m.display, m.level, quant, m.tau_cl, m.tau_bc, m.se_tau_cl, m.se_tau_rb)
    isempty(m.covs) || println(io, "Covariate-adjusted estimates. Additional covariates included: $(length(m.covs))")
    isempty(m.clustvar) || println(io, "Std. Err. adjusted for clusters in $(m.clustvar)")
    m.scalepar != 1 && println(io, "Scale parameter: $(m.scalepar)")
    m.scaleregul != 1 && println(io, "Scale regularization: $(m.scaleregul)")
    m.masspoints === :check && println(io, "Running variable checked for mass points.")
    m.masspoints === :adjust && m.masspoints_found && println(io, "Estimates adjusted for mass points in the running variable.")
    for w in rdwarnings(m)
        println(io, "WARNING: ", w)
    end
end

# The warnings Stata prints under the table (rdrobust.ado, lines 1285 to 1292).
function rdwarnings(m::RDRobust)
    w = String[]
    (m.h_l >= m.range_l || m.h_r >= m.range_r) && push!(w, "bandwidth h greater than the range of the data.")
    (m.b_l >= m.range_l || m.b_r >= m.range_r) && push!(w, "bandwidth b greater than the range of the data.")
    (m.N_h_l < 20 || m.N_h_r < 20) && push!(w, "bandwidth h too low.")
    (m.N_b_l < 20 || m.N_b_r < 20) && push!(w, "bandwidth b too low.")
    m.sharpbw && push!(w, "bandwidths automatically computed for sharp RD estimation.")
    m.perf_comp && push!(w, "bandwidths automatically computed for sharp RD estimation because perfect compliance was detected on at least one side of the threshold.")
    return w
end

Base.show(io::IO, m::RDRobust) = print(io, "RDRobust: tau = ", strip(gfmt(m.tau_cl, 9)), ", robust 95% CI [",
                                       strip(gfmt(m.ci_l_rb, 9)), ", ", strip(gfmt(m.ci_r_rb, 9)), "], N = ", m.N)

function Base.show(io::IO, ::MIME"text/plain", m::RDBandwidths)
    fuzzy = !isempty(m.fuzzyvar)
    kind = fuzzy ? "fuzzy" : "sharp"
    kink = m.deriv == 1 ? " kink" : ""
    t = "Bandwidth estimators for " * (isempty(m.covs) ? "" : "covariate-adjusted ") * "$kind$kink RD local polynomial regression."
    m.deriv > 1 && (t = t[1:end-1] * ". Derivative of order $(m.deriv).")
    println(io, t)
    println(io)
    cl = isinteger(m.c) ? string(Int(m.c)) : string(m.c)
    right = ["Number of obs = " * lpad(string(m.N), 10), "Kernel        = " * lpad(m.kernel, 10),
             "VCE method    = " * lpad(m.vce_type, 10)]
    lines = [string(lpad("Cutoff c = $cl", 18), " │ Left of c   Right of c"), "─"^19 * "┼" * "─"^22,
             string(lpad("Number of obs", 18), " │ ", lpad(m.N_l, 9), "   ", lpad(m.N_r, 9)),
             string(lpad("Order est. (p)", 18), " │ ", lpad(m.p, 9), "   ", lpad(m.p, 9)),
             string(lpad("Order bias (q)", 18), " │ ", lpad(m.q, 9), "   ", lpad(m.q, 9))]
    m.n_clust > 0 && push!(lines, string(lpad("Number of clusters", 18), " │ ", lpad(m.n_clust, 9)))
    for (i, l) in enumerate(lines)
        println(io, i <= length(right) ? rpad(l, 54) * right[i] : l)
    end
    println(io)
    println(io, "Outcome: $(m.depvar). Running variable: $(m.runningvar).")
    println(io, "─"^19 * "┬" * "─"^30 * "┬" * "─"^29)
    println(io, lpad("", 18), " │ ", rpad("        BW est. (h)", 29), "│        BW bias (b)")
    println(io, lpad("Method", 18), " │ ", rpad("Left of c        Right of c", 29), "│ Left of c        Right of c")
    println(io, "─"^19 * "┼" * "─"^30 * "┼" * "─"^29)
    for s in m.selectors
        s === :cerrd && length(m.selectors) > 1 && println(io, "─"^19 * "┼" * "─"^30 * "┼" * "─"^29)
        h = m.h[s]; b = m.b[s]
        println(io, lpad(String(s), 18), " │ ", ffmt(h[1], 9, 3), "         ", ffmt(h[2], 9, 3), " │ ",
                ffmt(b[1], 9, 3), "        ", ffmt(b[2], 9, 3))
    end
    println(io, "─"^19 * "┴" * "─"^30 * "┴" * "─"^29)
    isempty(m.covs) || println(io, "Covariate-adjusted bandwidths. Additional covariates included: $(length(m.covs))")
    isempty(m.clustvar) || println(io, "Std. Err. adjusted for clusters in $(m.clustvar)")
end

function Base.show(io::IO, m::RDBandwidths)
    s = m.selectors[end]
    print(io, "RDBandwidths: $s h = ", strip(gfmt(m.h[s][1], 9)), ", b = ", strip(gfmt(m.b[s][1], 9)), ", N = ", m.N)
end

const BINSELECT_TYPES = Dict(
    "es" => "evenly spaced number of bins using spacings estimators.",
    "espr" => "evenly spaced number of bins using polynomial regression.",
    "esmv" => "evenly spaced mimicking variance number of bins using spacings estimators.",
    "esmvpr" => "evenly spaced mimicking variance number of bins using polynomial regression.",
    "qs" => "quantile spaced number of bins using spacings estimators.",
    "qspr" => "quantile spaced number of bins using polynomial regression.",
    "qsmv" => "quantile spaced mimicking variance number of bins using spacings estimators.",
    "qsmvpr" => "quantile spaced mimicking variance number of bins using polynomial regression.")

# rdplot.ado, lines 833 to 862.
function Base.show(io::IO, ::MIME"text/plain", m::RDPlot)
    println(io, "RD Plot with ", m.manual ? "manually set number of bins." : BINSELECT_TYPES[m.binselect])
    println(io)
    cl = isinteger(m.c) ? string(Int(m.c)) : string(m.c)
    row(label, l, r) = string(lpad(label, 21), " │ ", l, "   ", r)
    i9(v) = lpad(string(v), 9)
    f3(v) = ffmt(v, 9, 3)
    right = ["Number of obs  = " * lpad(string(m.N), 10), "Kernel         = " * lpad(m.kernel, 10)]
    lines = [string(lpad("Cutoff c = $cl", 21), " │ Left of c   Right of c"), "─"^22 * "┼" * "─"^22,
             row("Number of obs", i9(m.N_l), i9(m.N_r)), row("Eff. Number of obs", i9(m.N_h_l), i9(m.N_h_r)),
             row("Order poly. fit (p)", i9(m.p), i9(m.p)), row("BW poly. fit (h)", f3(m.h_l), f3(m.h_r))]
    for (i, l) in enumerate(lines)
        println(io, i <= length(right) ? rpad(l, 53) * right[i] : l)
    end
    println(io)
    println(io, "Outcome: $(m.depvar). Running variable: $(m.runningvar).")
    println(io, "─"^22 * "┬" * "─"^22)
    println(io, " "^22, "│ Left of c   Right of c")
    println(io, "─"^22 * "┼" * "─"^22)
    println(io, row("Bins selected", i9(m.J_star_l), i9(m.J_star_r)))
    println(io, row("Average bin length", f3(m.bin_avg_l), f3(m.bin_avg_r)))
    println(io, row("Median bin length", f3(m.bin_med_l), f3(m.bin_med_r)))
    println(io, "─"^22 * "┼" * "─"^22)
    println(io, row("IMSE-optimal bins", i9(m.J_IMSE[1]), i9(m.J_IMSE[2])))
    println(io, row("Mimicking Var. bins", i9(m.J_MV[1]), i9(m.J_MV[2])))
    println(io, "─"^22 * "┼" * "─"^22)
    println(io, rpad("Rel. to IMSE-optimal:", 22), "│")
    println(io, row("Implied scale", f3(m.scale_l), f3(m.scale_r)))
    println(io, row("WIMSE var. weight", f3(1 / (1 + m.scale_l^3)), f3(1 / (1 + m.scale_r^3))))
    println(io, row("WIMSE bias weight", f3(m.scale_l^3 / (1 + m.scale_l^3)), f3(m.scale_r^3 / (1 + m.scale_r^3))))
    println(io, "─"^22 * "┴" * "─"^22)
    isempty(m.covs) || println(io, "Covariate-adjusted estimates. Additional covariates included: $(length(m.covs))")
end

Base.show(io::IO, m::RDPlot) = print(io, "RDPlot: $(m.J_star_l) + $(m.J_star_r) bins, polynomial of order $(m.p), N = $(m.N)")

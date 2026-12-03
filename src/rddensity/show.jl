# The tables Stata prints, from the output sections of rddensity.ado, rdbwdensity.ado (rddensity
# 3.0) and lpdensity.ado, lpbwdensity.ado (lpdensity 3.0.1), Stata packages by Matias D.
# Cattaneo, Michael Jansson and Xinwei Ma under the GNU General Public License, version 3, as is
# this port.

# One line of a Stata table: each (column, text) pair starts at that column (as SMCL's _col(),
# which does not move back), the first column being 1.
function smcl_line(io::IO, parts::Pair{Int,<:AbstractString}...)
    s = ""
    for (col, text) in parts
        s *= " "^max(col - 1 - length(s), 0) * text
    end
    println(io, rstrip(s))
end

smcl_ralign(s, w) = lpad(string(s), w)
smcl_f(x, d) = @sprintf("%9.*f", d, x)
smcl_i(x) = @sprintf("%9.0f", x)

function Base.show(io::IO, r::RDDensity)
    if r.masspoints_flag
        println(io, "Point estimates and standard errors have been adjusted for repeated observations.")
        println(io, "(Use option masspoints = false to suppress this adjustment.)\n")
    end
    println(io, "RD Manipulation test using local polynomial density estimation.\n")
    smcl_line(io, 1 => smcl_ralign(" c = ", 9) * smcl_f(r.c, 3), 19 => " | Left of c", 33 => "Right of c",
         53 => "Number of obs = " * @sprintf("%12.0f", nobs(r)))
    smcl_line(io, 1 => "-"^19 * "+" * "-"^22, 53 => "Model         = " * smcl_ralign(r.fitselect, 12))
    rows = (("Number of obs", r.N_l, r.N_r, "BW method     = " * smcl_ralign(r.bwmethod, 12)),
            ("Eff. Number of obs", r.N_h_l, r.N_h_r, "Kernel        = " * smcl_ralign(r.kernel, 12)),
            ("Order est. (p)", r.p, r.p, "VCE method    = " * smcl_ralign(r.vce, 12)),
            ("Order bias (q)", r.q, r.q, ""))
    for (label, l, rr, right) in rows
        smcl_line(io, 1 => smcl_ralign(label, 18), 19 => " | " * smcl_i(l), 34 => smcl_i(rr), 53 => right)
    end
    smcl_line(io, 1 => smcl_ralign("BW est. (h)", 18), 19 => " | " * smcl_f(r.h_l, 3), 34 => smcl_f(r.h_r, 3))
    println(io, "\nRunning variable: ", r.runningvar, ".")
    println(io, "-"^42)
    smcl_line(io, 1 => smcl_ralign("Method", 18), 19 => " | ", 23 => "    T", 38 => "P>|T|")
    println(io, "-"^19, "+", "-"^22)
    stat(label, T, pv) = smcl_line(io, 1 => smcl_ralign(label, 18), 19 => " | " * @sprintf("%9.4f", T), 34 => @sprintf("%9.4f", pv))
    r.all && r.q > r.p && stat("Conventional", r.T_p, r.pv_p)
    stat(r.q > r.p ? "Robust" : "Conventional", r.T_q, r.pv_q)
    print(io, "-"^42)
    r.binomial === nothing || (println(io, "\n"); show(io, r.binomial))
    return nothing
end

function Base.show(io::IO, b::RDDensityBinomial)
    equal = b.window_l == b.window_r
    println(io, "P-values of binomial tests (H0: prob = ", b.bino_p, ").")
    println(io, "-"^19, "+", "-"^22, "+", "-"^10)
    smcl_line(io, 1 => smcl_ralign(equal ? " Window Length / 2" : " Window Length", 18), 20 => "|" * smcl_ralign(" <c", 9),
         33 => smcl_ralign(" >=c", 9), 43 => "|", 49 => "P>|T|")
    println(io, "-"^19, "+", "-"^22, "+", "-"^10)
    for j in eachindex(b.window_l)
        window = equal ? " "^9 * @sprintf("%9.3f", b.window_l[j]) :
                 @sprintf("%8.3f", b.window_l[j]) * " +" * @sprintf("%8.3f", b.window_r[j])
        smcl_line(io, 1 => window, 20 => "|" * smcl_i(b.N_l[j]), 33 => smcl_i(b.N_r[j]), 43 => "|",
             45 => @sprintf("%9.4f", b.pv[j]))
    end
    print(io, "-"^19, "+", "-"^22, "+", "-"^10)
end

function Base.show(io::IO, r::RDBwDensity)
    if r.masspoints
        println(io, "Point estimates and standard errors have been adjusted for repeated observations.")
        println(io, "(Use option masspoints = false to suppress this adjustment.)\n")
    end
    println(io, "Bandwidth selection for manipulation testing.\n")
    smcl_line(io, 1 => "Cutoff c = " * @sprintf("%10.3f", r.c), 22 => " | Left of c", 36 => "Right of c",
         58 => "Number of obs = " * @sprintf("%12.0f", nobs(r)))
    smcl_line(io, 1 => "-"^22 * "+" * "-"^22, 58 => "Model         = " * smcl_ralign(r.fitmethod, 12))
    smcl_line(io, 1 => smcl_ralign("Number of obs", 21), 22 => " | " * smcl_i(r.N_l), 37 => smcl_i(r.N_r),
         58 => "Kernel        = " * smcl_ralign(r.kernel, 12))
    smcl_line(io, 1 => smcl_ralign("Min Running var.", 21), 22 => " | " * smcl_f(r.xl_min, 3), 37 => smcl_f(r.xr_min, 3),
         58 => "VCE method    = " * smcl_ralign(r.vce, 12))
    smcl_line(io, 1 => smcl_ralign("Max Running var.", 21), 22 => " | " * smcl_f(r.xl_max, 3), 37 => smcl_f(r.xr_max, 3))
    smcl_line(io, 1 => smcl_ralign("Order loc. poly. (p)", 21), 22 => " | " * smcl_i(r.p), 37 => smcl_i(r.p))
    println(io, "\nRunning variable: ", r.runningvar, ".")
    println(io, "-"^22, "-", "-"^34)
    smcl_line(io, 1 => smcl_ralign("Target", 21), 22 => " | Bandwidth", 37 => " Variance", 49 => "   Bias^2")
    println(io, "-"^22, "+", "-"^34)
    for (i, label) in enumerate(("left density", "right density", "difference densities", "sum densities"))
        smcl_line(io, 1 => smcl_ralign(label, 21), 22 => " | " * smcl_f(r.h[i, 1], 3), 37 => smcl_f(r.h[i, 2], 3),
             49 => smcl_f(r.h[i, 3], 3))
    end
    print(io, "-"^57)
end

# lpdensity.ado and lpbwdensity.ado: the settings, then one row per grid point.
lp_setting(io, label, value, w) = println(io, rpad(" " * label, 50), lpad(value, w))

function lp_header(io::IO, title, n, p, v, w)
    println(io, title, "\n")
    lp_setting(io, "Sample size                              (n=)", n, w)
    lp_setting(io, "Polynomial order for point estimation    (p=)", p, w)
    what = v == 1 ? "Density function estimated               (v=)" :
           v == 0 ? "Distribution function estimated          (v=)" :
                    "Order of derivative estimated            (v=)"
    lp_setting(io, what, v, w)
    return nothing
end

lp_columns(io) = print(io, " Index", lpad(" Grid", 8), lpad(" B.W.", 10), lpad(" Eff.n", 8))

function Base.show(io::IO, r::LPDensity)
    lp_header(io, "Local Polynomial Density Estimation and Inference.", r.N, r.p, r.v, 15)
    lp_setting(io, "Polynomial order for confidence interval (q=)", r.q, 15)
    lp_setting(io, "Kernel function", " $(r.kernel)", 15)
    r.scale < 1 && lp_setting(io, "Scaling factor", @sprintf("%.2f", r.scale), 15)
    lp_setting(io, "Bandwidth selection method", " $(r.bwselect)", 15)
    println(io, "\n", "-"^72)
    println(io, " "^32, lpad(" Point", 10), lpad(" Std.", 10), lpad(r.q > r.p ? " Robust B.C." : " Conventional", 20))
    lp_columns(io)
    ci = (r.ciuniform ? " Unif. " : " ") * @sprintf("%g", r.level) * "% C.I."
    println(io, lpad(" Est.", 10), lpad(" Error", 10), lpad(ci, 20))
    println(io, "-"^72)
    R = r.result
    for i in axes(R, 1)
        @printf(io, "%4.0f%10.4f%10.4f%8.0f%10.4f%10.4f%10.4f%10.4f\n", R[i, 10], R[i, 1], R[i, 2], R[i, 3],
                R[i, 4], R[i, 6], R[i, 8], R[i, 9])
    end
    print(io, "-"^72)
end

function Base.show(io::IO, r::LPBwDensity)
    lp_header(io, "Bandwidth Selection for Local Polynomial Density Estimation.", r.N, r.p, r.v, 12)
    lp_setting(io, "Kernel function", " $(r.kernel)", 12)
    lp_setting(io, "Bandwidth selection method", " $(r.bwselect)", 12)
    println(io, "\n", "-"^32)
    lp_columns(io)
    println(io, "\n", "-"^32)
    R = r.result
    for i in axes(R, 1)
        @printf(io, "%4.0f%10.4f%10.4f%8.0f\n", R[i, 4], R[i, 1], R[i, 2], R[i, 3])
    end
    print(io, "-"^32)
end

function Base.show(io::IO, pl::RDDensityPlot)
    n = length(pl.grid)
    println(io, "Density of ", pl.runningvar, " on each side of c = ", pl.c, ": ", n, " grid points, ",
            pl.level, "% confidence intervals", pl.hist === nothing ? "" : ", histogram of $(length(pl.hist.width)) bars")
    @printf(io, "%10s %10s %10s %10s %10s %6s\n", "grid", "bw", "f", "cil", "cir", "group")
    for i in 1:n
        @printf(io, "%10.4f %10.4f %10.4f %10.4f %10.4f %6d\n", pl.grid[i], pl.bw[i], pl.f[i], pl.cil[i], pl.cir[i], pl.group[i])
    end
end

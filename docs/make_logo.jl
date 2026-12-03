# Writes docs/src/assets/logo.svg. Run from the repository root:  julia docs/make_logo.jl
#
# A regression-discontinuity plot, as rdplot draws one. The running variable runs from -1 to 1
# with the cutoff at 0. The dots are binned means of the outcome, five bins on each side (what
# binsreg and rdplot show); the curves are quadratics fitted to them by least squares, one on each
# side. Where the two curves meet the cutoff they leave a gap, the jump that rdrobust estimates:
# the two limits are drawn as larger dots on the dotted cutoff line, and the jump as a bar between
# them. The deviations of the binned means are chosen orthogonal to a quadratic in the bin
# centres, so the fits recover the conditional means to rounding. The colours are Julia's.
using Printf

const BLUE, RED, GREEN, PURPLE = "#4063D8", ("#CB3C33", "#D5635C"), ("#389826", "#60AD51"), "#9558B2"
const LEFT, RIGHT = 60, 452            # x = -1 and x = 1, in a 512 × 512 box
const BASE, TOP = 452, 60              # y = 0 and y = 1
const BIN, LIMIT = 18, 30              # radii of a binned mean and of a limit at the cutoff

px(x) = LEFT + (x + 1) / 2 * (RIGHT - LEFT)
py(y) = BASE - y * (BASE - TOP)
f(x) = @sprintf("%.1f", x)

# The conditional mean on each side, and the binned means: the mean at each bin's centre plus a
# fixed deviation, as a sample would give (each side's deviations are orthogonal to 1, x and x²).
mean_left(x) = 0.28 + 0.14x + 0.04x^2
mean_right(x) = 0.70 + 0.16x - 0.04x^2
const CENTRES = (0.1, 0.3, 0.5, 0.7, 0.9)
const NOISE_LEFT = (-0.011, 0.037, -0.045, 0.023, -0.004)
const NOISE_RIGHT = (0.005, -0.026, 0.051, -0.042, 0.013)

# Least-squares quadratic through the points; returns (a, b, c) of a + b x + c x².
function quadratic(xs, ys)
    X = [ones(length(xs)) collect(xs) collect(xs) .^ 2]
    return X \ collect(ys)
end

# The quadratic between x0 and x1 as one Bézier segment, which draws it exactly.
function segment((a, b, c), x0, x1)
    y(x) = a + b * x + c * x^2
    slope(x) = b + 2c * x
    xm, ym = (x0 + x1) / 2, y(x0) + slope(x0) * (x1 - x0) / 2
    return "M$(f(px(x0))) $(f(py(y(x0))))Q$(f(px(xm))) $(f(py(ym))) $(f(px(x1))) $(f(py(y(x1))))"
end

function logo()
    xl = [-c for c in CENTRES]
    yl = [mean_left(x) + e for (x, e) in zip(xl, NOISE_LEFT)]
    xr = collect(CENTRES)
    yr = [mean_right(x) + e for (x, e) in zip(xr, NOISE_RIGHT)]
    fl, fr = quadratic(xl, yl), quadratic(xr, yr)
    io = IOBuffer()
    println(io, """<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 512 512" role="img" aria-labelledby="title desc">""")
    println(io, """  <title id="title">Discontinuity.jl</title>""")
    println(io, """  <desc id="desc">A regression-discontinuity plot. Blue dots are binned means of an outcome against a """ *
                """running variable, five bins on each side of a cutoff, which is the dotted purple line. The red and green """ *
                """curves are quadratics fitted to the binned means below and above the cutoff. They reach it at different """ *
                """heights, the red and green dots, and the purple bar between them is the jump the package estimates.</desc>""")
    println(io, """  <!-- Written by docs/make_logo.jl; change the numbers there. -->""")
    println(io, """  <!-- The cutoff. -->""")
    println(io, """  <path d="M$(f(px(0))) $(TOP)V$(BASE)" stroke="$PURPLE" stroke-width="9" stroke-linecap="round" stroke-dasharray="0.1 20"/>""")
    println(io, """  <!-- The fit below the cutoff and the fit above it. -->""")
    println(io, """  <path d="$(segment(fl, -1, 0))" fill="none" stroke="$(RED[1])" stroke-width="18" stroke-linecap="round"/>""")
    println(io, """  <path d="$(segment(fr, 0, 1))" fill="none" stroke="$(GREEN[1])" stroke-width="18" stroke-linecap="round"/>""")
    println(io, """  <!-- Binned means. -->""")
    print(io, """  <g fill="$BLUE">""")
    for (x, y) in zip(vcat(xl, xr), vcat(yl, yr))
        print(io, """<circle cx="$(f(px(x)))" cy="$(f(py(y)))" r="$BIN"/>""")
    end
    println(io, "</g>")
    println(io, """  <!-- The jump at the cutoff, the estimate, between the two limits. -->""")
    println(io, """  <path d="M$(f(px(0))) $(f(py(fl[1])))V$(f(py(fr[1])))" stroke="$PURPLE" stroke-width="16" stroke-linecap="round"/>""")
    for ((a, _, _), (dark, light)) in zip((fl, fr), (RED, GREEN))
        println(io, """  <circle cx="$(f(px(0)))" cy="$(f(py(a)))" r="$LIMIT" fill="$light" stroke="$dark" stroke-width="7"/>""")
    end
    println(io, "</svg>")
    return String(take!(io))
end

write(isempty(ARGS) ? joinpath(@__DIR__, "src", "assets", "logo.svg") : ARGS[1], logo())

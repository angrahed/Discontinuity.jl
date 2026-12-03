# The package's plots as charts of Charts.jl, loaded when both packages are.
module DiscontinuityChartsExt

using Discontinuity, Charts

"""
    chart(m::RDPlot, parts...; title, subtitle, source, size)

An RD plot as a Charts.jl chart: the mean of the outcome in each bin as a point, the fitted
polynomial on each side as a line, a rule at the cutoff, and the bins' confidence intervals
when `rdplot` was asked for them (`ci`), as bars or, with `shade = true`, as a band. `parts`
and the keywords are those of Charts.jl's `chart`:

```julia
chart(rdplot(t, :vote, :margin), scale(:y; label = "Vote share"); title = "Incumbents win more")
```
"""
function Charts.chart(m::Discontinuity.RDPlot, parts::Charts.ChartPart...; kwargs...)
    side = [id < 0 ? "left" : "right" for id in m.bins.id]
    bins = merge(m.bins, (; side))
    layers = data(bins) * mapping(:mean_bin, :mean_y) * point()
    if m.ci > 0
        # A bin with one observation has no interval.
        k = isfinite.(bins.ci_l) .& isfinite.(bins.ci_r)
        withci = map(col -> col[k], bins)
        bars = m.shade ? data(withci) * mapping(:mean_bin, ymin = :ci_l, ymax = :ci_r, group = :side) * ribbon() :
                         data(withci) * mapping(:mean_bin, ymin = :ci_l, ymax = :ci_r) * errorbar()
        layers = bars + layers
    end
    curve = data((; x = m.curve.x, y = m.curve.y, side = String.(m.curve.side))) * mapping(:x, :y, group = :side) * line()
    return chart(layers + curve, scale(:x; label = m.runningvar), scale(:y; label = m.depvar),
                 annotate(at(x = m.c), rule()), parts...; kwargs...)
end

end

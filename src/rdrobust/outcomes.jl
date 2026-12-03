# Several outcomes on one running variable: covariate balance tables, placebo outcomes, many
# dependent variables. The rows, their order by distance from the cutoff, the ties and the
# clusters are the same for every outcome, so they are laid out once; each outcome is then
# fitted on its own task when Julia has more than one thread.

"""
    rdrobust(table, ys::AbstractVector, x; kwargs...) -> Vector{RDRobust}

`rdrobust` for each outcome in `ys`, with the same running variable and options. Each result
is the one `rdrobust(table, y, x; kwargs...)` gives. Outcomes with no missing value on the
rows the other columns leave share one layout of the data; with several threads, outcomes
are fitted in parallel.

```julia
balance = rdrobust(t, [:age, :income, :female], :margin; h = 0.1)
```
"""
function rdrobust(table, ys::AbstractVector{<:Union{Symbol,AbstractString}}, x::Union{Symbol,AbstractString};
                  fuzzy = nothing, covs = nothing, cluster = nothing, weights = nothing, covs_drop = :pinv,
                  c::Real = 0, kwargs...)
    isempty(ys) && return RDRobust[]
    _, xv, tv, Z, cv, wv, names = tablecolumns(table, first(ys), x, fuzzy, covs, cluster, weights)
    cd = covsdropname(covs_drop)
    # The rows every outcome can use: complete in everything but the outcome.
    base = rdinput(zeros(length(xv)), xv, tv, Z, cv, wv, names; covs_drop = cd, sortx = false, nn = false)
    isempty(base.x) && fail("no rows without a missing value")
    D0 = RDDesign(base, Float64(c))
    function one(y)
        col = column(table, y)
        if all(r -> present(col[r]), base.rows)
            all(r -> col[r] isa Real, base.rows) || fail("the outcome :$y holds values that are not numbers")
            inp = withoutcome(base, [Float64(col[r]) + 0.0 for r in base.rows], String(Symbol(y)))
            return rdrobust_design(withoutcome(D0, col, inp), inp; covs_drop = cd, kwargs...)
        end
        # Missing values of its own: this outcome gets its own rows.
        return rdrobust(table, y, x; fuzzy, covs, cluster, weights, covs_drop, c, kwargs...)
    end
    Threads.nthreads() == 1 && return [one(y) for y in ys]
    tasks = [Threads.@spawn one(y) for y in ys]
    return [unwrapfetch(t) for t in tasks]
end

# fetch, rethrowing the task's own exception rather than a TaskFailedException.
function unwrapfetch(t::Task)
    try
        return fetch(t)
    catch e
        e isa TaskFailedException && throw(e.task.exception)
        rethrow()
    end
end

# The input with another outcome: `y` holds its values on the input's rows, in their order.
withoutcome(inp::RDInput, y::Vector{Float64}, yname::String) =
    RDInput(y, inp.x, inp.t, inp.z, inp.cl, inp.w, inp.dups, inp.dupsid, inp.rows, yname, inp.xname,
            inp.tname, inp.znames, inp.clname, inp.wname)

# The design with another outcome, read from the column `col` at each side's rows.
function withoutcome(D::RDDesign, col::AbstractVector, inp::RDInput)
    function side(s::Side)
        M = copy(s.D)
        for (i, r) in enumerate(s.rows)
            M[1, i] = Float64(col[r]) + 0.0
        end
        return Side(s.u, s.a, M, s.fw, s.cl, s.G, s.dups, s.dupsid, s.ndistinct, s.rows)
    end
    return RDDesign(side(D.left), side(D.right), D.c, D.dT, D.dZ, D.N, D.x_sd, D.x_iq, D.x_min, D.x_max, inp)
end

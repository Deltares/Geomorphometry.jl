# Relative Elevation Implementation Plan

> **For Claude:** REQUIRED SUB-SKILL: Use superpowers:executing-plans to implement this plan task-by-task.

**Goal:** Add `relative_elevation(dem[, drainage]; method)` with the methods `HAND`, `Spread` and `Nearest`, built from the existing method structs, plus the aggregations `FlowWeighted`, `Minimum` and `Maximum`.

**Architecture:** All new code goes in a new file `src/relative_elevation.jl`, because five open PRs change `src/hydrology.jl`. HAND reads the receivers from the direction field that `flowaccumulation` returns, orders cells so that receivers come first (Kahn), recomputes the flow fractions with the existing `_flowneighbors` / `_fd8weight`, and combines the receivers with an aggregation. `Spread` calls `spread` with a `tan(slope)` friction and a new `elevation` keyword that only lets the spread go uphill. `Nearest` uses an exact Euclidean feature transform. Design: `docs/plans/2026-12-16-relative-elevation-design.md`.

**Tech Stack:** Julia ≥ 1.10, Geomorphometry internals (`flowaccumulation`, `_relativeindices`, `_flowneighbors`, `_dinf_aspects`, `_fd8weight`, `_fill_flow_depressions!`, `spread`, `slope`, `filldepressions`), Test, JuliaFormatter (repo `.JuliaFormatter.toml`).

**Working directory:** `.worktrees/relative-elevation` (branch `feat/relative-elevation`).

**Run the tests:** with the Julia MCP tool, `env_path` = the worktree, code `using Pkg; Pkg.test()`.
Baseline after the FastSweeping fix (commit `83d70ee`): `Geomorphometry | 283 283`.

All code below was run against the package before writing this plan (draft in the session
scratchpad); the regression test against `height_above_nearest_drainage` gave max |Δ| = 0.

---

### Task 1: `elevation` keyword for `spread`

**Files:**
- Modify: `src/spread.jl` (Tomlin `spread` and `spread!`, Eastman `spread`, the `Vector{CartesianIndex{2}}` dispatcher)
- Modify: `ext/GeomorphometryEikonalExt.jl`
- Test: `test/runtests.jl` (inside `@testset "spread"`)

**Step 1: Write the failing test** — append inside `@testset "spread" begin`, after the `FastSweeping` testset:

```julia
        @testset "elevation" begin
            z = [1.0 2 3 4 5; 2 3 4 5 6; 1 1 1 1 1; 0 0 9 9 9; 5 5 5 5 5]
            uphill = spread(points, initial, friction; method = Tomlin(), elevation = z)
            @test uphill ==
                  spread(points, initial, friction; method = Eastman(iterations = 20), elevation = z)
            # Restricting moves can only make costs higher
            @test all(uphill .>= spread(points, initial, friction; method = Tomlin()))
            @test_throws ArgumentError spread(
                points,
                initial,
                friction;
                method = Geomorphometry.FastSweeping(),
                cellsize = (1, 1),
                elevation = z,
            )
        end
```

**Step 2: Run the tests.** Expected: errors, `got unsupported keyword argument "elevation"`.

**Step 3: Implement.** In `src/spread.jl`, add before the Tomlin `spread` method:

```julia
# Whether a spread may move from cell `from` to cell `to`: always, or only when `to` is not
# lower on the `elevation` surface (cost accumulates uphill from the sources).
_uphill(::Nothing, from, to) = true
_uphill(elevation, from, to) = elevation[to] >= elevation[from]
```

Tomlin `spread`: add keyword `elevation = nothing` after `limit`, and call
`spread!(pq, mask, result, friction, zone, distances, elevation)`. Change `spread!` to:

```julia
function spread!(pq, mask, result, friction, zone, distances, elevation = nothing)
    I = CartesianIndices(pq.index)[dequeue!(pq)]
    mask[I] = true
    patch = (I - Δ):(I + Δ)

    # New distance is cell_distance + average friction values
    for (li, i) in enumerate(patch)
        i in CartesianIndices(result) || continue
        mask[i] && continue
        _uphill(elevation, I, i) || continue
        nr = muladd(friction[i] + friction[I], distances[li] / 2, result[I])
        if nr < result[i]  # cells where new distance is lower
            result[i] = nr
            zone[i] = zone[I]
            haskey(pq, Tuple(i)) || enqueue!(pq, Tuple(i), result[i])
        end
    end
end
```

Eastman `spread`: add keyword `elevation = nothing` after `limit`, and in the inner loop add
`_uphill(elevation, I, i) || continue` right after `i in CartesianIndices(result) || continue`.

Dispatcher `spread(points::Vector{CartesianIndex{2}}, ...)`: add keyword `elevation = nothing`
and call `spread(method, points, initial, friction; cellsize, limit, elevation)`.

Document `elevation` in the three docstrings (Tomlin, Eastman, dispatcher):
`` - `elevation=nothing` When given, only spread to cells that are not lower on this surface, so cost accumulates uphill from the sources. ``

In `ext/GeomorphometryEikonalExt.jl`, add keyword `elevation = nothing` after `limit` and as
the first statement:

```julia
    isnothing(elevation) || throw(
        ArgumentError("FastSweeping does not support `elevation`; use Tomlin() or Eastman() instead."),
    )
```

**Step 4: Run the tests.** Expected: all pass, 286 tests.

**Step 5: Commit**

```bash
git add src/spread.jl ext/GeomorphometryEikonalExt.jl test/runtests.jl
git commit -m "Add elevation keyword to spread to only accumulate cost uphill."
```

---

### Task 2: Entry point, method type and aggregations

**Files:**
- Create: `src/relative_elevation.jl`
- Modify: `src/Geomorphometry.jl` (include after `include("geomorphon.jl")`; exports)
- Create: `test/relative_elevation.jl`
- Modify: `test/runtests.jl` (include before the final `end`)

**Step 1: Write the failing test** — create `test/relative_elevation.jl`:

```julia
@testset "relative elevation" begin
    @testset "aggregations" begin
        @test FlowWeighted()([1.0, 3.0], [0.25, 0.75]) ≈ 2.5
        @test Minimum()([1.0, 3.0], [0.25, 0.75]) == 1
        @test Maximum()([1.0, 3.0], [0.25, 0.75]) == 3
    end
end
```

and in `test/runtests.jl`, before the last line (`end` of `@testset "Geomorphometry"`):

```julia
    include("relative_elevation.jl")
```

**Step 2: Run the tests.** Expected: `UndefVarError: FlowWeighted not defined`.

**Step 3: Implement** — create `src/relative_elevation.jl`:

```julia
"""
    RelativeElevationMethod

Abstract type for the methods of [`relative_elevation`](@ref): [`HAND`](@ref),
[`Spread`](@ref) and [`Nearest`](@ref).
"""
abstract type RelativeElevationMethod end

"""
    FlowWeighted()

Combine the values reached via multiple flow directions by their mean, weighted by the
fraction of flow towards each direction. Used by [`HAND`](@ref).
"""
struct FlowWeighted end
function (::FlowWeighted)(values, fractions)
    total = zero(eltype(values))
    weight = zero(eltype(fractions))
    for (value, fraction) in zip(values, fractions)
        total += value * fraction
        weight += fraction
    end
    return total / weight
end

"""
    Minimum()

Combine the values reached via multiple flow directions by their minimum: the lowest rise
above any drainage reached via any direction. Used by [`HAND`](@ref).
"""
struct Minimum end
(::Minimum)(values, fractions) = minimum(values)

"""
    Maximum()

Combine the values reached via multiple flow directions by their maximum. Used by
[`HAND`](@ref).
"""
struct Maximum end
(::Maximum)(values, fractions) = maximum(values)

"""
    relative_elevation(dem; method=HAND(), cellsize=cellsize(dem))
    relative_elevation(dem, drainage::AbstractArray{Bool}; method=HAND(), cellsize=cellsize(dem))

Relative elevation model (REM): the height of each cell above the drainage network. Without a
`drainage` mask, the drainage cells have an upslope area of at least the `threshold` (in m²)
of `method`. Cells that are not connected to the drainage are `NaN`.

Methods:
- [`HAND`](@ref): height above the drainage reached by following the flow directions.
- [`Spread`](@ref): friction distance from the drainage; by default the height climbed.
- [`Nearest`](@ref): height above the nearest drainage cell in a straight line.

A method can also be called directly: `HAND()(dem)` equals `relative_elevation(dem; method = HAND())`.
"""
relative_elevation(
    dem;
    method::RelativeElevationMethod = HAND(),
    cellsize = cellsize(dem),
) = _relative_elevation(method, dem, nothing, cellsize)
relative_elevation(
    dem,
    drainage::AbstractArray{Bool};
    method::RelativeElevationMethod = HAND(),
    cellsize = cellsize(dem),
) = _relative_elevation(method, dem, drainage, cellsize)

(method::RelativeElevationMethod)(dem, args...; kwargs...) =
    relative_elevation(dem, args...; method, kwargs...)

function _drainage(flow, threshold, dem, cellsize)
    acc, _ = flowaccumulation(dem; method = flow, cellsize)
    return acc .>= threshold
end
```

The default `method = HAND()` is only evaluated when `relative_elevation` is called, so it
may refer to `HAND` before Task 4 defines it.

In `src/Geomorphometry.jl` add `include("relative_elevation.jl")` after
`include("geomorphon.jl")` and the export line

```julia
export relative_elevation, FlowWeighted, Minimum, Maximum
```

Tasks 4, 5 and 6 add `HAND`, `Nearest` and `Spread` to this line; exporting them earlier fails
Aqua's undefined-exports check.

**Step 4: Run the tests.** Expected: pass (Aqua included).

**Step 5: Commit**

```bash
git add src/relative_elevation.jl src/Geomorphometry.jl test/relative_elevation.jl test/runtests.jl
git commit -m "Add relative_elevation entry point and flow aggregations."
```

---

### Task 3: Receivers, fractions and order

**Files:**
- Modify: `src/relative_elevation.jl`
- Test: `test/relative_elevation.jl`

**Step 1: Write the failing tests** — add inside `@testset "relative elevation"`:

```julia
    # Smooth test surface without flats
    x = range(0, 6π; length = 120)
    y = range(0, 4π; length = 90)
    wavy = [50 + 10sin(a) * cos(b / 2) + 0.3a + 0.2b for a in x, b in y]
    unit = (1.0, 1.0)

    @testset "flow fractions" begin
        for flow in (DInf(), FD8())
            _, flowdirs = flowaccumulation(wavy; method = flow, cellsize = unit)
            R = Geomorphometry.eachcell(wavy)
            aspects = flow isa DInf ? Geomorphometry._dinf_aspects(wavy, unit) : nothing
            receivers = Vector{eltype(R)}(undef, 8)
            fractions = zeros(8)
            valid = true
            for i in eachindex(wavy)
                k = Geomorphometry._receivers!(receivers, flowdirs[i], R[i], unit)
                k == 0 && continue
                f = Geomorphometry._flowfractions!(
                    view(fractions, 1:k), flow, wavy, R[i], view(receivers, 1:k), unit, aspects,
                )
                valid &= sum(f) ≈ 1 && all(>=(0), f)
            end
            @test valid
        end
    end

    @testset "receivers come first" begin
        for flow in (D8(), DInf(), FD8())
            _, flowdirs = flowaccumulation(wavy; method = flow, cellsize = unit)
            R = Geomorphometry.eachcell(wavy)
            L = Geomorphometry._linearindices(wavy)
            order = Geomorphometry._receiver_order(wavy, flowdirs, R, L, unit)
            @test length(order) == length(wavy)
            position = zeros(Int, length(wavy))
            position[order] .= eachindex(order)
            receivers = Vector{eltype(R)}(undef, 8)
            @test all(eachindex(wavy)) do i
                k = Geomorphometry._receivers!(receivers, flowdirs[i], R[i], unit)
                all(q -> position[L[receivers[q]]] < position[i], 1:k)
            end
        end
    end
```

**Step 2: Run the tests.** Expected: `UndefVarError: _receivers!`.

**Step 3: Implement** — append to `src/relative_elevation.jl`:

```julia
function _linearindices(dem)
    L = similar(dem, Int)
    L .= LinearIndices(dem)
    return L
end

# Stand-in for the `visited` array of `_fd8weight`: the receivers are already known.
struct _NeverVisited end
Base.getindex(::_NeverVisited, _...) = false

# Store the receivers of `cell` in `receivers` and return their number.
function _receivers!(receivers, flowdir, cell, cellsize)
    ispit(flowdir) && return 0
    RelativeIndex = typeof(cell - cell)
    k = 0
    for relative in _relativeindices(RelativeIndex, flowdir, cell, cellsize)
        k += 1
        receivers[k] = cell + relative
    end
    return k
end

# Fraction of the flow from `cell` towards each of its `receivers`, as the flow accumulation
# of the method divides it.
_flowfractions!(fractions, ::D8, dem, cell, receivers, cellsize, aspects) =
    fill!(fractions, 1)
function _flowfractions!(fractions, ::DInf, dem, cell, receivers, cellsize, aspects)
    if length(receivers) == 1
        fractions[1] = 1
        return fractions
    end
    aspect = _dinf_aspect(aspects, dem, cell, cellsize)
    a, b, aa, bb = _flowneighbors(dem, cell, aspect, cellsize)
    for (k, receiver) in enumerate(receivers)
        fractions[k] = receiver == a ? aa : receiver == b ? bb : 0.0
    end
    return _normalize!(fractions)
end
function _flowfractions!(fractions, fd8::FD8, dem, cell, receivers, cellsize, aspects)
    for (k, receiver) in enumerate(receivers)
        fractions[k] = _fd8weight(fd8, dem, cell, receiver, _NeverVisited(), cellsize)
    end
    return _normalize!(fractions)
end

function _normalize!(fractions)
    total = sum(fractions)
    if total > 0 && isfinite(total)
        fractions ./= total
    else
        fill!(fractions, 1 / length(fractions))
    end
    return fractions
end

# Linear indices in an order in which every cell comes after all of its receivers.
function _receiver_order(dem, flowdirs, R, L, cellsize)
    n = length(R)
    pending = zeros(Int8, n)
    queue = Vector{Int}(undef, n)
    receivers = Vector{eltype(R)}(undef, 8)
    tail = 0
    for i in 1:n
        pending[i] = _receivers!(receivers, flowdirs[i], R[i], cellsize)
        if iszero(pending[i])
            tail += 1
            queue[tail] = i
        end
    end
    head = 0
    while head < tail
        head += 1
        cell = R[queue[head]]
        for neighbor in neighbors(dem, cell)
            j = L[neighbor]
            pending[j] > 0 || continue
            k = _receivers!(receivers, flowdirs[j], neighbor, cellsize)
            for q in 1:k
                receivers[q] == cell || continue
                pending[j] -= 1
                if iszero(pending[j])
                    tail += 1
                    queue[tail] = j
                end
            end
        end
    end
    return resize!(queue, tail)
end
```

Note: on matrices, FD8 flow accumulation computes its weights inline with other contour
lengths than `_fd8weight`; PR #91 addresses the FD8 contours. The fractions here follow
`_fd8weight`.

**Step 4: Run the tests.** Expected: pass.

**Step 5: Commit**

```bash
git add src/relative_elevation.jl test/relative_elevation.jl
git commit -m "Add receiver order and flow fractions from a direction field."
```

---

### Task 4: `HAND`

**Files:**
- Modify: `src/relative_elevation.jl`
- Modify: `src/Geomorphometry.jl` (add `HAND` to the export line)
- Test: `test/relative_elevation.jl`

**Step 1: Write the failing tests** — add inside `@testset "relative elevation"`:

```julia
    # V-shaped valley draining to the outlet (1, c); a high rim around it.
    function rimmed_valley(; n = 31, m = 21, c = 11)
        dem = [abs(j - c) + 0.01 * (i - 1) for i in 1:n, j in 1:m]
        for i in 1:n, j in 1:m
            onrim = i == 1 || i == n || j == 1 || j == m
            onrim && !(i == 1 && j == c) && (dem[i, j] += 100)
        end
        stream = [j == c for i in 1:n, j in 1:m]
        lateral = [Float64(abs(j - c)) for i in 1:n, j in 1:m]
        interior = falses(n, m)
        interior[2:(end - 1), 2:(end - 1)] .= true
        return dem, stream, lateral, interior
    end

    @testset "HAND" begin
        # Same values as height_above_nearest_drainage, except where flow leaves the grid
        new = relative_elevation(
            wavy;
            method = HAND(method = D8(), threshold = 200, aggregate = Minimum()),
            cellsize = unit,
        )
        old = height_above_nearest_drainage(wavy; method = D8(), threshold = 200, cellsize = unit)
        defined = isfinite.(new)
        @test count(defined) > length(wavy) / 2
        @test new[defined] ≈ old[defined]

        dem, stream, lateral, interior = rimmed_valley()
        for flow in (D8(), DInf(), FD8()), aggregate in (FlowWeighted(), Minimum())
            h = relative_elevation(dem, stream; method = HAND(; method = flow, aggregate), cellsize = unit)
            @test all(iszero, h[stream])
            @test all(isnan, h[.!interior .& .!stream])  # rim: flow leaves the grid
            # Paths reach the stream within 1% of the lateral height (valley slope is 1%)
            @test all(abs.(h[interior] .- lateral[interior]) .<= 0.011 .* lateral[interior] .+ 1e-9)
        end
        for flow in (DInf(), FD8())
            low, mid, high = (
                relative_elevation(dem, stream; method = HAND(; method = flow, aggregate), cellsize = unit)
                for aggregate in (Minimum(), FlowWeighted(), Maximum())
            )
            @test all(low[interior] .<= mid[interior] .+ 1e-12)
            @test all(mid[interior] .<= high[interior] .+ 1e-12)
        end
        # Drainage from the threshold, and the method as a function
        method = HAND(method = D8(), threshold = 20)
        @test isequal(relative_elevation(dem; method, cellsize = unit), method(dem; cellsize = unit))
    end
```

**Step 2: Run the tests.** Expected: `UndefVarError: HAND` (or no method for `_relative_elevation`).

**Step 3: Implement** — add `HAND` to the export line in `src/Geomorphometry.jl` and append to `src/relative_elevation.jl`:

```julia
"""
    HAND(; method=DInf(), threshold=1e6, aggregate=FlowWeighted())

Height Above Nearest Drainage [nobreHeightNearestDrainage2011](@cite) as method for
[`relative_elevation`](@ref). Follows the flow directions of `method` ([`D8`](@ref),
[`DInf`](@ref) or [`FD8`](@ref)) over the depression-filled DEM from each cell to a drainage
cell. Drainage cells have an upslope area of at least `threshold` (in m²), unless a drainage
mask is given.

With multiple flow directions, `aggregate` combines the heights reached via each direction,
like the statistics of [Tesfa et al. (2011)](@cite tesfaExtractionHydrologicalProximity2011):
[`FlowWeighted`](@ref), [`Minimum`](@ref), [`Maximum`](@ref), or any function
`(values, fractions) -> value`. Cells whose flow leaves the grid without reaching drainage are
`NaN`.
"""
Base.@kwdef struct HAND{M <: FlowDirectionMethod, T <: Real, A} <: RelativeElevationMethod
    method::M = DInf()
    threshold::T = 1.0e6  # a type parameter, so `threshold = 200` works too
    aggregate::A = FlowWeighted()
end

function _relative_elevation(m::HAND, dem, drainage, cellsize)
    acc, flowdirs = flowaccumulation(dem; method = m.method, cellsize)
    R = eachcell(dem)
    L = _linearindices(dem)
    order = _receiver_order(dem, flowdirs, R, L, cellsize)
    aspects = m.method isa DInf ? _dinf_aspects(dem, cellsize) : nothing
    receivers = Vector{eltype(R)}(undef, 8)
    fractions = Vector{Float64}(undef, 8)

    stream = if isnothing(drainage)
        stream = acc .>= m.threshold
        # Keep the network connected to the outlet along the dominant flow direction.
        for i in Iterators.reverse(order)
            stream[i] || continue
            k = _receivers!(receivers, flowdirs[i], R[i], cellsize)
            k == 0 && continue
            f = _flowfractions!(
                view(fractions, 1:k), m.method, dem, R[i], view(receivers, 1:k), cellsize, aspects,
            )
            stream[L[receivers[argmax(f)]]] = true
        end
        stream
    else
        drainage
    end

    filled = similar(dem, promote_type(Float32, eltype(dem)))
    _fill_flow_depressions!(filled, order, flowdirs, R, dem, cellsize)
    output = fill!(similar(filled), NaN)
    values = Vector{eltype(output)}(undef, 8)
    for i in order
        isfinite(filled[i]) || continue
        if stream[i]
            output[i] = 0
            continue
        end
        k = _receivers!(receivers, flowdirs[i], R[i], cellsize)
        k == 0 && continue  # flow leaves the grid without reaching drainage
        _flowfractions!(
            view(fractions, 1:k), m.method, dem, R[i], view(receivers, 1:k), cellsize, aspects,
        )
        n = 0
        for q in 1:k
            d = L[receivers[q]]
            value = output[d] + filled[i] - filled[d]
            isfinite(value) || continue
            n += 1
            values[n] = value
            fractions[n] = fractions[q]
        end
        n > 0 && (output[i] = m.aggregate(view(values, 1:n), view(fractions, 1:n)))
    end
    return output
end
```

**Step 4: Run the tests.** Expected: pass.

**Step 5: Commit**

```bash
git add src/relative_elevation.jl src/Geomorphometry.jl test/relative_elevation.jl
git commit -m "Add HAND relative elevation with aggregation over flow directions."
```

---

### Task 5: `Nearest`

**Files:**
- Modify: `src/relative_elevation.jl`
- Modify: `src/Geomorphometry.jl` (add `Nearest` to the export line)
- Test: `test/relative_elevation.jl`

**Step 1: Write the failing tests** — add inside `@testset "relative elevation"`:

```julia
    @testset "Nearest" begin
        # Exact nearest drainage cell, also for cells that are not square
        mask = falses(37, 23)
        mask[[5, 100, 233, 400, 512, 600, 777, 801]] .= true
        cs = (2.0, 5.0)
        nearest = Geomorphometry._nearest_feature(mask, cs)
        C = CartesianIndices(mask)
        features = findall(mask)
        distance(a, b) = hypot((a[1] - b[1]) * cs[1], (a[2] - b[2]) * cs[2])
        @test all(distance(I, C[nearest[I]]) ≈ minimum(distance(I, F) for F in features) for I in C)
        @test all(iszero, Geomorphometry._nearest_feature(falses(4, 5), cs))

        dem, stream, lateral, interior = rimmed_valley()
        r = relative_elevation(dem, stream; method = Nearest(), cellsize = unit)
        @test all(iszero, r[stream])
        @test r[interior] ≈ lateral[interior]
    end
```

**Step 2: Run the tests.** Expected: `UndefVarError: Nearest`.

**Step 3: Implement** — append to `src/relative_elevation.jl`:

```julia
"""
    Nearest(; flow=D8(), threshold=1e6)

Height above the nearest drainage cell in a straight line, as method for
[`relative_elevation`](@ref), like the relative elevation models of RiverREM. Uses an exact
Euclidean distance transform [felzenszwalbDistanceTransformsSampled2012](@cite), also for
cells that are not square. `flow` and `threshold` (in m²) define the drainage cells when no
drainage mask is given. The nearest drainage cell can lie in another valley, and cells below
it get negative values.
"""
Base.@kwdef struct Nearest{F <: FlowDirectionMethod, T <: Real} <: RelativeElevationMethod
    flow::F = D8()
    threshold::T = 1.0e6
end

function _relative_elevation(m::Nearest, dem::AbstractMatrix, drainage, cellsize)
    stream = isnothing(drainage) ? _drainage(m.flow, m.threshold, dem, cellsize) : drainage
    nearest = _nearest_feature(stream, cellsize)
    output = similar(dem, promote_type(Float32, eltype(dem)))
    for i in eachindex(output)
        output[i] = iszero(nearest[i]) ? NaN : dem[i] - dem[nearest[i]]
    end
    return output
end

# Linear index of the nearest `true` cell of `mask` for each cell (0 if there is none), by
# two passes of the lower envelope of parabolas of Felzenszwalb & Huttenlocher (2012).
function _nearest_feature(mask::AbstractMatrix{Bool}, cellsize)
    nx, ny = size(mask)
    hx, hy = Float64.(abs.(cellsize))
    L = LinearIndices(mask)
    m = max(nx, ny)
    f = Vector{Float64}(undef, m)
    index = Vector{Int}(undef, m)
    v = Vector{Int}(undef, m)
    z = Vector{Float64}(undef, m + 1)
    d = Vector{Float64}(undef, m)
    arg = Vector{Int}(undef, m)
    d1 = Matrix{Float64}(undef, nx, ny)
    a1 = Matrix{Int}(undef, nx, ny)
    for j in 1:ny  # along the first dimension
        for i in 1:nx
            f[i] = mask[i, j] ? 0.0 : Inf
            index[i] = L[i, j]
        end
        _envelope!(d, arg, f, index, nx, hx, v, z)
        for i in 1:nx
            d1[i, j] = d[i]
            a1[i, j] = arg[i]
        end
    end
    nearest = Matrix{Int}(undef, nx, ny)
    for i in 1:nx  # along the second dimension
        for j in 1:ny
            f[j] = d1[i, j]
            index[j] = a1[i, j]
        end
        _envelope!(d, arg, f, index, ny, hy, v, z)
        for j in 1:ny
            nearest[i, j] = arg[j]
        end
    end
    return nearest
end

# d[q] = min over p of (h(q - p))² + f[p], with arg[q] = index[p] of the minimising p.
function _envelope!(d, arg, f, index, n, h, v, z)
    k = 0
    for q in 1:n
        isfinite(f[q]) || continue
        while true
            if k == 0
                k = 1
                v[1] = q
                z[1] = -Inf
                z[2] = Inf
                break
            end
            p = v[k]
            s = ((f[q] + (h * q)^2) - (f[p] + (h * p)^2)) / (2 * h^2 * (q - p))
            if s <= z[k]
                k -= 1
            else
                k += 1
                v[k] = q
                z[k] = s
                z[k + 1] = Inf
                break
            end
        end
    end
    if k == 0
        for q in 1:n
            d[q] = Inf
            arg[q] = 0
        end
        return nothing
    end
    j = 1
    for q in 1:n
        while z[j + 1] < q
            j += 1
        end
        p = v[j]
        d[q] = (h * (q - p))^2 + f[p]
        arg[q] = index[p]
    end
    return nothing
end
```

**Step 4: Run the tests.** Expected: pass.

**Step 5: Commit**

```bash
git add src/relative_elevation.jl src/Geomorphometry.jl test/relative_elevation.jl
git commit -m "Add Nearest relative elevation with an exact distance transform."
```

---

### Task 6: `Spread`

**Files:**
- Modify: `src/relative_elevation.jl`
- Modify: `src/Geomorphometry.jl` (add `Spread` to the export line)
- Test: `test/relative_elevation.jl`

**Step 1: Write the failing tests** — add inside `@testset "relative elevation"`:

```julia
    @testset "Spread" begin
        _, stream, lateral, _ = rimmed_valley()
        valley = [abs(j - 11) + 0.01 * i for i in 1:31, j in 1:21]
        ones_ = ones(size(valley))
        # Unit friction, no constraint: the lateral distance to the stream
        @test relative_elevation(
            valley,
            stream;
            method = Spread(friction = ones_, downhill = false),
            cellsize = unit,
        ) ≈ lateral
        # Default tan(slope) friction: the height climbed, within half a cell of relief
        s = relative_elevation(valley, stream; method = Spread(), cellsize = unit)
        inner = falses(size(valley))
        inner[3:(end - 2), 3:(end - 2)] .= true
        @test all(iszero, s[stream])
        @test all(abs.(s[inner] .- lateral[inner]) .<= 0.6)

        # Two valleys with streams at columns 6 (low) and 36 (high), ridge at column 28
        profile = [
            j <= 6 ? 6.0 - j : j <= 28 ? 10 * (j - 6) / 22 :
            j <= 36 ? 10 - 5 * (j - 28) / 8 : 5.0 + (j - 36) for j in 1:41
        ]
        ridge = [profile[j] for i in 1:15, j in 1:41]
        streams = [j == 6 || j == 36 for i in 1:15, j in 1:41]
        flat = ones(size(ridge))
        open = relative_elevation(ridge, streams; method = Spread(friction = flat, downhill = false), cellsize = unit)
        down = relative_elevation(ridge, streams; method = Spread(friction = flat, downhill = true), cellsize = unit)
        barrier = [j == 28 for i in 1:15, j in 1:41]
        walled = relative_elevation(
            ridge,
            streams;
            method = Spread(; friction = flat, downhill = false, barrier),
            cellsize = unit,
        )
        @test all(open[:, 26] .≈ 10)    # reached from the other valley, over the ridge
        @test all(down[:, 26] .≈ 20)    # water only flows downhill: from its own valley
        @test all(walled[:, 26] .≈ 20)  # the barrier blocks the ridge
        @test all(down[:, 30] .≈ 6)

        # FastSweeping cannot honour the downhill constraint
        @test_throws ArgumentError relative_elevation(
            valley,
            stream;
            method = Spread(method = Geomorphometry.FastSweeping()),
            cellsize = unit,
        )
    end
```

**Step 2: Run the tests.** Expected: `UndefVarError: Spread`.

**Step 3: Implement** — append to `src/relative_elevation.jl`:

```julia
"""
    Spread(; method=Tomlin(), flow=D8(), threshold=1e6, friction=nothing, barrier=nothing, downhill=true)

Relative elevation as the friction distance ([`spread`](@ref)) from the drainage cells, as
method for [`relative_elevation`](@ref). The default `friction` is the tangent of the slope
(rise over run) of the depression-filled DEM, so a path costs at least the height it climbs,
and exactly that along the steepest ascent [tomlin1983digital](@cite).

# Arguments
- `method`: spread method, [`Tomlin`](@ref), [`Eastman`](@ref) or [`FastSweeping`](@ref).
- `flow`, `threshold`: flow direction method and upslope area (in m²) that define the drainage
  cells when no drainage mask is given.
- `friction`: friction per cell, or `nothing` for the slope of the filled DEM.
- `barrier`: mask of impassable cells, such as drainage divides or dikes.
- `downhill`: only spread to cells that are not lower on the filled DEM, because water only
  flows downhill to the drainage. This prevents spreading over a ridge into the next valley.
  Not supported by `FastSweeping`.

The first step from a drainage cell averages the friction of both cells, so cells next to the
drainage are lower by about half their slope times the cell size. Cells that are not reached
are `NaN`.
"""
Base.@kwdef struct Spread{M <: SpreadMethod, F <: FlowDirectionMethod, T <: Real, R, B} <: RelativeElevationMethod
    method::M = Tomlin()
    flow::F = D8()
    threshold::T = 1.0e6
    friction::R = nothing
    barrier::B = nothing
    downhill::Bool = true
end

function _relative_elevation(m::Spread, dem::AbstractMatrix, drainage, cellsize)
    filled = filldepressions(dem)
    stream = isnothing(drainage) ? _drainage(m.flow, m.threshold, dem, cellsize) : drainage
    friction = isnothing(m.friction) ? _slopefriction(filled, cellsize) : Float64.(m.friction)
    isnothing(m.barrier) || (friction[m.barrier] .= Inf)
    friction[.!isfinite.(dem)] .= Inf
    elevation = m.downhill ? filled : nothing
    output = spread(stream, 0.0, friction; method = m.method, cellsize, elevation)
    output[.!isfinite.(output) .| .!isfinite.(dem)] .= NaN
    return output
end

# Rise over run of the filled DEM; impassable outside the data, 1 where the slope is undefined.
function _slopefriction(filled, cellsize)
    s = slope(filled; cellsize)
    friction = similar(filled, Float64)
    for i in eachindex(friction)
        friction[i] = if !isfinite(filled[i])
            Inf
        elseif isfinite(s[i])
            tand(min(s[i], 89.9)) + 1.0e-5
        else
            1.0
        end
    end
    return friction
end
```

**Step 4: Run the tests.** Expected: pass.

**Step 5: Commit**

```bash
git add src/relative_elevation.jl src/Geomorphometry.jl test/relative_elevation.jl
git commit -m "Add Spread relative elevation with slope friction and downhill constraint."
```

---

### Task 7: Documentation and changelog

**Files:**
- Modify: `docs/src/refs.bib` (two entries)
- Modify: `docs/src/usage.md` (append a section at the end)
- Modify: `CHANGELOG.md` (`## [Unreleased]` → `## Added`)

**Step 1: Bibliography** — append to `docs/src/refs.bib`:

```bibtex
@article{tesfaExtractionHydrologicalProximity2011,
  title   = {Extraction of Hydrological Proximity Measures from {{DEMs}} Using Parallel Processing},
  author  = {Tesfa, Teklu K. and Tarboton, David G. and Watson, Daniel W. and Schreuders, Kimberly A. T. and Baker, Matthew E. and Wallace, Robert M.},
  year    = {2011},
  journal = {Environmental Modelling \& Software},
  volume  = {26},
  number  = {12},
  pages   = {1696--1709},
  doi     = {10.1016/j.envsoft.2011.07.018}
}

@article{felzenszwalbDistanceTransformsSampled2012,
  title   = {Distance Transforms of Sampled Functions},
  author  = {Felzenszwalb, Pedro F. and Huttenlocher, Daniel P.},
  year    = {2012},
  journal = {Theory of Computing},
  volume  = {8},
  number  = {1},
  pages   = {415--428},
  doi     = {10.4086/toc.2012.v008a019}
}
```

**Step 2: Usage section** — append to `docs/src/usage.md`:

````markdown
## Relative elevation
A relative elevation model (REM) gives the height of each cell above the drainage network.
[`relative_elevation`](@ref) takes a `method`, which itself takes the flow direction or spread
method to use.

:::tabs

== HAND
```@example plots
hand = relative_elevation(dtm; method = HAND(method = FD8(), threshold = 1e5))
hand[mask] .= NaN32  # ignore nodata areas for plotting
heatmap(hand, colormap = :deep, colorrange = (0, 50))
```

== Spread
```@example plots
rem = relative_elevation(dtm; method = Spread(threshold = 1e5))
rem[mask] .= NaN32  # ignore nodata areas for plotting
heatmap(rem, colormap = :deep, colorrange = (0, 50))
```

== Nearest
```@example plots
near = relative_elevation(dtm; method = Nearest(threshold = 1e5))
near[mask] .= NaN32  # ignore nodata areas for plotting
heatmap(near, colormap = :deep, colorrange = (0, 50))
```

:::
````

Check first that `dtm` and `mask` are defined in the `@setup plots` block and the
`## Cost distance` section of `docs/src/usage.md` (they are used there). If `dtm` contains
missing values, convert it as in that section.

**Step 3: Changelog** — under `## [Unreleased]`, `## Added`:

```markdown
- Added `relative_elevation` with the methods `HAND`, `Spread` and `Nearest`. `HAND` combines multiple flow directions with `FlowWeighted`, `Minimum` or `Maximum`; cells whose flow leaves the grid without reaching drainage are `NaN`.
- Added an `elevation` keyword to `spread` (`Tomlin`, `Eastman`) to only accumulate cost uphill from the sources.
```

**Step 4: Commit**

```bash
git add docs/src/refs.bib docs/src/usage.md CHANGELOG.md
git commit -m "Document relative_elevation."
```

---

### Task 8: Format and verify

**Step 1: Format** the new and changed source files with the repo config (JuliaFormatter in a
temporary environment, never the global one):

```julia
using JuliaFormatter
for f in ("src/relative_elevation.jl", "src/spread.jl", "ext/GeomorphometryEikonalExt.jl", "test/relative_elevation.jl")
    format(f)
end
```

`test/runtests.jl` on `main` is not formatter-clean: do not format it as a whole.

**Step 2: Run the full test suite.** Expected: all pass, 0 failures, 0 errors (Aqua and
ExplicitImports included). If ExplicitImports flags a new non-public qualified access, use an
explicit import from `Geomorphometry` internals instead of widening the ignore list.

**Step 3: Smoke test on real data** (optional, not committed): the Lahn subset of the Rhine
COP30 DEM in the scratchpad; `HAND(method = FD8())`, `Spread()`, `Nearest()` with
`threshold = 2e6` should give medians near 43, 45 and 37 m.

**Step 4: Commit** any formatting changes:

```bash
git add -u
git commit -m "Format relative elevation code."
```

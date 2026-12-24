# Relative Elevation Implementation Plan

> **For Claude:** REQUIRED SUB-SKILL: Use superpowers:executing-plans to implement this plan task-by-task.

**Goal:** Add `relative_elevation(dem[, drainage]; method)` with the methods `HAND`, `Spread` and `Nearest`, built from the existing method structs, plus the parameterless aggregations `FlowWeighted`, `Minimum` and `Maximum`.

**Architecture:** All new code goes in a new file `src/relative_elevation.jl`; `src/hydrology.jl` and `src/spread.jl` are not changed (five open PRs touch `hydrology.jl`). Every method calls `flowaccumulation` and only uses its results: receivers are decoded from the direction field, cells are ordered so receivers come first (Kahn), and receivers are weighted by their accumulation. `Spread` builds a friction (tan(slope) of the filled DEM, `Inf` on divides between the catchments of the stream links) and calls `spread` with any spread method. `Nearest` uses an exact Euclidean feature transform. Design: `docs/plans/2026-12-16-relative-elevation-design.md`.

**Tech Stack:** Julia ≥ 1.10. Geomorphometry functions used: `flowaccumulation`, `spread`, `slope`, `filldepressions`, and the internals `eachcell`, `neighbors`, `ispit`, `_relativeindices`, `_fill_flow_depressions!`. Test, JuliaFormatter (repo `.JuliaFormatter.toml`).

**Working directory:** `.worktrees/relative-elevation` (branch `feat/relative-elevation`).

**Run the tests:** with the Julia MCP tool, `env_path` = the worktree, code `using Pkg; Pkg.test()`.
Baseline (commit `83d70ee`): `Geomorphometry | 283 283`.

All code below was run against the package before writing this plan. The D8 regression test
against `height_above_nearest_drainage` gave max |Δ| = 0.

---

### Task 1: Entry point, method type and aggregations

**Files:**
- Create: `src/relative_elevation.jl`
- Modify: `src/Geomorphometry.jl` (include after `include("geomorphon.jl")`; export line)
- Create: `test/relative_elevation.jl`
- Modify: `test/runtests.jl` (include before the final `end`)

**Step 1: Write the failing test** — create `test/relative_elevation.jl`:

```julia
@testset "relative elevation" begin
    @testset "aggregations" begin
        values, weights = [1.0, 3.0], [1.0, 3.0]
        @test Geomorphometry._aggregate(FlowWeighted(), values, weights) ≈ 2.5
        @test Geomorphometry._aggregate(Minimum(), values, weights) == 1
        @test Geomorphometry._aggregate(Maximum(), values, weights) == 3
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
    FlowAggregation

Abstract type for combining the heights reached via multiple flow directions in
[`HAND`](@ref): [`FlowWeighted`](@ref), [`Minimum`](@ref) and [`Maximum`](@ref).
"""
abstract type FlowAggregation end

"""
    FlowWeighted()

Combine the heights reached via multiple flow directions by their mean, weighted by the flow
accumulation (upslope area) of each receiving cell.
"""
struct FlowWeighted <: FlowAggregation end

"""
    Minimum()

Combine the heights reached via multiple flow directions by their minimum: the lowest rise
above any drainage reached via any direction.
"""
struct Minimum <: FlowAggregation end

"""
    Maximum()

Combine the heights reached via multiple flow directions by their maximum.
"""
struct Maximum <: FlowAggregation end

function _aggregate(::FlowWeighted, values, weights)
    total = zero(eltype(values))
    weight = zero(eltype(weights))
    for (value, w) in zip(values, weights)
        total += value * w
        weight += w
    end
    return total / weight
end
_aggregate(::Minimum, values, weights) = minimum(values)
_aggregate(::Maximum, values, weights) = maximum(values)

"""
    relative_elevation(dem; method=HAND(), cellsize=cellsize(dem))
    relative_elevation(dem, drainage::AbstractArray{Bool}; method=HAND(), cellsize=cellsize(dem))

Relative elevation model (REM): the height of each cell above the drainage network. Without a
`drainage` mask, the drainage cells have an upslope area of at least the `threshold` (in m²)
of `method`. Cells that are not connected to the drainage are `NaN`.

Methods:
- [`HAND`](@ref): height above the drainage reached by following the flow directions.
- [`Spread`](@ref): friction distance from the drainage over the slope, not across divides.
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
```

The default `method = HAND()` is only evaluated when `relative_elevation` is called, so it may
refer to `HAND` before Task 3 defines it.

In `src/Geomorphometry.jl` add `include("relative_elevation.jl")` after
`include("geomorphon.jl")` and the export line

```julia
export relative_elevation, FlowWeighted, Minimum, Maximum
```

Tasks 3, 4 and 5 add `HAND`, `Nearest` and `Spread` to this line; exporting them earlier fails
Aqua's undefined-exports check.

**Step 4: Run the tests.** Expected: all pass (286).

**Step 5: Commit**

```bash
git add src/relative_elevation.jl src/Geomorphometry.jl test/relative_elevation.jl test/runtests.jl
git commit -m "Add relative_elevation entry point and flow aggregations."
```

---

### Task 2: Receivers, dominant receiver and order from a direction field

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

    @testset "receivers from a direction field" begin
        for flow in (D8(), DInf(), FD8())
            acc, flowdirs = flowaccumulation(wavy; method = flow, cellsize = unit)
            R = Geomorphometry.eachcell(wavy)
            L = Geomorphometry._linearindices(wavy)
            order = Geomorphometry._receiver_order(wavy, flowdirs, R, L, unit)
            dominant = Geomorphometry._dominant_receivers(flowdirs, acc, R, L, unit)
            @test length(order) == length(wavy)
            position = zeros(Int, length(wavy))
            position[order] .= eachindex(order)
            receivers = Vector{eltype(R)}(undef, 8)
            # Every cell comes after its receivers, and the dominant receiver is the
            # receiver with the largest accumulation.
            @test all(eachindex(wavy)) do i
                k = Geomorphometry._receivers!(receivers, flowdirs[i], R[i], unit)
                k == 0 && return dominant[i] == 0
                indices = [L[receivers[q]] for q in 1:k]
                all(j -> position[j] < position[i], indices) &&
                    dominant[i] in indices && acc[dominant[i]] == maximum(acc[indices])
            end
        end
    end
```

**Step 2: Run the tests.** Expected: `UndefVarError: _linearindices`.

**Step 3: Implement** — append to `src/relative_elevation.jl`:

```julia
function _linearindices(dem)
    L = similar(dem, Int)
    L .= LinearIndices(dem)
    return L
end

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

# Linear index of the receiver with the largest flow accumulation, 0 for outlets.
function _dominant_receivers(flowdirs, acc, R, L, cellsize)
    dominant = zeros(Int, length(R))
    receivers = Vector{eltype(R)}(undef, 8)
    for i in eachindex(dominant)
        k = _receivers!(receivers, flowdirs[i], R[i], cellsize)
        k == 0 && continue
        best = L[receivers[1]]
        for q in 2:k
            j = L[receivers[q]]
            acc[j] > acc[best] && (best = j)
        end
        dominant[i] = best
    end
    return dominant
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

**Step 4: Run the tests.** Expected: pass.

**Step 5: Commit**

```bash
git add src/relative_elevation.jl test/relative_elevation.jl
git commit -m "Order cells and find dominant receivers from a direction field."
```

---

### Task 3: `HAND`

**Files:**
- Modify: `src/relative_elevation.jl`
- Modify: `src/Geomorphometry.jl` (add `HAND` to the export line)
- Test: `test/relative_elevation.jl`

**Step 1: Write the failing tests** — add inside `@testset "relative elevation"`:

```julia
    # V-shaped valley draining to the outlet (1, c), with a high rim around it.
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
            # Within two valley slopes (1% each) of the lateral height
            @test all(abs.(h[interior] .- lateral[interior]) .<= 0.02 .* lateral[interior] .+ 1e-9)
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

**Step 2: Run the tests.** Expected: `UndefVarError: HAND`.

**Step 3: Implement** — add `HAND` to the export line and append to `src/relative_elevation.jl`:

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
[`FlowWeighted`](@ref), [`Minimum`](@ref) or [`Maximum`](@ref). Cells whose flow leaves the
grid without reaching drainage are `NaN`.
"""
Base.@kwdef struct HAND{M <: FlowDirectionMethod, T <: Real, A <: FlowAggregation} <:
                   RelativeElevationMethod
    method::M = DInf()
    threshold::T = 1.0e6  # a type parameter, so `threshold = 200` works too
    aggregate::A = FlowWeighted()
end

function _relative_elevation(m::HAND, dem, drainage, cellsize)
    acc, flowdirs = flowaccumulation(dem; method = m.method, cellsize)
    R = eachcell(dem)
    L = _linearindices(dem)
    order = _receiver_order(dem, flowdirs, R, L, cellsize)
    stream = if isnothing(drainage)
        stream = acc .>= m.threshold
        # Keep the network connected to the outlet along the dominant receiver.
        dominant = _dominant_receivers(flowdirs, acc, R, L, cellsize)
        for i in Iterators.reverse(order)
            stream[i] && dominant[i] > 0 && (stream[dominant[i]] = true)
        end
        stream
    else
        drainage
    end

    filled = similar(dem, promote_type(Float32, eltype(dem)))
    _fill_flow_depressions!(filled, order, flowdirs, R, dem, cellsize)
    output = fill!(similar(filled), NaN)
    receivers = Vector{eltype(R)}(undef, 8)
    values = Vector{eltype(output)}(undef, 8)
    weights = Vector{eltype(acc)}(undef, 8)
    for i in order
        isfinite(filled[i]) || continue
        if stream[i]
            output[i] = 0
            continue
        end
        k = _receivers!(receivers, flowdirs[i], R[i], cellsize)
        n = 0
        for q in 1:k
            d = L[receivers[q]]
            value = output[d] + filled[i] - filled[d]
            isfinite(value) || continue
            n += 1
            values[n] = value
            weights[n] = acc[d]
        end
        # No receiver with a height: the flow leaves the grid without reaching drainage.
        n > 0 && (output[i] = _aggregate(m.aggregate, view(values, 1:n), view(weights, 1:n)))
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

### Task 4: `Nearest`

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

**Step 3: Implement** — add `Nearest` to the export line and append to `src/relative_elevation.jl`:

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
    stream = if isnothing(drainage)
        acc, _ = flowaccumulation(dem; method = m.flow, cellsize)
        acc .>= m.threshold
    else
        drainage
    end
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

### Task 5: `Spread`

**Files:**
- Modify: `src/relative_elevation.jl`
- Modify: `src/Geomorphometry.jl` (add `Spread` to the export line)
- Test: `test/relative_elevation.jl`

**Step 1: Write the failing tests** — add inside `@testset "relative elevation"`:

```julia
    # Two valleys (floors 0 and 5, ridge of 10 at column 28) sloping 1% to the outlets
    # (1, 6) and (1, 36), with a high rim elsewhere.
    function two_valleys(; n = 21)
        profile = [
            j <= 6 ? 6.0 - j : j <= 28 ? 10 * (j - 6) / 22 :
            j <= 36 ? 10 - 5 * (j - 28) / 8 : 5.0 + (j - 36) for j in 1:41
        ]
        dem = [profile[j] + 0.01 * (i - 1) for i in 1:n, j in 1:41]
        for i in 1:n, j in 1:41
            onrim = i == 1 || i == n || j == 1 || j == 41
            onrim && !(i == 1 && (j == 6 || j == 36)) && (dem[i, j] += 100)
        end
        streams = [j == 6 || j == 36 for i in 1:n, j in 1:41]
        return dem, streams, profile
    end

    @testset "Spread" begin
        # tan(slope) friction: the height climbed, within half a cell of relief
        dem, stream, lateral, _ = rimmed_valley()
        s = relative_elevation(dem, stream; method = Spread(), cellsize = unit)
        inner = falses(size(dem))
        inner[3:(end - 2), 3:(end - 2)] .= true
        @test all(iszero, s[stream])
        @test all(abs.(s[inner] .- lateral[inner]) .<= 0.6)

        # Column 26 drains to the low valley: its height above that stream (9.1), not the
        # cheaper climb over the ridge from the high valley (5.9).
        dem, streams, profile = two_valleys()
        r = relative_elevation(dem, streams; method = Spread(), cellsize = unit)
        @test all(abs.(r[3:19, 26] .- profile[26]) .<= 0.6)
        @test all(isfinite, r[2:(end - 1), 2:(end - 1)])  # divide cells get a value too

        # Only the friction changes, so any spread method works
        f = relative_elevation(
            dem,
            streams;
            method = Spread(method = Geomorphometry.FastSweeping()),
            cellsize = unit,
        )
        inner = falses(size(dem))
        inner[3:(end - 2), 3:(end - 2)] .= true
        @test isapprox(f[inner], r[inner]; rtol = 0.1)
    end
```

(`Geomorphometry.FastSweeping` is qualified because Eikonal exports the same name; the test
file runs after `import Eikonal` in `test/runtests.jl`.)

**Step 2: Run the tests.** Expected: `UndefVarError: Spread`.

**Step 3: Implement** — add `Spread` to the export line and append to `src/relative_elevation.jl`:

```julia
"""
    Spread(; method=Tomlin(), flow=D8(), threshold=1e6)

Relative elevation as the friction distance ([`spread`](@ref)) from the drainage cells, as
method for [`relative_elevation`](@ref), with spread `method` [`Tomlin`](@ref),
[`Eastman`](@ref) or [`FastSweeping`](@ref) [tomlin1983digital](@cite).

The friction is the tangent of the slope (rise over run) of the depression-filled DEM, so a
path costs at least the height it climbs, and exactly that along the steepest ascent. Water
does not flow over a ridge into the next valley, so the divides between the catchments of the
stream links are impassable. `flow` and `threshold` (in m²) define the stream network and its
catchments; a drainage mask replaces the network. Divide cells get the cost of their cheapest
step from a neighbour.

The first step from a drainage cell averages the friction of both cells, so cells next to the
drainage are lower by about half their slope times the cell size. Cells that are not reached,
such as catchments that leave the grid without drainage, are `NaN`.
"""
Base.@kwdef struct Spread{M <: SpreadMethod, F <: FlowDirectionMethod, T <: Real} <:
                   RelativeElevationMethod
    method::M = Tomlin()
    flow::F = D8()
    threshold::T = 1.0e6
end

function _relative_elevation(m::Spread, dem::AbstractMatrix, drainage, cellsize)
    acc, flowdirs = flowaccumulation(dem; method = m.flow, cellsize)
    stream = isnothing(drainage) ? acc .>= m.threshold : drainage
    R = eachcell(dem)
    L = _linearindices(dem)
    order = _receiver_order(dem, flowdirs, R, L, cellsize)
    dominant = _dominant_receivers(flowdirs, acc, R, L, cellsize)
    labels = _link_catchments(stream, order, dominant)
    divide = _divides(labels, stream, dem)

    slopefriction = _slopefriction(filldepressions(dem), cellsize)
    friction = copy(slopefriction)
    friction[divide] .= Inf
    output = spread(stream, 0.0, friction; method = m.method, cellsize)
    _reach_divides!(output, divide, slopefriction, dem, cellsize)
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

# Label the catchment of each stream link. A link starts at an outlet or where streams join.
function _link_catchments(stream, order, dominant)
    inflow = zeros(Int8, length(dominant))
    for i in eachindex(dominant)
        d = dominant[i]
        stream[i] && d > 0 && stream[d] && (inflow[d] += 1)
    end
    labels = similar(stream, Int)
    fill!(labels, 0)
    next = 0
    for i in order  # receivers first
        d = dominant[i]
        if d == 0 || (stream[i] && (!stream[d] || inflow[d] > 1))
            next += 1
            labels[i] = next
        else
            labels[i] = labels[d]
        end
    end
    return labels
end

# Cells (not drainage) next to a cell of another catchment.
function _divides(labels, stream, dem)
    divide = falses(size(dem))
    for cell in CartesianIndices(dem)
        stream[cell] && continue
        for neighbor in neighbors(dem, cell)
            if labels[neighbor] != labels[cell]
                divide[cell] = true
                break
            end
        end
    end
    return divide
end

# Divide cells cannot be crossed, but get the cost of the cheapest step from a neighbour.
function _reach_divides!(output, divide, friction, dem, cellsize)
    δx, δy = abs.(cellsize)
    for cell in CartesianIndices(dem)
        divide[cell] || continue
        best = oftype(output[cell], Inf)
        for neighbor in neighbors(dem, cell)
            divide[neighbor] && continue
            isfinite(output[neighbor]) || continue
            a, b = Tuple(cell - neighbor)
            step = hypot(a * δx, b * δy) * (friction[cell] + friction[neighbor]) / 2
            best = min(best, output[neighbor] + step)
        end
        output[cell] = best
    end
    return output
end
```

**Step 4: Run the tests.** Expected: pass.

**Step 5: Commit**

```bash
git add src/relative_elevation.jl src/Geomorphometry.jl test/relative_elevation.jl
git commit -m "Add Spread relative elevation with slope friction and impassable divides."
```

---

### Task 6: Documentation and changelog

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

Check first that `dtm` and `mask` are defined in the `@setup plots` block and used in the
`## Cost distance` section of `docs/src/usage.md`; follow the same conversion if `dtm` has
missing values.

**Step 3: Changelog** — under `## [Unreleased]`, `## Added`:

```markdown
- Added `relative_elevation` with the methods `HAND`, `Spread` and `Nearest`. `HAND` combines multiple flow directions with `FlowWeighted`, `Minimum` or `Maximum`; cells whose flow leaves the grid without reaching drainage are `NaN`. `Spread` uses the slope of the filled DEM as friction and does not cross the divides between stream catchments.
```

**Step 4: Commit**

```bash
git add docs/src/refs.bib docs/src/usage.md CHANGELOG.md
git commit -m "Document relative_elevation."
```

---

### Task 7: Format and verify

**Step 1: Format** the new files with the repo config (JuliaFormatter in a temporary
environment, never the global one):

```julia
using JuliaFormatter
format("src/relative_elevation.jl")
format("test/relative_elevation.jl")
```

`test/runtests.jl` on `main` is not formatter-clean: do not format it as a whole.

**Step 2: Run the full test suite.** Expected: all pass, 0 failures, 0 errors (Aqua and
ExplicitImports included). If ExplicitImports flags a new non-public qualified access, use an
explicit import of the `Geomorphometry` internal instead of widening the ignore list.

**Step 3: Smoke test on real data** (optional, not committed): the Lahn subset of the Rhine
COP30 DEM in the session scratchpad, with `threshold = 2e6`. Expect medians near 43 m
(`HAND(method = FD8())`), 45 m (`Spread()`) and 37 m (`Nearest()`).

**Step 4: Commit** any formatting changes:

```bash
git add -u
git commit -m "Format relative elevation code."
```

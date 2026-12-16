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

Combine the heights reached via multiple flow directions by their maximum: the highest rise
above any drainage reached via any direction.
"""
struct Maximum <: FlowAggregation end

function _aggregate(::FlowWeighted, values, weights)
    total = zero(promote_type(eltype(values), eltype(weights)))
    weight = zero(eltype(weights))
    for (value, w) in zip(values, weights)
        total += value * w
        weight += w
    end
    return total / weight
end
_aggregate(::Minimum, values, weights) = minimum(values)
_aggregate(::Maximum, values, weights) = maximum(values)

# `_relative_elevation(method, dem, drainage, cellsize)`: `drainage` is `nothing` or a boolean
# mask with the axes of `dem`. Returns a floating-point array like `dem`, `NaN` where unreached.
function _relative_elevation end

"""
    relative_elevation(dem; method=HAND(), cellsize=cellsize(dem))
    relative_elevation(dem, drainage::AbstractArray{Bool}; method=HAND(), cellsize=cellsize(dem))

Relative elevation model (REM): the height of each cell above the drainage network. Without a
`drainage` mask, the drainage cells are the cells with an upslope area of at least the
`threshold` (in m²) of `method`; [`HAND`](@ref) and [`Spread`](@ref) extend them downstream
so that the network is connected. A `drainage` mask is `true` on the drainage cells and must
have the axes of `dem`. `cellsize` scales the horizontal distances and is derived from `dem`
by default. Cells that are not connected to the drainage are `NaN`.

Methods:
- [`HAND`](@ref): height above the drainage reached by following the flow directions.
- [`Spread`](@ref): friction distance from the drainage over the slope, not across divides.
- [`Nearest`](@ref): height above the nearest drainage cell in a straight line.

A method can also be called directly: `HAND()(dem)` equals `relative_elevation(dem; method = HAND())`,
and `HAND()(dem, drainage)` equals `relative_elevation(dem, drainage; method = HAND())`.
"""
relative_elevation(
    dem;
    method::RelativeElevationMethod = HAND(),
    cellsize = cellsize(dem),
) = _relative_elevation(method, dem, nothing, cellsize)
function relative_elevation(
    dem,
    drainage::AbstractArray{Bool};
    method::RelativeElevationMethod = HAND(),
    cellsize = cellsize(dem),
)
    axes(drainage) == axes(dem) || throw(
        DimensionMismatch(
            "drainage has axes $(axes(drainage)), but dem has axes $(axes(dem))",
        ),
    )
    any(drainage .& isfinite.(dem)) || @warn(
        "The drainage mask has no cell with a finite elevation; the result is all NaN."
    )
    return _relative_elevation(method, dem, drainage, cellsize)
end

(method::RelativeElevationMethod)(dem, args...; cellsize = cellsize(dem)) =
    relative_elevation(dem, args...; method, cellsize)

# Drainage cells from the flow accumulation: an upslope area of at least `threshold` (m²).
function _threshold_network(acc, threshold)
    network = acc .>= threshold
    any(network) || @warn(
        "No drainage cells: no upslope area reaches the threshold of $(threshold) m². " *
        "Lower the threshold or check the cellsize."
    )
    return network
end

const _MAX_RECEIVERS = 8  # receivers per cell on a grid with eight neighbours

function _linearindices(dem)
    L = similar(dem, Int)
    L .= LinearIndices(dem)
    return L
end

# Store the receivers of `cell` in `receivers` and return their number. `receivers` must hold
# at least `_MAX_RECEIVERS` cells. `cellsize` must be the one passed to `flowaccumulation`,
# because its signs orient the directions.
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

# Linear index of the receiver with the largest flow accumulation, 0 for outlets. Ties go to
# the first receiver in the order in which the direction is decoded.
function _dominant_receivers(flowdirs, acc, R, L, cellsize)
    dominant = zeros(Int, length(R))
    receivers = Vector{eltype(R)}(undef, _MAX_RECEIVERS)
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

# Mark the dominant receiver of every stream cell as stream, so the network stays connected
# down to an outlet. `order` lists receivers first, so in reverse every donor comes first.
function _burn_dominant!(stream, order, dominant)
    for i in Iterators.reverse(order)
        stream[i] && dominant[i] > 0 && (stream[dominant[i]] = true)
    end
    return stream
end

# Linear indices in an order in which every cell comes after all of its receivers. Throws if
# some cells drain into a cycle or outside the grid. Assumes that `neighbors` is symmetric: a
# receiver lists its donors as neighbours.
function _receiver_order(dem, flowdirs, R, L, cellsize)
    n = length(R)
    pending = zeros(Int8, n)
    queue = Vector{Int}(undef, n)
    receivers = Vector{eltype(R)}(undef, _MAX_RECEIVERS)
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
    tail == n || error(
        "Flow directions do not form an acyclic graph within the grid: ",
        n - tail,
        " of ",
        n,
        " cells drain into a cycle or outside the grid.",
    )
    return queue
end

"""
    HAND(; method=DInf(), threshold=1e6, aggregate=FlowWeighted())

Height Above Nearest Drainage [nobreHeightNearestDrainage2011](@cite) as method for
[`relative_elevation`](@ref). Follows the flow directions of `method` ([`D8`](@ref),
[`DInf`](@ref) or [`FD8`](@ref)) over the depression-filled DEM from each cell to a drainage
cell. Without a drainage mask, the drainage cells are the cells with an upslope area of at
least `threshold` (in m²). This network is extended downstream along the dominant receiver
(the receiver with the largest flow accumulation) of each drainage cell, so that it stays
connected down to an outlet.

With multiple flow directions, `aggregate` combines the heights reached via each direction,
like the statistics of [Tesfa et al. (2011)](@cite tesfaExtractionHydrologicalProximity2011):
[`FlowWeighted`](@ref), [`Minimum`](@ref) or [`Maximum`](@ref). Directions whose flow leaves
the grid without reaching drainage are ignored, so a cell is `NaN` only if none of its
directions reaches drainage. `NaN` cells in the DEM get `NaN`, but
[`flowaccumulation`](@ref) routes them like data cells, so their area counts towards
`threshold`: nodata next to the data, such as the sea along a coast, can make cells
drainage. Crop nodata borders first, or give a drainage mask.

Differences from [`height_above_nearest_drainage`](@ref): cells whose flow leaves the grid
without reaching drainage are `NaN` instead of 0, the default `threshold` is 1e6 m² instead
of 100 m², multiple flow directions are combined with [`FlowWeighted`](@ref) by default
instead of by their minimum, and for [`DInf`](@ref) and [`FD8`](@ref) the network is
extended along the dominant receiver instead of along the priority-flood path.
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
        network = _threshold_network(acc, m.threshold)
        _burn_dominant!(network, order, _dominant_receivers(flowdirs, acc, R, L, cellsize))
    else
        drainage
    end

    filled = similar(dem, promote_type(Float32, eltype(dem)))
    _fill_flow_depressions!(filled, order, flowdirs, R, dem, cellsize)
    output = fill!(similar(filled), NaN)
    receivers = Vector{eltype(R)}(undef, _MAX_RECEIVERS)
    values = Vector{eltype(output)}(undef, _MAX_RECEIVERS)
    weights = Vector{eltype(acc)}(undef, _MAX_RECEIVERS)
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
        n > 0 &&
            (output[i] = _aggregate(m.aggregate, view(values, 1:n), view(weights, 1:n)))
    end
    return output
end

"""
    Nearest(; flow=D8(), threshold=1e6)

Height above the nearest drainage cell in a straight line, as method for
[`relative_elevation`](@ref): a single-neighbour version of the interpolation in RiverREM.
Uses an exact Euclidean distance transform [felzenszwalbDistanceTransformsSampled2012](@cite),
also for cells that are not square. `flow` and `threshold` (in m²) define the drainage cells
when no drainage mask is given. Drainage cells without a finite elevation are ignored, and
`NaN` cells in the DEM give `NaN`. As for [`HAND`](@ref), the area of `NaN` cells counts
towards `threshold`. The nearest drainage cell can lie in another valley, and cells below it
get negative values.
"""
Base.@kwdef struct Nearest{F <: FlowDirectionMethod, T <: Real} <: RelativeElevationMethod
    flow::F = D8()
    threshold::T = 1.0e6
end

function _relative_elevation(m::Nearest, dem::AbstractMatrix, drainage, cellsize)
    stream = if isnothing(drainage)
        acc, _ = flowaccumulation(dem; method = m.flow, cellsize)
        _threshold_network(acc, m.threshold)
    else
        drainage
    end
    nearest = _nearest_feature(stream .& isfinite.(dem), cellsize)
    output = similar(dem, promote_type(Float32, eltype(dem)))
    T = eltype(output)
    for i in eachindex(output)
        output[i] = iszero(nearest[i]) ? T(NaN) : T(dem[i]) - T(dem[nearest[i]])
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

"""
    Spread(; method=Tomlin(), flow=D8(), threshold=1e6)

Relative elevation as the friction distance ([`spread`](@ref)) from the drainage cells, as
method for [`relative_elevation`](@ref), with spread `method` [`Tomlin`](@ref)
[tomlin1983digital](@cite), [`Eastman`](@ref) or [`FastSweeping`](@ref). `FastSweeping`
needs `import Eikonal` and square cells.

The friction is the tangent of the slope (rise over run) of the depression-filled DEM, so a
path costs at least the height it climbs, and exactly that along the steepest ascent. Next to
nodata, where the slope is undefined, the friction is the rise over run to the steepest finite
neighbour.

Water does not flow over a ridge into the next valley, so the cost of a cell comes from paths
within the catchment of its link of the drainage. The flow directions of `flow` define the
catchments: each cell drains through its receiver with the largest flow accumulation among
those whose flow reaches drainage. With a drainage mask, each connected part of the mask is one
link, and `threshold` is not used. Without one, the drainage cells are the cells with an
upslope area of at least `threshold` (in m²), extended downstream along the dominant receiver
as for [`HAND`](@ref), and a new link starts where at least two tributaries with an upslope
area of at least `threshold` join. Drainage cells without a finite elevation are ignored.
`NaN` cells in the DEM give `NaN`, but their area counts towards `threshold`, as for
[`HAND`](@ref).

The divides between the catchments are impassable for the spread. Afterwards, each cell takes
the cost of its cheapest step from a neighbour in the same catchment, until no cost gets lower,
so the cost of a cell is that of the cheapest path within its own catchment (exactly so for
`Tomlin`; `FastSweeping` can be lower than paths between cell centres). Each step averages the
friction of both cells, so cells next to the drainage are lower by about half their slope
times the cell size. Cells whose flow leaves the grid without reaching drainage are `NaN`, as
for [`HAND`](@ref): this includes most cells along the grid border, as each border cell is its
own outlet.
"""
Base.@kwdef struct Spread{M <: SpreadMethod, F <: FlowDirectionMethod, T <: Real} <:
                   RelativeElevationMethod
    method::M = Tomlin()
    flow::F = D8()
    threshold::T = 1.0e6
end

function _relative_elevation(m::Spread, dem::AbstractMatrix, drainage, cellsize)
    (; stream, labels, divide, friction) = _spread_setup(m, dem, drainage, cellsize)
    blocked = copy(friction)
    blocked[divide] .= Inf
    cost = spread(stream, 0.0, blocked; method = m.method, cellsize)
    _relax!(cost, .!stream .& isfinite.(dem), labels, friction, dem, cellsize)
    output = similar(dem, promote_type(Float32, eltype(dem)))
    T = eltype(output)
    for i in eachindex(output)
        output[i] = isfinite(dem[i]) && isfinite(cost[i]) ? T(cost[i]) : T(NaN)
    end
    return output
end

# The drainage cells, the catchment label of each cell, the divide cells and the slope friction.
function _spread_setup(m::Spread, dem, drainage, cellsize)
    acc, flowdirs = flowaccumulation(dem; method = m.flow, cellsize)
    R = eachcell(dem)
    L = _linearindices(dem)
    order = _receiver_order(dem, flowdirs, R, L, cellsize)
    network = if isnothing(drainage)
        dominant = _dominant_receivers(flowdirs, acc, R, L, cellsize)
        _burn_dominant!(_threshold_network(acc, m.threshold), order, dominant)
    else
        drainage
    end
    stream = network .& isfinite.(dem)
    receiver = _link_receivers(flowdirs, acc, stream, order, R, L, cellsize)
    links = if isnothing(drainage)
        area = _tree_area(dem, order, receiver, R, cellsize)
        _network_links(stream, order, receiver, area, m.threshold)
    else
        _mask_links(stream, dem, R, L)
    end
    labels = _link_catchments(stream, order, receiver, links)
    filled = similar(dem, promote_type(Float32, eltype(dem)))
    _fill_flow_depressions!(filled, order, flowdirs, R, dem, cellsize)
    return (;
        stream,
        labels,
        divide = _divides(labels, stream, dem),
        friction = _slopefriction(filled, cellsize),
    )
end

# Linear index of the receiver through which each cell joins a catchment: the receiver with the
# largest flow accumulation among those whose flow reaches drainage, or else among all (0 for
# outlets). This is the dominant receiver for flow directions with a single receiver.
function _link_receivers(flowdirs, acc, stream, order, R, L, cellsize)
    reaches = falses(length(R))
    receiver = zeros(Int, length(R))
    receivers = Vector{eltype(R)}(undef, _MAX_RECEIVERS)
    for i in order  # receivers first
        k = _receivers!(receivers, flowdirs[i], R[i], cellsize)
        best = draining = 0
        for q in 1:k
            j = L[receivers[q]]
            (best == 0 || acc[j] > acc[best]) && (best = j)
            reaches[j] && (draining == 0 || acc[j] > acc[draining]) && (draining = j)
        end
        receiver[i] = draining > 0 ? draining : best
        reaches[i] = stream[i] || draining > 0
    end
    return receiver
end

# Upslope area (m²) along a single receiver per cell, so that the areas form a tree.
function _tree_area(dem, order, receiver, R, cellsize)
    area = [Float64(cellarea(dem, cell; cellsize)) for cell in R]
    for i in Iterators.reverse(order)  # donors first
        d = receiver[i]
        d > 0 && (area[d] += area[i])
    end
    return area
end

# Link of each drainage cell of a threshold network (0 elsewhere). A drainage cell continues the
# link of the first drainage cell downstream. A link starts at a drainage cell without drainage
# downstream, and at each of at least two drainage donors with an upslope `area` of at least
# `minarea` that join.
function _network_links(stream, order, receiver, area, minarea)
    below = zeros(Int, length(receiver))  # first drainage cell downstream, 0 if none
    for i in order  # receivers first
        d = receiver[i]
        d > 0 && (below[i] = stream[d] ? d : below[d])
    end
    tributaries = zeros(UInt8, length(receiver))  # counted up to 2
    for i in eachindex(receiver)
        s = below[i]
        stream[i] &&
            s > 0 &&
            area[i] >= minarea &&
            tributaries[s] < 2 &&
            (tributaries[s] += 1)
    end
    links = zeros(Int, length(receiver))
    next = 0
    for i in order
        stream[i] || continue
        s = below[i]
        split = s == 0 || (tributaries[s] > 1 && area[i] >= minarea)
        links[i] = split ? (next += 1) : links[s]
    end
    return links
end

# Link of each drainage cell of a mask (0 elsewhere): each 8-connected part of the mask.
function _mask_links(stream, dem, R, L)
    links = zeros(Int, length(R))
    next = 0
    stack = Int[]
    for i in eachindex(links)
        (stream[i] && iszero(links[i])) || continue
        links[i] = (next += 1)
        push!(stack, i)
        while !isempty(stack)
            j = pop!(stack)
            for neighbor in neighbors(dem, R[j])
                k = L[neighbor]
                (stream[k] && iszero(links[k])) || continue
                links[k] = next
                push!(stack, k)
            end
        end
    end
    return links
end

# Label the catchment of each link: drainage cells have the label of their link, and every other
# cell joins the catchment of its receiver. An outlet without drainage starts its own catchment.
function _link_catchments(stream, order, receiver, links)
    labels = similar(stream, Int)
    next = maximum(links; init = 0)
    for i in order  # receivers first
        if stream[i]
            labels[i] = links[i]
        else
            d = receiver[i]
            labels[i] = d == 0 ? (next += 1) : labels[d]
        end
    end
    return labels
end

# Cells (not drainage) next to drainage of another link, or next to a cell (not drainage) with a
# higher label. Of two neighbouring cells of different catchments, one is a divide, or both are
# drainage.
function _divides(labels, stream, dem)
    divide = falses(size(dem))
    for cell in CartesianIndices(dem)
        stream[cell] && continue
        for neighbor in neighbors(dem, cell)
            label = labels[neighbor]
            if stream[neighbor] ? label != labels[cell] : label > labels[cell]
                divide[cell] = true
                break
            end
        end
    end
    return divide
end

const _MAX_SLOPE = 89.9  # degrees, so that a vertical slope still has a finite friction
const _BASE_FRICTION = 1.0e-5  # added everywhere, so that a step over a flat still costs

# Rise over run of the filled DEM: from the slope, or to the steepest finite neighbour where the
# slope is undefined (next to nodata), or 1 without finite neighbours. Impassable outside the data.
function _slopefriction(filled, cellsize)
    s = slope(filled; cellsize)
    friction = similar(filled, Float64)
    for cell in CartesianIndices(filled)
        friction[cell] = if !isfinite(filled[cell])
            Inf
        elseif isfinite(s[cell])
            tand(min(s[cell], _MAX_SLOPE)) + _BASE_FRICTION
        else
            _steepest_rise(filled, cell, cellsize) + _BASE_FRICTION
        end
    end
    return friction
end

function _steepest_rise(filled, cell, cellsize)
    rise = -Inf
    for neighbor in neighbors(filled, cell)
        isfinite(filled[neighbor]) || continue
        distance = celldistance(filled, cell, neighbor; cellsize)
        rise = max(rise, abs(filled[neighbor] - filled[cell]) / distance)
    end
    return isfinite(rise) ? rise : 1.0
end

# Lower the cost of the `targets` to that of their cheapest step from a neighbour in the same
# catchment, sweeping in alternating directions until no cost gets lower. Only cells with a
# neighbour that got cheaper are visited again. Returns the number of sweeps, and warns if
# `limit` sweeps do not suffice: the costs are then too high, but still those of paths.
function _relax!(
    cost,
    targets,
    labels,
    friction,
    dem,
    cellsize;
    limit = 10 * maximum(size(dem)),
)
    cells = findall(targets)
    pending = copy(targets)
    for sweep in 1:limit
        changed = false
        for cell in cells
            pending[cell] || continue
            pending[cell] = false
            best = cost[cell]
            for neighbor in neighbors(dem, cell)
                labels[neighbor] == labels[cell] || continue
                distance = celldistance(dem, cell, neighbor; cellsize)
                best = min(
                    best,
                    cost[neighbor] + distance * (friction[cell] + friction[neighbor]) / 2,
                )
            end
            best < cost[cell] || continue
            cost[cell] = best
            changed = true
            for neighbor in neighbors(dem, cell)
                targets[neighbor] &&
                    labels[neighbor] == labels[cell] &&
                    (pending[neighbor] = true)
            end
        end
        changed || return sweep
        reverse!(cells)
    end
    @warn "Spread costs did not converge in $limit sweeps, so some may be too high."
    return limit
end

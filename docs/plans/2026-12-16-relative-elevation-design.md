# Relative elevation models: design

Date: 2026-12-16. Branch: `feat/relative-elevation`.

## Goal

One entry point, `relative_elevation`, for relative elevation models (REMs): the height of
each cell above a drainage network. Three methods, composed from method structs that already
exist in the package (`D8`, `DInf`, `FD8`, `Tomlin`, `Eastman`, `FastSweeping`):

| Method | Reference | Use |
|---|---|---|
| `HAND(method = FD8())` | drainage cell reached along the flow directions | hydrology, flood mapping |
| `Spread(method = Tomlin())` | friction distance from the drainage; by default the height climbed | continuous REM that respects divides |
| `Nearest()` | nearest drainage cell in a straight line (RiverREM-like) | floodplain visualisation |

## Constraints

- Open PRs #85, #90, #91, #92 and #93 all change `src/hydrology.jl`; #85 also changes
  `src/relative.jl`. No refactoring of the flow helpers now. New code lives in a new file
  `src/relative_elevation.jl` and only calls existing helpers.
- #91 changes D8, DInf and FD8 routing. The REM code therefore reads the receivers from the
  direction field that `flowaccumulation` returns, instead of re-deriving the routing, and
  orders cells from that field. When #91 lands, the REMs follow the new routing.

## Composition

- Method structs are plain data. A relative elevation method holds the existing method structs
  it needs and passes them on to the existing functions: `HAND(method = FD8())` calls
  `flowaccumulation(dem; method = FD8())`; `Spread(method = Tomlin())` calls
  `spread(...; method = Tomlin())`.
- Multiple flow directions are combined by an aggregation, a callable
  `(values, fractions) -> value`: `FlowWeighted()` (default), `Minimum()`, `Maximum()`, or any
  user function. The fractions are recomputed for the receivers in the direction field, with
  the same functions the flow accumulation uses (`_flowneighbors`, `_fd8weight`).
- A relative elevation method can be called as a function: `HAND()(dem)` is
  `relative_elevation(dem; method = HAND())`.

## API

```julia
relative_elevation(dem; method = HAND(), cellsize = cellsize(dem))
relative_elevation(dem, drainage::AbstractArray{Bool}; method = HAND(), cellsize = cellsize(dem))

HAND(; method = DInf(), threshold = 1e6, aggregate = FlowWeighted())
Spread(; method = Tomlin(), flow = D8(), threshold = 1e6, friction = nothing, barrier = nothing, downhill = true)
Nearest(; flow = D8(), threshold = 1e6)
```

`spread` gains an `elevation` keyword: when given, the spread only moves to cells that are not
lower, so cost accumulates uphill from the sources. `Spread(downhill = true)` passes the filled
DEM. `FastSweeping` raises an `ArgumentError` for `elevation`.

## Behaviour

- Cells whose flow leaves the grid without reaching drainage are `NaN` (TauDEM "edge
  contamination"). The existing `height_above_nearest_drainage` gives 0 there.
- HAND uses the depression-filled heights along the receivers, as the existing implementation.
- `Spread` friction defaults to `tan(slope)` of the filled DEM plus 1e-5, so a path costs at
  least the height it climbs and exactly that along the steepest ascent. Non-finite DEM cells
  are impassable; finite cells with an undefined slope get friction 1.
- `barrier` sets the friction of a mask to `Inf` (divides, dikes). Works with every spread method.
- `downhill = true` blocks spreading over a ridge into the next valley, without a divide map.

## Evidence (Lahn, COP30, 10 M cells, 2 km² streams)

| REM | Median | Seams in REM < 20 m* | Unreached |
|---|---|---|---|
| HAND D8 | 42.8 m | 0.24% | 169k |
| HAND FD8, flow-weighted | 42.9 m | 0.08% | — |
| HAND FD8, minimum | 36.1 m | 0.17% | — |
| Spread, tan(slope), open | 41.8 m | 0.04% | 0 |
| Spread, tan(slope), downhill | 44.6 m | 0.20% | 100k |
| Spread, Inf link-catchment divides | 45.2 m | 1.1% | 230k |
| Nearest | 36.6 m | 0.38% | 0 |

\* share of cells whose REM slope exceeds the DEM slope by more than 20°.
Open spread jumps a ridge in 33% of cells (median 5.6 m saved), hence `downhill = true` by
default. `Minimum` and `FlowWeighted` differ mainly through low-fraction FD8 paths; a power
mean with q = -4 was within 1 m of `FlowWeighted`, so it is not offered.

## Decisions to confirm

- Default `threshold = 1e6` (1 km²). `height_above_nearest_drainage` uses 100 m², which makes
  every cell drainage at 10 m resolution or coarser.
- Default `HAND(method = DInf())`, matching `height_above_nearest_drainage`.

## Later (not in this plan)

- A shared flow graph (order, receivers, fractions) used by accumulation and HAND, after the
  open PRs land. Then the fractions no longer need recomputing.
- `SoftThreshold(area, sharpness, height)`: drainage offset `height * (area / A)^sharpness`
  instead of a hard threshold; `sharpness = Inf` equals the threshold. Experimental.
- A divides mask from the watershed labels of #93, for `Spread(barrier = ...)`.
- Native anisotropic `FastSweeping` (patch kept outside the repo).
- Deprecating `height_above_nearest_drainage` in favour of `relative_elevation`.

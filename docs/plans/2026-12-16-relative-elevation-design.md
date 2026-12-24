# Relative elevation models: design

Date: 2026-12-16. Branch: `feat/relative-elevation`.

## Goal

One entry point, `relative_elevation`, for relative elevation models (REMs): the height of
each cell above a drainage network. Three methods, composed from method structs that already
exist in the package (`D8`, `DInf`, `FD8`, `Tomlin`, `Eastman`, `FastSweeping`):

| Method | Reference | Use |
|---|---|---|
| `HAND(method = FD8())` | drainage cell reached along the flow directions | hydrology, flood mapping |
| `Spread(method = Tomlin())` | friction distance from the drainage, over the slope, not across divides | continuous REM within each catchment |
| `Nearest()` | nearest drainage cell in a straight line (RiverREM-like) | floodplain visualisation |

## Constraints

- Open PRs #85, #90, #91, #92 and #93 all change `src/hydrology.jl`; #85 also changes
  `src/relative.jl`. No refactoring of the flow helpers and no changes to `spread`. New code
  lives in a new file `src/relative_elevation.jl` and only calls existing functions.
- #91 changes D8, DInf and FD8 routing. The REM code therefore only uses what
  `flowaccumulation` returns (accumulation and direction field): it reads the receivers from the
  direction field and orders cells from it. When #91 lands, the REMs follow the new routing.

## Composition

- Method structs are plain data. A relative elevation method holds the existing method structs
  it needs and passes them on: `HAND(method = FD8())` calls `flowaccumulation(dem; method = FD8())`;
  `Spread(method = Tomlin())` calls `spread(...; method = Tomlin())`.
- Multiple flow directions are combined by a parameterless aggregation: `FlowWeighted()`
  (default), `Minimum()`, `Maximum()`. `FlowWeighted` weights each receiver by its flow
  accumulation, which `flowaccumulation` already returned. The direction field does not hold
  the flow fractions; on the Lahn subset, weighting by accumulation gave the same result as
  weighting by recomputed fractions (median 42.8 vs 43.0 m; per-cell p5/p95 -1.7/+0.6 m).
- A relative elevation method can be called as a function: `HAND()(dem)` is
  `relative_elevation(dem; method = HAND())`.

## API

```julia
relative_elevation(dem; method = HAND(), cellsize = cellsize(dem))
relative_elevation(dem, drainage::AbstractArray{Bool}; method = HAND(), cellsize = cellsize(dem))

HAND(; method = DInf(), threshold = 1e6, aggregate = FlowWeighted())
Spread(; method = Tomlin(), flow = D8(), threshold = 1e6)
Nearest(; flow = D8(), threshold = 1e6)
```

`threshold` is an upslope area in m² (any `Real`). Defaults confirmed: 1 km², `DInf`.

## Behaviour

- Cells whose flow leaves the grid without reaching drainage are `NaN` (TauDEM "edge
  contamination"). The existing `height_above_nearest_drainage` gives 0 there.
- HAND uses the depression-filled heights along the receivers, as the existing implementation.
  Without a drainage mask, the stream network is kept connected along the dominant receiver
  (the one with the largest accumulation).
- `Spread` passes a friction to `spread`, so it works with every spread method:
  `tan(slope)` of the filled DEM plus 1e-5 (a path costs at least the height it climbs), and
  `Inf` on the divides between the catchments of the stream links at `threshold` (water cannot
  cross a ridge into the next valley). Divide cells get the cost of their cheapest step from a
  neighbour afterwards, so they are not `NaN`. `FastSweeping` needs square cells.

## Evidence (Lahn, COP30, 10 M cells, 2 km² streams)

| REM | Median | Seams in REM < 20 m* | Unreached |
|---|---|---|---|
| HAND D8 | 42.8 m | 0.24% | 169k |
| HAND FD8, fraction-weighted | 43.0 m | 0.08% | — |
| HAND FD8, accumulation-weighted | 42.8 m | 0.07% | — |
| HAND FD8, minimum | 36.1 m | 0.17% | — |
| Spread, tan(slope), no divides | 41.8 m | 0.04% | 0 |
| Spread, tan(slope), Inf link-catchment divides | 45.2 m | 1.1% | 230k |
| Nearest | 36.6 m | 0.38% | 0 |

\* share of cells whose REM slope exceeds the DEM slope by more than 20°.
Without divides, spread reaches a cell over a ridge in 33% of cells (median 5.6 m lower).
The divides also separate link catchments at confluences, where the floodplain is flat; that
is the main source of the extra seams.

## Later (not in this plan)

- A shared flow graph (order, receivers, fractions) used by accumulation and HAND, after the
  open PRs land.
- Watershed labels from #93 instead of the link catchments computed here.
- `SoftThreshold(area, sharpness, height)`: drainage offset `height * (area / A)^sharpness`
  instead of a hard threshold; `sharpness = Inf` equals the threshold. Experimental.
- Native anisotropic `FastSweeping` (patch kept outside the repo).
- Deprecating `height_above_nearest_drainage` in favour of `relative_elevation`.

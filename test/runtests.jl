using Geomorphometry
using Test
using Aqua
using ExplicitImports

function Geomorphometry.decompose(
    ::Type{Int},
    direction::FlowDirection{D8D},
    center,
)
    map(decompose(direction)) do branch
        Int(branch) == 0 && return 0
        Int(branch) == 1 && return 1
        Int(branch) == 16 && return -1
        error("Unsupported test direction")
    end
end

@testset "Geomorphometry" begin
    @testset "Aqua" begin
        Aqua.test_all(Geomorphometry)
    end
    @testset "ExplicitImports" begin
        # `LocalFilters.Kernel` is a deliberate dependency on non-public API:
        # it carries the per-neighbour coefficients (1..9) that the terrain
        # update functions switch on, which no public LocalFilters neighbourhood
        # exposes. `Base.@deprecate_binding` is the standard way to deprecate a
        # name, but it is not public either. The public-ness checks use
        # `Base.ispublic` only on Julia 1.11+, so gate them by version to avoid
        # false positives on 1.10.
        test_explicit_imports(
            Geomorphometry;
            all_explicit_imports_are_public = VERSION >= v"1.11",
            all_qualified_accesses_are_public = VERSION >= v"1.11" ?
                                                (; ignore = (:Kernel, Symbol("@deprecate_binding"))) : false,
        )
    end
    # Must run after ExplicitImports
    include("horizon.jl")
    @testset "pmf" begin
        # Write your own tests here.
        A = rand(25, 25)
        A[2, 2] = NaN
        B, flags = progressive_morphological_filter(A)
        @test (A .<= B) == (flags .== 0.0)

        Bc, flagsc = progressive_morphological_filter(A; circular = true)
        @test (A .<= Bc) == (flagsc .== 0.0)
        A = reshape(A, (size(A)..., 1))

        B3, flags3 = progressive_morphological_filter(A)
        @test length(size(B3)) == 2
        @test isnan.(B3) == isnan.(B)
        @test B3[end] == B[end]
        @test isnan.(flags3) == isnan.(flags)
    end
    @testset "smf" begin
        # Write your own tests here.
        A = rand(25, 25)
        A[2, 2] = NaN
        B = simple_morphological_filter(A)
    end
    @testset "pssm" begin
        B = pssm(rand(25, 25))
    end
    @testset "skewness_balancing" begin
        # Direct implementation of Bartels et al. (2006) for inputs without ties.
        function skewness_balancing_brute(x)
            skew(v) = (μ = sum(v) / length(v); sum((v .- μ) .^ 3) / length(v) / (sum((v .- μ) .^ 2) / length(v))^1.5)
            s = sort(x)
            i = length(s)
            while i > 2 && skew(view(s, 1:i)) > 0
                i -= 1
            end
            return i
        end
        # Box–Muller with low-discrepancy sequences for reproducible fixtures.
        gauss(n, a, b) = sqrt.(-2 .* log.(mod.((1:n) .* a, 1))) .* cos.(2π .* mod.((1:n) .* b, 1))
        g1 = gauss(500, 0.6180339887498949, 0.41421356237309515)
        g2 = gauss(400, 0.7548776662466927, 0.5698402909980532)
        g3 = gauss(200, 0.8191725133961645, 0.2360679774997897)

        @testset "same as removing maxima one by one" begin
            # Objects at two heights create multiple zero crossings; bisection kept 531 of 900.
            x = vcat(g1, 3 .+ 0.5 .* g2, 20 .+ g3)
            @test count(skewness_balancing(x)) == skewness_balancing_brute(x) == 900
            @test skewness_balancing(x) == skewness_balancing(x; iterations = 1)
            @test skewness_balancing(Float32.(x)) == skewness_balancing(x)
            @test skewness_balancing(reshape(x, 50, 22)) == reshape(skewness_balancing(x), 50, 22)

            @test count(skewness_balancing([1.0, 2, 3, 100])) == 3
            for x in (exp.(g1), g1 .^ 2, exp.(2 .* g3[1:10]), vcat(g1[1:5], 10 .+ g3[1:3]), vcat(g2, 5 .+ g3))
                @test count(skewness_balancing(x)) == skewness_balancing_brute(x)
                y = Float32.(1000 .+ x)
                @test count(skewness_balancing(y)) == skewness_balancing_brute(Float64.(y))
            end
            # Cubing these values without rescaling would overflow or underflow.
            x = [1.0, 2, 3, 100]
            @test skewness_balancing(ldexp.(x, 700)) == skewness_balancing(x) == skewness_balancing(ldexp.(x, -1000))
        end

        @testset "equal maxima are removed together" begin
            x = Float64[fill(0, 20); fill(1, 30); fill(2, 10)]
            mask = skewness_balancing(x)
            @test count(mask) == 50  # removing one value at a time would keep one of the 2s
            @test all(v -> allequal(mask[x .== v]), unique(x))
            @test all(skewness_balancing([1.0, 1, 2, 2]))
            @test all(skewness_balancing([0, 1, 1, 2, 2, 3]))
            @test all(skewness_balancing(repeat(0.1 .* (-3:3), 1000)))
            @test all(skewness_balancing(1.0e6 .+ 0.1 .* (-3:3)))
            @test all(skewness_balancing(fill(3.0, 5)))
            @test skewness_balancing([2.5]) == [true]
            @test isempty(skewness_balancing(Float64[]))
        end

        @testset "iterations" begin
            # A cone is positively skewed even without objects.
            cone = [100.0 - hypot(i - 50, j - 50) for i in 1:101, j in 1:101]
            counts = [count(skewness_balancing(cone; iterations)) for iterations in (1, 2, 5, typemax(Int))]
            @test issorted(counts)
            @test counts[1] < counts[end]
            x = vcat(g1, 30 .- abs.(g2))
            @test count(skewness_balancing(x; iterations = typemax(Int))) == count(skewness_balancing(x)) == 500
            @test_throws ArgumentError skewness_balancing(x; iterations = 0)
        end

        @testset "known mean" begin
            # A symmetric canopy can look like ground without a reference elevation.
            x = vcat(10 .+ 0.3 .* g1[1:250], 22 .+ 3 .* gauss(750, 0.7548776662466927, 0.5698402909980532))
            truth = vcat(trues(250), falses(750))
            @test all(skewness_balancing(x))
            @test skewness_balancing(x; mean = 10) == truth
            @test skewness_balancing(x; mean = fill(10.0, size(x))) == truth

            # Boxes on a tilted plane: no single elevation threshold separates them
            plane = [0.5i + 0.2j for i in 1:100, j in 1:100]
            dsm = copy(plane)
            dsm[20:30, 20:30] .+= 10
            dsm[60:70, 70:90] .+= 15
            ground = dsm .== plane
            @test skewness_balancing(dsm) != ground
            @test skewness_balancing(dsm; iterations = typemax(Int)) != ground
            @test skewness_balancing(dsm; mean = plane) == ground

            x = vcat(g1, 3 .+ g2, 10 .+ g3)
            @test skewness_balancing(x; mean = 0, iterations = typemax(Int)) == skewness_balancing(x; mean = 0)
            @test skewness_balancing(x; mean = 0) != skewness_balancing(x)
            @test !any(skewness_balancing(x; mean = -10, iterations = typemax(Int)))
            @test all(skewness_balancing(0.1 .* (-30:30); mean = 0))

            # Unsigned values and means do not wrap around
            A = UInt16[100, 101, 102, 100, 101, 130, 99]
            @test skewness_balancing(A; mean = 100) == Bool[1, 0, 0, 1, 0, 0, 1]
            @test skewness_balancing(A; mean = UInt16(100)) == skewness_balancing(A; mean = 100)
            @test skewness_balancing(A; mean = fill(UInt16(100), size(A))) == skewness_balancing(A; mean = 100)

            @test_throws DimensionMismatch skewness_balancing(dsm; mean = [1.0, 2.0])
            @test_throws ArgumentError skewness_balancing(dsm; mean = NaN)
        end
    end
    @testset "pitremoval" begin
        B = pitremoval(rand(25, 25))
        B = pitremoval(rand(25, 25); limit = 0.1)
    end
    @testset "spread" begin
        points = [0.0 0 0 0 2; 0 0 0 0 0; 0 0 0 0 0; 0 1 0 0 0; 0 0 0 0 0]
        initial = [8.0 8 8 8 4; 8 8 8 8 8; 8 8 8 8 8; 0 0 8 8 8; 0 0 8 8 8]
        friction = [1.0 200 1 1 1; 200 1 1 4 4; 1 1 4 4 4; 1 1 3 200 200; 1 Inf 3 200 4]
        @test spread(points, initial, friction; method = Tomlin()) ==
              spread(points, initial, friction; method = Eastman())

        cost = spread([CartesianIndex(2, 3)], zeros(2, 3), ones(2, 3); method = Tomlin())
        @test cost ≈ [1 + sqrt(2) sqrt(2) 1; 2 1 0]
    end
    @testset "terrain" begin
        A = rand(25, 25)
        terrain_ruggedness_index(A)
        topographic_position_index(A)
        bathymetric_position_index(A)
        roughness_index_elevation(A)
        roughness(A)
        slope(A; method = Horn())
        slope(A; cellsize = (5, 5), method = ZevenbergenThorne())
        slope(A; cellsize = (10, 10), method = MaximumDownwardGradient())
        slope(A; cellsize = (10, 10), method = SymmetricGradient())
        aspect(A)
        aspect(A; method = MaximumDownwardGradient())
        laplacian(A; gis = true)
        hillshade(A)
    end
    @testset "hydrology" begin
        # Large depression with flow towards cell (1,1)
        dem = Float32[
            10 10 10 10 10
            10 8 7 8 10
            10 7 5 7 10
            10 8 7 8 10
            10 10 10 10 10
        ]

        rdem = height_above_nearest_drainage(dem)
        @test all(iszero, rdem)

        @testset "HAND with a stream mask" begin
            peak_dem = zeros(Float32, 3, 3)
            peak_dem[2, 2] = 10
            hand = height_above_nearest_drainage(peak_dem, falses(3, 3))
            @test hand[2, 2] == 10
            @test count(iszero, hand) == 8
        end

        @testset "HAND keeps the DEM precision" begin
            high_dem = fill(1.0e6, 3, 3)
            high_dem[2, 2] += 0.01
            hand = height_above_nearest_drainage(high_dem; method = D8())
            @test hand[2, 2] ≈ 0.01 atol = 1.0e-8
        end

        @testset "HAND path clipping" begin
            path_dem = Float32[4, 6, 5, 7, 0]
            output = zeros(Float32, length(path_dem))
            directions = [1, 1, 1, 1, 0]
            stream_mask = falses(length(path_dem))
            stream_mask[end] = true
            Geomorphometry._hand!(
                output,
                reverse(eachindex(path_dem)),
                directions,
                eachindex(path_dem),
                path_dem,
                stream_mask,
            )
            @test output == path_dem

            below_stream_dem = Float32[-2, 1, 0]
            fill!(output, 0)
            resize!(output, length(below_stream_dem))
            directions = [1, 1, 0]
            stream_mask = Bool[false, false, true]
            Geomorphometry._hand!(
                output,
                reverse(eachindex(below_stream_dem)),
                directions,
                eachindex(below_stream_dem),
                below_stream_dem,
                stream_mask,
            )
            @test output == Float32[0, 1, 0]
        end

        @testset "HAND flow directions" begin
            branch_dem = zeros(Float32, 3, 3)
            branch_dem[2, 2] = 10
            branch_dem[3, 2] = 6
            branch_dem[2, 3] = 8
            streams = falses(3, 3)
            streams[3, 2] = true
            streams[2, 3] = true
            order = [filter(!=(5), collect(eachindex(branch_dem))); 5]
            cells = CartesianIndices(branch_dem)
            output = similar(branch_dem)

            d8 = fill(FlowDirection{LDD, UInt8}(5), size(branch_dem))
            d8[2, 2] = FlowDirection{LDD, UInt8}(6)
            Geomorphometry._hand!(
                output,
                order,
                d8,
                cells,
                branch_dem,
                streams,
                (1, 1),
            )
            @test output[2, 2] == 4

            dinf = fill(FlowDirection{D8D, UInt8}(0), size(branch_dem))
            dinf[2, 2] = FlowDirection{D8D, UInt8}(1 | 64)
            Geomorphometry._hand!(
                output,
                order,
                dinf,
                cells,
                branch_dem,
                streams,
                (1, 1),
            )
            @test output[2, 2] == 2

            north_down = fill(FlowDirection{D8D, UInt8}(0), size(branch_dem))
            north_down[2, 2] = FlowDirection{D8D, UInt8}(64)
            north_stream = falses(3, 3)
            north_stream[2, 1] = true
            branch_dem[2, 1] = 7
            Geomorphometry._hand!(
                output,
                order,
                north_down,
                cells,
                branch_dem,
                north_stream,
                (1, -1),
            )
            @test output[2, 2] == 3
        end

        @testset "HAND stream burning and depression filling" begin
            depression_dem = reshape(Float32[0, 7, 5, 6, 4], 5, 1)
            cells = CartesianIndices(depression_dem)
            order = collect(eachindex(depression_dem))
            directions =
                fill(FlowDirection{D8D, UInt8}(16), size(depression_dem))
            directions[1] = FlowDirection{D8D, UInt8}(0)
            priority_directions =
                fill(CartesianIndex(-1, 0), size(depression_dem))
            priority_directions[1] = CartesianIndex(0, 0)

            streams = falses(size(depression_dem))
            streams[end] = true
            Geomorphometry._burn_streams!(
                streams,
                order,
                priority_directions,
                cells,
            )
            @test all(streams)

            filled = similar(depression_dem)
            Geomorphometry._fill_flow_depressions!(
                filled,
                order,
                directions,
                cells,
                depression_dem,
                (1, 1),
            )
            @test vec(filled) == Float32[0, 7, 7, 7, 7]

            streams .= false
            streams[1] = true
            output = similar(depression_dem)
            Geomorphometry._hand!(
                output,
                order,
                directions,
                cells,
                filled,
                streams,
                (1, 1),
            )
            @test vec(output) == Float32[0, 7, 7, 7, 7]

            generic_dem = Float32[4, 6, 5, 7, 0]
            generic_cells = eachindex(generic_dem)
            generic_order = reverse(eachindex(generic_dem))
            generic_directions =
                fill(FlowDirection{D8D, UInt8}(1), length(generic_dem))
            generic_directions[end] = FlowDirection{D8D, UInt8}(0)
            generic_priority = ones(Int, length(generic_dem))
            generic_priority[end] = 0

            generic_streams = falses(length(generic_dem))
            generic_streams[1] = true
            Geomorphometry._burn_streams!(
                generic_streams,
                generic_order,
                generic_priority,
                generic_cells,
            )
            @test all(generic_streams)

            generic_filled = similar(generic_dem)
            Geomorphometry._fill_flow_depressions!(
                generic_filled,
                generic_order,
                generic_directions,
                generic_cells,
                generic_dem,
                nothing,
            )
            @test generic_filled == Float32[7, 7, 7, 7, 0]
        end

        acc, dir = flowaccumulation(dem; method = D8())
        @test maximum(acc) == 10
        @test acc[2, 2] == 9
        @test acc[5, 5] == 1
        acc, dir = flowaccumulation(dem; method = DInf())
        @test maximum(acc) == 10
        @test acc[2, 2] == 9
        @test acc[5, 5] == 1
        acc, dir = flowaccumulation(dem; method = FD8(2))
        @test maximum(acc) == 10
        @test acc[2, 2] == 9
        @test acc[5, 5] == 1

        @testset "FD8 conserves flow" begin
            conservation_dem =
                Float32[mod(i + j + 6i * j, 101) for i in 1:8, j in 1:8]
            acc, _ =
                flowaccumulation(conservation_dem; method = FD8(), cellsize = (1, 1))
            @test maximum(acc) <= length(conservation_dem)
        end

        fdem = filldepressions(dem)
        @test all(==(10), fdem)

        @testset "depression_depth" begin
            bd = depression_depth(dem)
            # Center should be deepest (10 - 5 = 5)
            @test bd[3, 3] ≈ 5.0
            # Edges should be zero (not in depression)
            @test bd[1, 1] ≈ 0.0
            @test all(bd .>= 0)
        end

        @testset "depression_volume" begin
            vol = depression_volume(dem; cellsize = (1.0, 1.0))
            @test vol > 0
            # Volume should equal sum of depths for unit cells
            @test vol ≈ sum(depression_depth(dem))
        end

        @testset "drainage_potential" begin
            dp = drainage_potential(dem; cellsize = (1.0, 1.0))
            # Center (flat, high accumulation) should have low drainage
            @test dp[3, 3] ≈ 0.0
            # Edges should have higher drainage potential
            @test dp[1, 3] > dp[3, 3]
        end

        @testset "percentile_elevation" begin
            pct = percentile_elevation(dem; radius = 1)
            # Center (lowest) should have low percentile
            @test pct[3, 3] ≈ 0.0
            # Corners (highest) should have high percentile
            @test pct[1, 1] > 0.5
        end

        @testset "TWI and SPI" begin
            twi = topographic_wetness_index(dem; cellsize = (1.0, 1.0))
            spi = stream_power_index(dem; cellsize = (1.0, 1.0))
            @test size(twi) == size(dem)
            @test size(spi) == size(dem)
        end

        @testset "TWI and SPI use specific catchment area" begin
            # 5x larger cells: sca grows 5x, tan(slope) shrinks 5x
            twi1 = topographic_wetness_index(dem; cellsize = (1.0, 1.0))
            twi5 = topographic_wetness_index(dem; cellsize = (5.0, -5.0))
            spi1 = stream_power_index(dem; cellsize = (1.0, 1.0))
            spi5 = stream_power_index(dem; cellsize = (5.0, -5.0))
            finite = isfinite.(twi1) .& isfinite.(spi1)
            @test any(finite)
            @test twi5[finite] ≈ twi1[finite] .+ log(25)
            @test spi5[finite] ≈ spi1[finite]
        end

        @testset "FlowDirection types and conventions" begin
            # LDD pit
            d = FlowDirection{LDD}(Int8(5))
            @test Geomorphometry.ispit(d)
            @test Geomorphometry.convention(d) == LDD

            # D8D single direction
            d = FlowDirection{D8D}(Int16(1))
            @test !Geomorphometry.ispit(d)
            @test Geomorphometry.issingle(d)
            @test Geomorphometry.ndirections(d) == 1
            @test Geomorphometry.convention(d) == D8D

            # D8D combined directions
            d = FlowDirection{D8D}(Int16(1 | 2 | 4))
            @test !Geomorphometry.issingle(d)
            @test Geomorphometry.ndirections(d) == 3
            @test Geomorphometry.length(Geomorphometry.decompose(d)) == 3

            # Convention traits
            @test Geomorphometry.ismulti(D8D)
            @test !Geomorphometry.ismulti(LDD)
        end

        @testset "CartesianIndex round-trip" begin
            # For each LDD direction, converting to CI and back should be identity
            for code in UInt8(1):UInt8(9)
                ci = only(decompose(
                    CartesianIndex{2},
                    FlowDirection{LDD}(code),
                ))
                code2 = FlowDirection{LDD}(ci).value
                @test code == code2
            end
            @test collect(decompose(
                CartesianIndex{2},
                FlowDirection{D8D}(1 | 64),
            )) == [CartesianIndex(1, 0), CartesianIndex(0, 1)]
            @test collect(decompose(
                CartesianIndex{2},
                FlowDirection{D8D}(1 | 64),
                CartesianIndex(2, 2),
            )) == [CartesianIndex(1, 0), CartesianIndex(0, 1)]
        end

        @testset "D8 tilted plane" begin
            # Simple tilted plane — no depressions, unambiguous flow
            dem = Float32[100.0f0 - 2.0f0 * i - 3.0f0 * j for i in 1:10, j in 1:10]
            acc, ldd = flowaccumulation(dem; method = D8())

            # The lowest corner (10,10) should have the highest accumulation
            inner = CartesianIndices((2:9, 2:9))
            @test all(ldd[ci] != 5 for ci in inner)  # no pits inside
        end

        @testset "FlowDirection show" begin
            # Pits render as the centre dot in both conventions
            @test repr(FlowDirection{LDD}(Int8(5))) == "·"
            @test repr(FlowDirection{D8D}(Int16(0))) == "·"

            # A single LDD direction renders as a single arrow character
            @test length(repr(FlowDirection{LDD}(Int8(9)))) == 1

            # D8D opposite pairs render as double-headed arrows
            @test repr(FlowDirection{D8D}(Int16(1 | 16))) == "↔"  # E+W
            @test repr(FlowDirection{D8D}(Int16(4 | 64))) == "↕"  # S+N
            @test repr(FlowDirection{D8D}(Int16(2 | 32))) == "⤢"  # SE+NW
            @test repr(FlowDirection{D8D}(Int16(8 | 128))) == "⤡"  # SW+NE

            # Non-opposite pairs render as a circular-average double-stroke arrow
            @test length(repr(FlowDirection{D8D}(Int16(1 | 2)))) == 1

            # Three or more directions render as the asterisk glyph
            @test repr(FlowDirection{D8D}(Int16(1 | 2 | 4))) == "✳"
        end

        @testset "FlowDirection equality and conversion" begin
            d = FlowDirection{LDD}(Int8(6))
            @test d == 6
            @test 6 == d
            @test d == big(6)
            @test big(6) == d
            # Directions in different conventions are never equal
            @test FlowDirection{LDD}(Int8(6)) != FlowDirection{D8D}(Int16(6))
            @test Int(d) == 6

            # Converting a combined D8D direction to a CartesianIndex is unsupported
            @test_throws "cannot be converted to a single CartesianIndex" CartesianIndex(
                FlowDirection{D8D}(Int16(3)),
            )
        end
    end

    @testset "curvature" begin
        # A tilted (linear) plane has zero curvature everywhere in its interior
        tilt = Float64[2.0 * i + 3.0 * j for i in 1:8, j in 1:8]
        @test size(profile_curvature(tilt)) == size(tilt)
        @test profile_curvature(tilt)[4, 4] ≈ 0.0 atol = 1e-9
        @test plan_curvature(tilt)[4, 4] ≈ 0.0 atol = 1e-9
        @test tangential_curvature(tilt)[4, 4] ≈ 0.0 atol = 1e-9

        # A curved (parabolic) surface has non-zero, finite curvature
        bowl = Float64[(i - 5.0)^2 + (j - 5.0)^2 for i in 1:9, j in 1:9]
        @test isfinite(profile_curvature(bowl)[3, 5])
        @test !iszero(profile_curvature(bowl)[3, 5])
        @test isfinite(plan_curvature(bowl)[3, 5])
        @test !iszero(plan_curvature(bowl)[3, 5])
        @test isfinite(tangential_curvature(bowl)[3, 5])
        @test !iszero(tangential_curvature(bowl)[3, 5])

        # The cellsize keyword scales the result
        @test profile_curvature(bowl; cellsize = (2.0, 2.0))[3, 5] !=
              profile_curvature(bowl)[3, 5]
    end

    @testset "aspect ZevenbergenThorne" begin
        tilt = Float64[2.0 * i + 3.0 * j for i in 1:8, j in 1:8]
        a = aspect(tilt; method = ZevenbergenThorne())
        @test size(a) == size(tilt)
        @test all(0 .<= a[2:7, 2:7] .< 360)
        # On a constant-gradient plane ZevenbergenThorne and Horn agree
        @test aspect(tilt; method = ZevenbergenThorne())[4, 4] ≈
              aspect(tilt; method = Horn())[4, 4] ≈ aspect(tilt; method = SymmetricGradient())[4, 4]

    end

    @testset "aspect MaximumDownwardGradient on generic grids" begin
        # A non-Real element type dispatches to the generic neighbor-based method.
        # The steepest neighbors are on the diagonal; aspect is the downslope one.
        plane = [2.0 * i + 3.0 * j for i in 1:8, j in 1:8]
        rising = Matrix{Union{Missing, Float64}}(plane)
        falling = Matrix{Union{Missing, Float64}}(-plane)
        @test aspect(rising; method = MaximumDownwardGradient(), cellsize = (1.0, 1.0))[4, 4] ≈ 225
        @test aspect(falling; method = MaximumDownwardGradient(), cellsize = (1.0, 1.0))[4, 4] ≈ 45
    end

    @testset "generic methods iterate matrices by eachcell" begin
        plane = [2.0 * i + 3.0 * j for i in 1:8, j in 1:8]
        grid = Matrix{Union{Missing, Float64}}(plane)
        @test Geomorphometry.eachcell(grid) == CartesianIndices(grid)
        # The steepest neighbor drops 5 over a diagonal
        @test slope(grid; cellsize = (1.0, 1.0))[4, 4] ≈ atand(5 / √2)
        @test roughness(grid)[4, 4] ≈ roughness(plane)[4, 4]
        @test topographic_position_index(grid)[4, 4] ≈ 0 atol = 1e-6
        @test terrain_ruggedness_index(grid)[4, 4] ≈ terrain_ruggedness_index(plane)[4, 4]
    end

    @testset "directional slope and laplacian" begin
        tilt = Float64[2.0 * i + 3.0 * j for i in 1:8, j in 1:8]

        # Directional slope differs from the omnidirectional slope
        @test slope(tilt; direction = 45.0)[4, 4] != slope(tilt)[4, 4]
        @test isfinite(slope(tilt; direction = 45.0)[4, 4])
        @test isfinite(
            slope(tilt; method = ZevenbergenThorne(), direction = 45.0)[4, 4],
        )

        # On a plane all gradient estimators agree on the directional slope
        for direction in (0.0, 45.0, 90.0, 180.0, 270.0)
            @test slope(tilt; method = SymmetricGradient(), direction)[4, 4] ≈
                  slope(tilt; method = Horn(), direction)[4, 4]
        end

        # SymmetricGradient fits the plane exactly for rectangular cells and for the
        # clipped neighborhoods at the edges
        for cellsize in ((2.0, 1.0), (30.0, -20.0))
            expected = atand(hypot(2 / cellsize[1], 3 / cellsize[2]))
            @test all(≈(expected), slope(tilt; method = SymmetricGradient(), cellsize))
            @test aspect(tilt; method = SymmetricGradient(), cellsize)[4, 4] ≈
                  aspect(tilt; method = Horn(), cellsize)[4, 4]
            @test slope(tilt; method = SymmetricGradient(), cellsize, direction = 90.0)[4, 4] ≈
                  slope(tilt; method = Horn(), cellsize, direction = 90.0)[4, 4]
        end

        # Maximum Downward Gradient does not support a direction
        @test_throws "Direction is not supported for MaximumDownwardGradient." slope(
            tilt;
            method = MaximumDownwardGradient(),
            direction = 10.0,
        )

        # Directional laplacian returns a finite field of matching size
        l = laplacian(tilt; direction = 45.0)
        @test size(l) == size(tilt)
        @test all(isfinite, l)
    end

    @testset "rugosity" begin
        # A flat surface has rugosity 1 (surface area equals planimetric area)
        flat = fill(5.0, 9, 9)
        @test rugosity(flat)[5, 5] ≈ 1.0

        # A rough surface has rugosity greater than 1
        rough = Float64[isodd(i + j) ? 0.0 : 10.0 for i in 1:9, j in 1:9]
        @test rugosity(rough)[5, 5] > 1.0
    end

    @testset "entropy" begin
        # A constant neighbourhood has zero Shannon entropy
        flat = fill(5.0, 9, 9)
        @test entropy(flat)[5, 5] ≈ 0.0 atol = 1e-7

        # A varied neighbourhood has positive entropy
        rough = Float64[isodd(i + j) ? 0.0 : 10.0 for i in 1:9, j in 1:9]
        @test entropy(rough)[5, 5] > 0.0
        # The step keyword controls binning; nothing disables it
        @test size(entropy(rough; step = nothing)) == size(rough)
    end

    @testset "terrain_ruggedness_index options" begin
        A = rand(25, 25)
        # Normalising divides by the neighbour count, yielding smaller values
        @test terrain_ruggedness_index(A; normalize = true)[13, 13] <
              terrain_ruggedness_index(A)[13, 13]
        # The non-squared (absolute difference) variant is supported
        @test all(isfinite, terrain_ruggedness_index(A; squared = false, normalize = true))
        # Disabling both squaring and normalisation warns the user
        @test_logs (:warn,) match_mode = :any terrain_ruggedness_index(
            A;
            squared = false,
            normalize = false,
        )
    end

    @testset "multihillshade" begin
        tilt = Float64[2.0 * i + 3.0 * j for i in 1:8, j in 1:8]
        mh = multihillshade(tilt)
        @test size(mh) == size(tilt)
        @test eltype(mh) == Union{Missing, UInt8}
        @test all(0 .<= skipmissing(mh) .<= 255)

        # Like the matrix methods, generic shading marks NaN elevations as missing
        grid = Matrix{Union{Missing, Float64}}(tilt)
        grid[4, 4] = NaN
        @test ismissing(hillshade(grid)[4, 4])
        @test ismissing(multihillshade(grid)[4, 4])
        @test !ismissing(hillshade(grid)[1, 1])
    end

    @testset "skewness_balancing non-finite" begin
        B = rand(20, 20)
        B[5, 5] = Inf
        B[6, 6] = -Inf
        B[7, 7] = NaN
        mask = skewness_balancing(B)
        @test size(mask) == size(B)
        @test mask isa BitMatrix
        @test !mask[5, 5] && !mask[6, 6] && !mask[7, 7]
        μ = fill(0.5, size(B))
        μ[1, 1] = NaN
        @test !skewness_balancing(B; mean = μ)[1, 1]
        @test !any(skewness_balancing([NaN, Inf, -Inf]))
    end
    @testset "geomorphon" begin
        cone(f) = [100.0 + f * hypot(i - 6, j - 6) for i in 1:11, j in 1:11]

        @testset "landform classes" begin
            @test geomorphon(fill(100.0, 11, 11))[6, 6] == Flat
            @test geomorphon(cone(-1.0))[6, 6] == Peak
            @test geomorphon(cone(1.0))[6, 6] == Pit
            # A tilted plane falls in three directions, rises in three and is flat in two
            @test geomorphon([100.0 + 0.5i for i in 1:11, j in 1:11])[6, 6] == Slope
            @test geomorphon([100.0 - abs(i - 6) for i in 1:11, j in 1:11])[6, 6] == Ridge
            @test geomorphon([100.0 + abs(i - 6) for i in 1:11, j in 1:11])[6, 6] == Valley
            # Convex and concave breaks between flat and falling terrain
            shoulder = [i <= 6 ? 100.0 : 100.0 - (i - 6) for i in 1:11, j in 1:11]
            @test geomorphon(shoulder)[6, 6] == Shoulder
            footslope = [i <= 6 ? 100.0 + (6 - i) : 100.0 for i in 1:11, j in 1:11]
            @test geomorphon(footslope)[6, 6] == Footslope
            # Convex and concave cross profiles on a falling slope
            @test geomorphon([100.0 - i - 0.5abs(j - 6) for i in 1:11, j in 1:11])[6, 6] ==
                  Spur
            @test geomorphon([100.0 - i + 0.5abs(j - 6) for i in 1:11, j in 1:11])[6, 6] ==
                  Hollow
        end

        @testset "output type" begin
            dem = cone(-1.0)
            forms = geomorphon(dem)
            @test size(forms) == size(dem)
            @test eltype(forms) == Landform
            @test Int(Peak) == 2
            @test Peak == 2
            @test sprint(show, Peak) == "Peak"
        end

        @testset "flatness threshold" begin
            # A 0.4° slope; the zenith and nadir angles sum to 0.8°
            gentle = [100.0 + tand(0.4) * i for i in 1:11, j in 1:11]
            @test geomorphon(gentle)[6, 6] == Flat
            @test geomorphon(gentle; flatness = 0.5)[6, 6] == Slope
        end

        @testset "search radius" begin
            # A pit of adjacent cells only, invisible once the first cell is skipped
            bump = fill(100.0, 11, 11)
            bump[5:7, 5:7] .= 110.0
            bump[6, 6] = 100.0
            @test geomorphon(bump)[6, 6] == Pit
            @test geomorphon(bump; skip = 1)[6, 6] == Flat
            # Larger cells lower all angles below the flatness threshold
            slanted = [100.0 + 0.1i for i in 1:11, j in 1:11]
            @test geomorphon(slanted)[6, 6] == Slope
            @test geomorphon(slanted; cellsize = (100.0, 100.0))[6, 6] == Flat
        end

        @testset "missing elevation" begin
            dem = cone(-1.0)
            dem[6, 6] = NaN
            @test geomorphon(dem)[6, 6] == Undefined
            # Neighbouring cells skip the missing elevation, but are still classified
            @test geomorphon(dem)[5, 5] != Undefined
        end

        @testset "wrapping is preserved" begin
            A = Float64[row + sin(col / 3) for row in 1:16, col in 1:16]
            A[8, 8] = NaN
            x = Rasters.X(Sampled(1.0:1.0:16.0; sampling=Intervals(Start()),
                                  order=ForwardOrdered(), span=Regular(1.0)))
            y = Rasters.Y(Sampled(1.0:1.0:16.0; sampling=Intervals(Start()),
                                  order=ForwardOrdered(), span=Regular(1.0)))
            r = Raster(A, (x, y); crs=Rasters.EPSG(32633), missingval=NaN)

            forms = geomorphon(r)
            @test forms isa Raster
            @test eltype(forms) == Landform
            @test Rasters.dims(forms) == Rasters.dims(r)
            # The elevation missing value has no landform, unclassified cells are Undefined
            @test Rasters.missingval(forms) == Undefined
            @test forms[8, 8] == Undefined
            @test parent(forms) == geomorphon(A)

            ga = GeoArray(A)
            GeoArrays.bbox!(ga, (min_x = 0.0, min_y = 0.0, max_x = 16.0, max_y = 16.0))
            @test geomorphon(ga) isa GeoArray
            @test parent(geomorphon(ga)) == geomorphon(A)
        end

        @testset "invalid arguments" begin
            dem = fill(100.0, 11, 11)
            @test_throws ArgumentError geomorphon(dem; radius = 0)
            @test_throws ArgumentError geomorphon(dem; radius = 3, skip = 3)
            @test_throws ArgumentError geomorphon(dem; skip = -1)
            @test_throws ArgumentError geomorphon(dem; flatness = -1.0)
        end
    end
    @testset "Raster cellsize" begin
        A = rand(4, 4)
        degrees(start, sampling) = Sampled(
            start:0.5:(start + 1.5);
            sampling,
            order = ForwardOrdered(),
            span = Regular(0.5),
        )
        x = Rasters.X(degrees(4.0, Intervals(Start())))
        y = Rasters.Y(degrees(52.0, Intervals(Start())))

        # Geographic cells are converted from degrees to metres
        δx, δy = Geomorphometry.cellsize(Raster(A, (x, y); crs = Rasters.EPSG(4326)))
        @test δy ≈ 0.5 * 111_000
        @test δx ≈ 0.5 * 111_000 * cosd(52.5)

        points = (Rasters.X(degrees(4.0, Points())), Rasters.Y(degrees(52.0, Points())))
        @test_throws ArgumentError Geomorphometry.cellsize(
            Raster(A, points; crs = Rasters.EPSG(4326)),
        )

        # Without a CRS the coordinates are assumed projected and used as is
        nocrs = Raster(A, (x, y))
        @test Geomorphometry.cellsize(nocrs) == (0.5, 0.5)
        @test first(flowaccumulation(nocrs)) isa Raster
    end
end

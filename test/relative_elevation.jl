struct EchoMethod <: Geomorphometry.RelativeElevationMethod end
Geomorphometry._relative_elevation(::EchoMethod, dem, drainage, cellsize) = (drainage, cellsize)

@testset "relative elevation" begin
    @testset "aggregations" begin
        values, weights = [1.0, 3.0], Float32[3, 1]
        @test Geomorphometry._aggregate(FlowWeighted(), values, weights) ≈ 1.5
        @test Geomorphometry._aggregate(Minimum(), values, weights) == 1
        @test Geomorphometry._aggregate(Maximum(), values, weights) == 3
        @test Geomorphometry._aggregate(
            FlowWeighted(),
            view(values, 1:2),
            view(weights, 1:2),
        ) ≈ 1.5
    end
    @testset "entry point" begin
        dem = ones(3, 4)
        m = falses(3, 4)
        @test relative_elevation(dem; method = EchoMethod(), cellsize = (2, 2)) ==
              (nothing, (2, 2))
        @test relative_elevation(dem, m; method = EchoMethod(), cellsize = (2, 2))[1] === m
        @test EchoMethod()(dem, m; cellsize = (2, 2))[1] === m
        @test_throws DimensionMismatch relative_elevation(
            dem,
            falses(4, 3);
            method = EchoMethod(),
            cellsize = (1, 1),
        )
    end
end

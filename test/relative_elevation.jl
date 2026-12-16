@testset "relative elevation" begin
    @testset "aggregations" begin
        values, weights = [1.0, 3.0], [1.0, 3.0]
        @test Geomorphometry._aggregate(FlowWeighted(), values, weights) ≈ 2.5
        @test Geomorphometry._aggregate(Minimum(), values, weights) == 1
        @test Geomorphometry._aggregate(Maximum(), values, weights) == 3
    end
end

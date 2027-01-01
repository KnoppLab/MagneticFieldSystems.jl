@testset "Test Sensitivity Quasi Infinite Wire" begin
    wire = StraightWireSegmentZ(100.0)
    s = sensitivity(wire, SVector(1.0, 0.0, 0.0))
    eps = 1e-6
    @test abs(s[1]) < eps
    @test abs(s[2] - 2e-7) < eps
    @test abs(s[3]) < eps
end

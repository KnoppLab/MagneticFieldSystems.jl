@testset "CircularCoil Dict Conversion Tests" begin
    params = Dict(
        "name" => "test_circular",
        "type" => "CircularCoil",
        "center" => [0.0, 0.0, 0.0],
        "basis" => [1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0],
        "radius" => 1.0,
        "length" => 1.0,
        "thickness" => 0.1,
        "windings" => 100,
        "resistivity" => 1.68e-8,
        "fillFactor" => 0.8,
        "color" => [1.0, 0.0, 0.0, 1.0],
        "current" => 1.0,
        "analyticWireSegments" => false,
    )
    coil = CircularCoil(params)  
    @test params == toDict(coil)
end

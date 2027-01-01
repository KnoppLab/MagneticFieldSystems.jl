using MagneticFieldSystems
using Test
using LinearAlgebra

@testset "GradientField Dict Conversion" begin
    G = [0.1, 0.0, 0.0, 0.0, 0.2, 0.0, 0.0, 0.0, 0.3]
    params = Dict{String,Any}(
        "name" => "test_grad",
        "type" => "GradientField",
        "center" => [0.0, 0.0, 0.0],
        "basis" => [1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0],
        "G" => G,
    )
    field = GradientField(params)
    @test params == toDict(field)
end

@testset "GradientField Round-Trip with CoordinateSystem" begin
    c = CoordinateSystem([0.0, 1.0, 0.0], [-1.0, 0.0, 0.0], [0.5, -0.5, 0.0])
    G = diagm([1.0, -2.0, 0.5])
    field = GradientField("grad_rt", c, G)
    d = toDict(field)
    field2 = GradientField(d)
    @test field == field2
end

@testset "GradientField Dispatcher" begin
    G = [0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0]
    params = Dict{String,Any}(
        "name" => "test_dispatch",
        "type" => "GradientField",
        "center" => [0.0, 0.0, 0.0],
        "basis" => [1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0],
        "G" => G,
    )
    field = AbstractField(params)
    @test field isa GradientField
    @test field.G ≈ reshape(G, 3, 3)
end

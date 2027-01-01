using MagneticFieldSystems
using Test
using LinearAlgebra

@testset "HomogenousField Dict Conversion" begin
    params = Dict{String,Any}(
        "name" => "test_homog",
        "type" => "HomogenousField",
        "center" => [0.0, 0.0, 0.0],
        "basis" => [1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0],
        "A" => [0.0, 0.0, 1.0],
    )
    field = HomogenousField(params)
    @test params == toDict(field)
end

@testset "HomogenousField Round-Trip with CoordinateSystem" begin
    c = CoordinateSystem([0.0, 1.0, 0.0], [-1.0, 0.0, 0.0], [0.5, -0.5, 0.0])
    field = HomogenousField("homog_rt", c, [1.0, 2.0, 3.0])
    d = toDict(field)
    field2 = HomogenousField(d)
    @test field == field2
end

@testset "HomogenousField Dispatcher" begin
    params = Dict{String,Any}(
        "name" => "test_dispatch",
        "type" => "HomogenousField",
        "center" => [0.0, 0.0, 0.0],
        "basis" => [1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0],
        "A" => [0.0, 1.0, 0.0],
    )
    field = AbstractField(params)
    @test field isa HomogenousField
    @test field.A ≈ [0.0, 1.0, 0.0]
end

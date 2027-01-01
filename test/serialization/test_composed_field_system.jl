using MagneticFieldSystems
using Test
using LinearAlgebra
using HDF5
using CairoMakie

const _DATA_DIR = joinpath(@__DIR__, "data")
mkpath(_DATA_DIR)

@testset "ComposedField System BoundingBox" begin
    r = 0.1
    I = 1.0
    c1 = CircularCoil(CoordinateSystem([-0.1, 0, 0]), I, 1, r, 0, 0)
    c2 = CircularCoil(CoordinateSystem([0.1, 0, 0]), -I, 1, r, 0, 0)
    c3 = RectangularCoil(CoordinateSystem([-0.1, 0, 0]), I, 1, 3 * r, 3 * r, r, 0, 0)
    c4 = RectangularCoil(CoordinateSystem([0.1, 0, 0]), -I, 1, 3 * r, 3 * r, r, 0, 0)
    generators = ComposedField("FieldGenerators", [c1, c2, c3, c4])
    source = CurrentSource(generators; factors=Float64[1, 1, 1, 1], currents=I * ones(length(generators)))
    receiver = InductiveReceiver(generators; factors=Float64[1, 1, 1, 1])
    system = MagneticFieldSystem(generators, source, receiver)

    @test BoundingBox(c1) == BoundingBox([0.0, 0.2, 0.2], [-0.1, 0.0, 0.0])
    @test BoundingBox(c3) == BoundingBox([0.0, 0.30000000000000004, 0.30000000000000004], [-0.1, 0.0, 0.0])
    @test system.bbox == BoundingBox([0.2, 0.30000000000000004, 0.30000000000000004], [0.0, 0.0, 0.0])
end

@testset "ComposedField System TOML Round-Trip" begin
    r = 0.1
    I = 1.0
    c1 = CircularCoil(CoordinateSystem([-0.1, 0, 0]), I, 1, r, 0, 0)
    c2 = CircularCoil(CoordinateSystem([0.1, 0, 0]), -I, 1, r, 0, 0)
    c3 = RectangularCoil(CoordinateSystem([-0.1, 0, 0]), I, 1, 3 * r, 3 * r, r, 0, 0)
    c4 = RectangularCoil(CoordinateSystem([0.1, 0, 0]), -I, 1, 3 * r, 3 * r, r, 0, 0)
    generators = ComposedField("FieldGenerators", [c1, c2, c3, c4])
    source = CurrentSource(generators; factors=Float64[1, 1, 1, 1], currents=I * ones(length(generators)))
    receiver = InductiveReceiver(generators; factors=Float64[1, 1, 1, 1])
    system = MagneticFieldSystem(generators, source, receiver)

    out = joinpath(_DATA_DIR, "composed_system.toml")
    save(out, system)
    @test isfile(out)

    systemFromFile = MagneticFieldSystem(out)
    @test system == systemFromFile

    # The explicit CurrentSource / InductiveReceiver survive the round-trip.
    @test length(systemFromFile.generators.fields) == 4
    @test systemFromFile.source isa CurrentSource
    @test systemFromFile.receiver isa InductiveReceiver
    @test systemFromFile.source.factors == [[1.0], [1.0], [1.0], [1.0]]
    @test systemFromFile.receiver.factors == [[1.0], [1.0], [1.0], [1.0]]
    @test systemFromFile.source.currents ≈ I * ones(4)
end

@testset "ComposedField System HDF5 Round-Trip" begin
    r = 0.1
    I = 1.0
    c1 = CircularCoil(CoordinateSystem([-0.1, 0, 0]), I, 1, r, 0, 0)
    c2 = CircularCoil(CoordinateSystem([0.1, 0, 0]), -I, 1, r, 0, 0)
    c3 = RectangularCoil(CoordinateSystem([-0.1, 0, 0]), I, 1, 3 * r, 3 * r, r, 0, 0)
    c4 = RectangularCoil(CoordinateSystem([0.1, 0, 0]), -I, 1, 3 * r, 3 * r, r, 0, 0)
    generators = ComposedField("FieldGenerators", [c1, c2, c3, c4])
    source = CurrentSource(generators; factors=Float64[1, 1, 1, 1], currents=I * ones(length(generators)))
    receiver = InductiveReceiver(generators; factors=Float64[1, 1, 1, 1])
    system = MagneticFieldSystem(generators, source, receiver)

    out = joinpath(_DATA_DIR, "composed_system.h5")
    h5open(out, "w") do file
        write(file, system)
    end
    @test isfile(out)

    systemFromHDFFile = h5open(out, "r") do file
        MagneticFieldSystem(file)
    end
    @test system == systemFromHDFFile
end

@testset "ComposedField System CurrentSource" begin
    r = 0.1
    I = 1.0
    c1 = CircularCoil(CoordinateSystem([-0.1, 0, 0]), I, 1, r, 0, 0)
    c2 = CircularCoil(CoordinateSystem([0.1, 0, 0]), -I, 1, r, 0, 0)
    c3 = RectangularCoil(CoordinateSystem([-0.1, 0, 0]), I, 1, 3 * r, 3 * r, r, 0, 0)
    c4 = RectangularCoil(CoordinateSystem([0.1, 0, 0]), -I, 1, 3 * r, 3 * r, r, 0, 0)
    generators = ComposedField("FieldGenerators", [c1, c2, c3, c4])
    source = CurrentSource(generators; factors=Float64[1, 1, 1, 1], currents=I * ones(length(generators)))

    current!(source, [I, -I, I, -I])
    @test source.currents ≈ [I, -I, I, -I]

    @test absFieldAtUnitCurrentAndReferencePositions(source) isa AbstractArray
end

@testset "ComposedField System Plot Smoke" begin
    r = 0.1
    I = 1.0
    c1 = CircularCoil(CoordinateSystem([-0.1, 0, 0]), I, 1, r, 0, 0)
    c2 = CircularCoil(CoordinateSystem([0.1, 0, 0]), -I, 1, r, 0, 0)
    c3 = RectangularCoil(CoordinateSystem([-0.1, 0, 0]), I, 1, 3 * r, 3 * r, r, 0, 0)
    c4 = RectangularCoil(CoordinateSystem([0.1, 0, 0]), -I, 1, 3 * r, 3 * r, r, 0, 0)
    generators = ComposedField("FieldGenerators", [c1, c2, c3, c4])
    source = CurrentSource(generators; factors=Float64[1, 1, 1, 1], currents=I * ones(length(generators)))

    current!(source, [I, -I, I, -I])

    fig = Figure()
    ax = Axis3(fig[1, 1]; xlabel="x / cm", ylabel="y / cm", zlabel="z / cm")
    x_ = range(-0.15, 0.15; length=25)
    y_ = range(-0.15, 0.15; length=20)
    field = [norm(generators[x, y, 0.0]) for y in y_, x in x_]
    maxfield = maximum(field) * 0.1
    heatmap!(ax, x_, y_, field'; transformation=(:xy, 0.0), colorrange=(0, maxfield))
    plot!(ax, generators)

    out = joinpath(_DATA_DIR, "composed_system.png")
    save(out, fig)
    @test isfile(out)
end

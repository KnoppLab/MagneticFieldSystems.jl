using MagneticFieldSystems
using Test

const _DATA_DIR = joinpath(@__DIR__, "data")
mkpath(_DATA_DIR)

@testset "PermanentMagnetCuboid TOML Round-Trip" begin
    c = CoordinateSystem([0.0, 1.0, 0.0], [-1.0, 0.0, 0.0], [0.0, 0.0, 0.0])
    magnet = PermanentMagnetCuboid("magnet", c, 1.0e6, 0.01, 0.01, 0.01, 0.002)
    generators = ComposedField("FieldGenerators", [magnet])
    system = MagneticFieldSystem(generators)

    out = joinpath(_DATA_DIR, "pm_cuboid_system.toml")
    save(out, system)
    @test isfile(out)

    system2 = MagneticFieldSystem(out)
    @test system == system2

    magnet2 = system2.generators.fields[1]
    @test magnet2 isa PermanentMagnetCuboid
    @test magnet2.magnetization ≈ 1.0e6
    @test magnet2.length ≈ 0.01
    @test magnet2.width ≈ 0.01
    @test magnet2.height ≈ 0.01
    @test magnet2.discretization ≈ 0.002
    # The == operator compares all struct fields, including positions/dV.
    @test magnet2 == magnet
end

@testset "PermanentMagnetCuboid Dispatcher" begin
    c = CoordinateSystem([0.0, 1.0, 0.0], [-1.0, 0.0, 0.0], [0.0, 0.0, 0.0])
    magnet = PermanentMagnetCuboid("magnet_disp", c, 1.0e6, 0.01, 0.01, 0.01, 0.002)
    d = toDict(magnet)
    magnet2 = AbstractField(d)
    @test magnet2 isa PermanentMagnetCuboid
    @test magnet2 == magnet
end

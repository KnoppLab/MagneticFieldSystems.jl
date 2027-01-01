using MagneticFieldSystems
using Test
using CairoMakie
using LinearAlgebra
using HDF5
using Colors
import Aqua


include("coordinateSystem.jl")
include("fields/fields.jl")
include("impedance.jl")
include("wires/wires.jl")
include("serialization/test_circular_coil.jl")
include("serialization/test_circular_coil_system.jl")
include("serialization/test_rectangular_coil.jl")
include("serialization/test_rectangular_coil_system.jl")
include("serialization/test_homogenous_field.jl")
include("serialization/test_gradient_field.jl")
include("serialization/analytical_system.jl")
include("serialization/test_composed_field_system.jl")
include("serialization/test_permanent_magnet_cuboid_system.jl")
include("transferFunction.jl")
include("feedthrough.jl")
include("magnetometer.jl")
include("fieldEvaluation.jl")


@testset "Package quality" begin
  Aqua.test_all(MagneticFieldSystems)
end

@testset "Docs examples" begin
# Keep CairoMakie as the active backend for the Literate examples. GLMakie
# requires a GPU/OpenGL context and fails in headless CI environments, while
# CairoMakie renders to PNG without any display.
CairoMakie.activate!()
examples = joinpath(pkgdir(MagneticFieldSystems), "docs", "examples")
for name in ("helmholtz", "fieldfreepoint", "decoupling", "halbach", "ironplate", "hiddenmagnet")
  # a module of its own, so that the examples do not share names
  m = Module(Symbol("example_", name)); Core.eval(m, :(include(path) = Base.include($m, path)))
  @test (Base.include(m, joinpath(examples, "$name.jl")); true)
end
end

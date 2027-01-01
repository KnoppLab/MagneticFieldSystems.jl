using MagneticFieldSystems
using Test
using CairoMakie
using LinearAlgebra

# Smoke tests for vector arrow plots: build a 3D grid, evaluate B at each
# point, plot arrows3d! and the generator, save a PNG, and verify the file
# exists. No reference image comparison — the test only checks that the
# plotting path runs without error and produces an output file.

# Output directory for smoke-test images. Lives next to this test file under
# `img/` and is gitignored (see top-level .gitignore).
const IMG_DIR = joinpath(@__DIR__, "img")
mkpath(IMG_DIR)

"Sample a small 3D grid of positions around the origin."
function sample_grid(; half=0.01, n=5)
    coords = range(-half, half; length=n)
    return [SVector(x, y, z) for z in coords, y in coords, x in coords]
end

"Evaluate a field on a grid; return (positions::Matrix{Float64}, vectors::Matrix{Float64})."
function evaluate_vectors(field, positions)
    N = length(positions)
    pos = zeros(3, N)
    vec = zeros(3, N)
    for i in 1:N
        p = positions[i]
        pos[:, i] = p
        vec[:, i] = field[p]
    end
    return pos, vec
end

"Make an arrow plot figure for a generator and a vector field."
function make_arrow_plot(generator, pos, vec; scale=1.0)
    fig = Figure(size=(600, 600))
    ax = Axis3(fig[1, 1]; aspect=:data, title="Vector arrows")
    arrows3d!(ax, pos[1, :], pos[2, :], pos[3, :],
              vec[1, :] .* scale, vec[2, :] .* scale, vec[3, :] .* scale;
              lengthscale=0.3, tipradius=0.02, tiplength=0.1)
    plot!(ax, generator)
    return fig
end

@testset "Arrow Plot CircularCoil" begin
    coil = CircularCoil("test", CoordinateSystem(), 1.0, 1, 0.05, 0.0, 0.0; numSegments=100)
    pos, vec = evaluate_vectors(coil, sample_grid())
    fig = make_arrow_plot(coil, pos, vec)
    out = joinpath(IMG_DIR, "arrowCirc.png")
    save(out, fig)
    @test isfile(out)
end

@testset "Arrow Plot RectangularCoil" begin
    coil = RectangularCoil("test", CoordinateSystem(), 1.0, 1, 0.04, 0.06, 0.0, 0.0, 0.0)
    pos, vec = evaluate_vectors(coil, sample_grid())
    fig = make_arrow_plot(coil, pos, vec)
    out = joinpath(IMG_DIR, "arrowRect.png")
    save(out, fig)
    @test isfile(out)
end

@testset "Arrow Plot PermanentMagnetCuboid" begin
    pm = PermanentMagnetCuboid("test", CoordinateSystem(), 1.0, 0.02, 0.02, 0.02, 0.005)
    pos, vec = evaluate_vectors(pm, sample_grid())
    fig = make_arrow_plot(pm, pos, vec)
    out = joinpath(IMG_DIR, "arrowPM.png")
    save(out, fig)
    @test isfile(out)
end

@testset "Arrow Plot ComposedField" begin
    coil = CircularCoil("test", CoordinateSystem(), 1.0, 1, 0.05, 0.0, 0.0; numSegments=100)
    grad = GradientField("grad", CoordinateSystem(), diagm([1.0, 0.0, -2.0]))
    comp = ComposedField("comp", CoordinateSystem(), [coil, grad])
    pos, vec = evaluate_vectors(comp, sample_grid())
    fig = make_arrow_plot(comp, pos, vec)
    out = joinpath(IMG_DIR, "arrowComp.png")
    save(out, fig)
    @test isfile(out)
end

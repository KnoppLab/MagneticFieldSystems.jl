using MagneticFieldSystems
using Test
using CairoMakie
using LinearAlgebra

@testset "RectangularCoil Interface" begin
    c = RectangularCoil(
        "coil1", CoordinateSystem([0, 0, 1], [0, 1, 0], [0, 0, 0]),
        1.0, 100, 0.02, 0.01, 0.001, 10., 1.,
    )
end

@testset "RectangularCoil Center Field" begin
    I = 100
    a = b = 1.0

    # Analytical B-field at the center of a rectangular current loop
    biotSavartRectCenter(I, a, b) = I * 4π * 1e-7 / π * 2 * (1 / a^2 + 1 / b^2)^(1 / 2)

    cR = RectangularCoil("test", CoordinateSystem(), I, 1, a, b, 0.0, 0.0, 0.0)

    B1 = cR[[0, 0, 0]][1]
    B2 = biotSavartRectCenter(I, a, b)
    @test abs(B1 - B2) / abs(B2) < 1e-3

    coils = [
        RectangularCoil("test", CoordinateSystem(), I, 1, a, b, 0, 0, 0; numSegments=400),  # 1D wire coil
        RectangularCoil("test", CoordinateSystem(), I, 1, a, b, 0, 0, 0; numSegments=1000),# 1D wire coil
        RectangularCoil("test", CoordinateSystem(), I, 1, a, b, 0, 0.001, 0),             # 2D mantel coil
        RectangularCoil("test", CoordinateSystem(), I, 1, a, b, 0, 0, 0.001),             # 2D flat coil
        RectangularCoil("test", CoordinateSystem(), I, 1, a, b, 0, 0.001, 0.001),         # 3D volume coil
        RectangularCoil("test", CoordinateSystem(), I, 1, a, b, 0, 0.02, 0; numSegments=5000),  # 2D mantel coil
        RectangularCoil("test", CoordinateSystem(), I, 1, a, b, 0, 0, 0.02; numSegments=5000),  # 2D flat coil
        RectangularCoil("test", CoordinateSystem(), I, 1, a, b, 0, 0.02, 0.02),           # 3D volume coil
    ]

    epsRel = [1e-3, 1e-3, 5e-3, 5e-3, 5e-3,
              5e-3, 3e-2, 3e-2]

    for (i, c) in enumerate(coils)
        B1 = c[[0, 0, 0]][1]
        B2 = biotSavartRectCenter(I, a, b)
        @test abs(B1 - B2) / abs(B2) < epsRel[i]
    end
end

@testset "RectangularCoil Convergence with numSegments" begin
    I = 100
    a = b = 1.0
    numSegments = [100, 1000, 5000, 10000, 50000]
    coils = [
        RectangularCoil("test", CoordinateSystem(), I, 1, a, b, 0, 0.02, 0.02,
            numSegments=numSegments[l]) for l = 1:length(numSegments)
    ]

    epsRel = [4e-2, 1e-2, 1e-3, 1e-4, 1e-5] # error should decrease

    for (i, c) in enumerate(coils)
        B1 = c[[0, 0, 0]][1]
        B2 = coils[end][[0, 0, 0]][1]
        @test abs(B1 - B2) / abs(B2) < epsRel[i]
    end
end

@testset "RectangularCoil Analytic Segment Fast Path" begin
    I = 100
    a = b = 1.0

    points = [
        SVector(0.0, 0.0, 0.0),
        SVector(0.1, 0.0, 0.0),
        SVector(0.0, 0.1, 0.0),
        SVector(0.0, 0.0, 0.1),
        SVector(0.05, 0.2, 0.3),
        SVector(-0.15, -0.1, 0.05),
    ]

    configurations = [
        # (desc, length, thickness, cornerRadius, curvature, windings, numSegments)
        ("1D wire sharp corners",     0.0,   0.0,   0.0, 0.0, 1,       10000),
        ("1D wire rounded corners",   0.0,   0.0,   0.2, 0.0, 1,       10000),
        ("2D flat rounded",            0.0,   0.02,  0.2, 0.0, 1,        5000),
        ("2D mantel rounded",         0.02,  0.0,   0.2, 0.0, 1,        5000),
        ("3D volume rounded",          0.02,  0.02,  0.2, 0.0, 1,       50000),
        ("3D volume sharp corners",   0.02,  0.02,  0.0, 0.0, 1,       50000),
        ("1D curved curvature=+1",     0.0,   0.0,   0.0, 1.0, 1,       10000),
        ("1D curved curvature=-1",     0.0,   0.0,   0.0,-1.0, 1,       10000),
        ("3D thick curved curvature=+1",0.02, 0.02,  0.0, 1.0, 1,       50000),
        ("3D thick curved with tuple windings", 0.02, 0.02, 0.0, 1.0, (3,4), 50000),
    ]

    for (desc, len, thick, cr, curv, wind_, nSeg) in configurations
        c_disc = RectangularCoil("disc", CoordinateSystem(), I, wind_, a, b, cr, len, thick, curv; numSegments=nSeg)
        c_ana  = RectangularCoil("ana",  CoordinateSystem(), I, wind_, a, b, cr, len, thick, curv; numSegments=nSeg, analyticWireSegments=true)

        for pos in points
            B_disc = c_disc[pos]
            B_ana  = c_ana[pos]
            if !isapprox(B_ana, B_disc; rtol=5e-2, atol=1e-9)
                error("Mismatch for $desc at $pos: B_ana=$B_ana B_disc=$B_disc")
            end
            @test isapprox(B_ana, B_disc; rtol=5e-2, atol=1e-9)
        end

        # Center point should be especially tight.
        B_disc_c = c_disc[SVector(0.0, 0.0, 0.0)]
        B_ana_c  = c_ana[SVector(0.0, 0.0, 0.0)]
        if !isapprox(B_ana_c, B_disc_c; rtol=1e-3)
            error("Center mismatch for $desc: B_ana=$B_ana_c B_disc=$B_disc_c")
        end
        @test isapprox(B_ana_c, B_disc_c; rtol=1e-3)
    end
end

@testset "RectangularCoil Predefined Windings Plot" begin
    I = 100
    a = b = 1.0
    cR = RectangularCoil("test", CoordinateSystem(), I, (4, 2), a, b, 0.0, 0.1, 0.4)
    fig = Figure()
    ax = Axis3(fig[1, 1], aspect=:equal)
    xlims!(-0.5, 0.5)
    ylims!(-0.5, 0.5)
    zlims!(-0.5, 0.5)
    plot!(ax, cR)
    img_dir = joinpath(@__DIR__, "img")
    mkpath(img_dir)
    out = joinpath(img_dir, "testRect.png")
    save(out, fig)
    @test isfile(out)
end

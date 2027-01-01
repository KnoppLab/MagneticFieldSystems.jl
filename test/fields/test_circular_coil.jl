using MagneticFieldSystems
using Test
using CairoMakie
using LinearAlgebra

@testset "CircularCoil Interface" begin
    _ = CircularCoil("coil1", CoordinateSystem([0, 0, 1], [0, 1, 0], [0, 0, 0]),
        1.0, 100, 0.02, 0.01, 0.001,
        RGBA(0 / 255, 73 / 255, 146 / 255, 1.0))
end

@testset "CircularCoil On-Axis Biot-Savart" begin
    x = range(-1, stop=1, length=100)
    I = 100
    r = 0.5

    # Analytical on-axis B-field of a circular current loop
    biotSavartCirc(x, I, r) = I * 4π * 1e-7 / 2 * r^2 / ((r^2 + x^2)^(3/2))

    coils = [
        CircularCoil("test", CoordinateSystem(), I, 1, r, 0, 0; numSegments=100),   # 1D wire coil
        CircularCoil("test", CoordinateSystem(), I, 1, r, 0, 0; numSegments=1000), # 1D wire coil
        CircularCoil("test", CoordinateSystem(), I, 1, r, 0.001, 0),               # 2D mantel coil
        CircularCoil("test", CoordinateSystem(), I, 1, r, 0, 0.001),               # 2D flat coil
        CircularCoil("test", CoordinateSystem(), I, 1, r, 0.001, 0.001),           # 3D volume coil
        CircularCoil("test", CoordinateSystem(), I, 1, r, 0.02, 0; numSegments=5000),  # 2D mantel coil
        CircularCoil("test", CoordinateSystem(), I, 1, r, 0, 0.02; numSegments=5000),  # 2D flat coil
        CircularCoil("test", CoordinateSystem(), I, 1, r, 0.02, 0.02),             # 3D volume coil
    ]

    epsRel = [1e-12, 1e-12, 1e-12, 1e-12, 1e-12,
              5e-3, 3e-2, 3e-2]

    for (i, c) in enumerate(coils)
        for x_ in x
            B1 = c[[x_, 0, 0]][1]
            B2 = biotSavartCirc(x_, I, r)
            @test abs(B1 - B2) / abs(B2) < epsRel[i]
        end
    end
end

@testset "CircularCoil Convergence with numSegments" begin
    I = 100
    r = 0.5
    numSegments = [100, 1000, 5000, 10000, 50000]
    coils = [
        CircularCoil("test", CoordinateSystem(), I, 1, r, 0.02, 0.02, numSegments=numSegments[l])
        for l = 1:length(numSegments)
    ]

    epsRel = [4e-2, 1e-2, 1e-3, 1e-4, 1e-5] # error should decrease

    for (i, c) in enumerate(coils)
        B1 = c[[0, 0, 0]][1]
        B2 = coils[end][[0, 0, 0]][1]
        @test abs(B1 - B2) / abs(B2) < epsRel[i]
    end
end

@testset "CircularCoil Analytic Segment Fast Path" begin
    I = 100
    r = 0.5

    # Sample points both on- and off-axis, in and out of the coil plane.
    points = [
        SVector(0.0, 0.0, 0.0),
        SVector(0.1, 0.0, 0.0),
        SVector(-0.2, 0.0, 0.0),
        SVector(0.0, 0.1, 0.0),
        SVector(0.0, 0.0, 0.2),
        SVector(0.05, 0.2, 0.3),
        SVector(-0.15, -0.1, 0.05),
        SVector(0.0, 0.45, 0.0),  # in the loop plane, near (but off) the wire
        SVector(0.3, 0.4, 0.5),
    ]

    configurations = [
        # (length, thickness, windings, numSegments, description)
        (0.0,  0.0,   1,        10000, "1D wire coil"),
        (0.0,  0.001, 1,        10000, "2D flat coil"),
        (0.001,0.0,   1,        10000, "2D mantel coil"),
        (0.001,0.001, 1,        10000, "3D volume coil"),
        (0.02, 0.02,  1,        50000, "3D thick volume coil"),
        (0.02, 0.02,  (3, 4),   50000, "3D volume coil with tuple windings"),
    ]

    for (length_, thick_, wind_, nSeg, desc) in configurations
        c_disc = CircularCoil("disc", CoordinateSystem(), I, wind_, r, length_, thick_; numSegments=nSeg)
        c_ana  = CircularCoil("ana",  CoordinateSystem(), I, wind_, r, length_, thick_; numSegments=nSeg, analyticWireSegments=true)

        # Reference: high-resolution discrete coil (same wire for both, so this
        # tests analytic-vs-discrete agreement rather than absolute accuracy).
        for pos in points
            B_disc = c_disc[pos]
            B_ana  = c_ana[pos]
            # Analytic single-loop arc reproduces the discrete wire's sensitivity
            # up to the discretisation error of the discrete version. The
            # analytic value is essentially exact, so we compare against the
            # discrete one with a tolerance that reflects the coarsest case
            # (off-axis near the wire).
            if !isapprox(B_ana, B_disc; rtol=5e-2, atol=1e-9)
                error("Mismatch for $desc at $pos: B_ana=$B_ana B_disc=$B_disc")
            end
            @test isapprox(B_ana, B_disc; rtol=5e-2, atol=1e-9)
        end

        # On-axis should be especially tight (no loop-plane singularity).
        B_disc_on = c_disc[SVector(0.0, 0.0, 0.0)]
        B_ana_on  = c_ana[SVector(0.0, 0.0, 0.0)]
        if !isapprox(B_ana_on, B_disc_on; rtol=1e-3)
            error("On-axis mismatch for $desc: B_ana=$B_ana_on B_disc=$B_disc_on")
        end
        @test isapprox(B_ana_on, B_disc_on; rtol=1e-3)
    end
end

@testset "CircularCoil Analytic vs On-Axis Biot-Savart" begin
    # For an infinitesimally thin loop, the analytic arc representation is
    # exact, so the on-axis field should match the closed-form Biot-Savart
    # expression to machine precision (no discretisation error).
    I = 100
    r = 0.5
    biotSavartCirc(x, I, r) = I * 4π * 1e-7 / 2 * r^2 / ((r^2 + x^2)^(3/2))

    c = CircularCoil("test", CoordinateSystem(), I, 1, r, 0, 0; numSegments=100, analyticWireSegments=true)

    for x_ in range(-1, stop=1, length=20)
        B1 = c[[x_, 0, 0]][1]
        B2 = biotSavartCirc(x_, I, r)
        @test isapprox(B1, B2; rtol=1e-10)
    end
end

@testset "CircularCoil Plot Smoke" begin
    I = 100
    r = 0.5
    c = CircularCoil("test", CoordinateSystem(), I, 1, r, 0, 0; numSegments=100)
    fig = Figure()
    ax = Axis3(fig[1, 1])
    plot!(ax, c)
    img_dir = joinpath(@__DIR__, "img")
    mkpath(img_dir)
    out = joinpath(img_dir, "testCirc.png")
    save(out, fig)
    @test isfile(out)
end

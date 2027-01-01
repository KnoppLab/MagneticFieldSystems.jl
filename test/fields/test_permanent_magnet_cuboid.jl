using MagneticFieldSystems
using Test
using LinearAlgebra

@testset "PermanentMagnetCuboid On-Axis Field" begin
    A = B = L = 0.01
    # Start sufficiently far from surface; at d<0.005 the grid is too coarse
    x = range(0.01, stop=0.04, length=35)
    Br = 1.0

    # Analytical on-axis B-field of a uniformly magnetized prism.
    # Arguments: (distance_from_near_face, Br, transverse_dim1, transverse_dim2, length_along_mag_axis)
    permMagCuboid(x, Br, A, B, L) = Br / π * (
        atan(A * B / (2x * sqrt(4x^2 + A^2 + B^2)))
        - atan(A * B / (2(L + x) * sqrt(4(L + x)^2 + A^2 + B^2)))
    )

    # c is centered: length(x)=A, width(y)=B, height(z)=L, magnetized along x
    c = PermanentMagnetCuboid("test", CoordinateSystem(), Br, A, B, L)

    for x_ in x
        d = x_ - A / 2  # distance from the near face (at +A/2)
        B1 = c[[x_, 0, 0]][1]
        B2 = permMagCuboid(d, Br, c.width, c.height, c.length)
        @test abs(B1 - B2) / abs(B2) < 1e-4
    end
end

# # Steering a field-free point
#
# Let the currents in two loops flow in opposite directions, and their fields cancel in the centre: a **field-free
# point**, with the field growing in every direction around it. Magnetic particle imaging moves such a point through the
# object to take a picture. Here we build one, move it with a second pair of coils, and find it again by
# differentiating the field.

using MagneticFieldSystems, CairoMakie, LinearAlgebra
include(joinpath(pkgdir(MagneticFieldSystems), "docs", "examples", "style.jl"));  #hide
set_theme!(docsTheme());  #hide
CairoMakie.activate!(px_per_unit = 2);  #hide

# The colours and the look of the figures are defined in
# [`style.jl`](https://github.com/KnoppLab/MagneticFieldSystems.jl/blob/main/docs/examples/style.jl).

# ## Two channels
#
# The gradient pair is connected in opposition, the drive pair in series. A `CurrentSource` describes this wiring: each
# channel is a list of coils with a factor for each coil.

R = 0.1
onAxis(x) = CoordinateSystem([1, 0, 0], [0, 1, 0], [x, 0, 0])
loop(x, turns) = CircularCoil(onAxis(x), 1.0, turns, R, 0.0, 0.0;
                              analyticWireSegments = true)

a = sqrt(3) / 2 * R                            # √3 R apart: the most linear gradient
g1, g2 = loop(-a, 200), loop(a, 200)
d1, d2 = loop(-R / 2, 50), loop(R / 2, 50)     # R apart: the most uniform field

source = CurrentSource([[g1, g2], [d1, d2]];
                       factors = [[1.0, -1.0], [1.0, 1.0]], currents = [10.0, 0.0])
system = MagneticFieldSystem(ComposedField([g1, g2, d1, d2]), source);

# The sensitivity of a channel is its field per ampere. The total field is the sum over the channels of sensitivity
# times current:

field(r, I) = txSensitivities(system, r) * I
1e3 * field([0.02, 0.0, 0.0], [10.0, 0.0])     # mT

# ## Finding the point
#
# `txSensitivityJacobians` returns the spatial derivatives of the sensitivities. They come from automatic
# differentiation, not from finite differences. With them, Newton's method finds the zero of the field in a few steps:

function fieldFreePoint(I; r = zeros(3))
  for _ in 1:20
    J = sum(txSensitivityJacobians(system, r)[:, :, c] * I[c] for c in eachindex(I))
    step = J \ field(r, I)
    r -= step
    norm(step) < 1e-12 && break
  end
  return r
end

currents = [[10.0, I] for I in (-10.0, 0.0, 10.0)]
points = fieldFreePoint.(currents)
round.(1e3 .* first.(points); digits = 2)      # position on the axis in mm

# ## The picture
#
# The drive current moves the point along the axis, and the zero found by Newton's method, the orange dot, sits where
# the map is lightest.

xs = range(-0.06, 0.06; length = 161)
ys = range(-0.08, 0.08; length = 201)

fig = Figure(size = (860, 420))
for (k, I) in enumerate(currents)
  B = evaluateField(system, xs, ys; currents = I, plane = :z, offset = 0.0)
  magnitude = 1e3 .* hypot.(B[1, :, :], B[2, :, :], B[3, :, :])
  ax = Axis(fig[1, k]; aspect = DataAspect(), limits = (-60, 60, -80, 80),
            title = "drive current " * ("−10 A", "0 A", "10 A")[k],
            xlabel = "x / mm", ylabel = "y / mm", xticks = -40:40:40)
  k > 1 && hideydecorations!(ax)
  heatmap!(ax, 1e3xs, 1e3ys, magnitude;
           colormap = MAGNITUDE, colorrange = (0, 20), interpolate = true)
  contour!(ax, 1e3xs, 1e3ys, magnitude;
           levels = [2, 4, 8, 12, 16], color = (:white, 0.7), linewidth = 1)
  scatter!(ax, 1e3points[k][1], 1e3points[k][2];
           color = ORANGE, markersize = 13, strokecolor = :white, strokewidth = 2)
end
rowsize!(fig.layout, 1, Aspect(1, 160 / 120))
Colorbar(fig[1, 4]; colormap = MAGNITUDE, colorrange = (0, 20), label = "|B| / mT")
resize_to_layout!(fig)
fig

# ## A check for free
#
# A magnetic field has no sources, so its three gradients add up to zero. By symmetry, the gradient along the axis is
# then twice as steep as the two across it, with the opposite sign. In mT/m per ampere:

J = txSensitivityJacobians(system, [0.0, 0.0, 0.0])[:, :, 1]
round.(1e3 .* diag(J); digits = 3)

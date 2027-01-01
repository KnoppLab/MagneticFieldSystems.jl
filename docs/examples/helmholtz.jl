# # A uniform field from two loops
#
# Two equal loops on one axis, one radius apart, carrying the same current: the Helmholtz pair, the standard way to
# make a uniform field. This page builds one, checks it against the textbook and shows why the distance has to be
# exactly one radius.

using MagneticFieldSystems, CairoMakie
include(joinpath(pkgdir(MagneticFieldSystems), "docs", "examples", "style.jl"));  #hide
set_theme!(docsTheme());  #hide
CairoMakie.activate!(px_per_unit = 2);  #hide

# The colours and the look of the figures are defined in
# [`style.jl`](https://github.com/KnoppLab/MagneticFieldSystems.jl/blob/main/docs/examples/style.jl).

# ## The pair
#
# A coil is placed by a `CoordinateSystem`: its first direction is the coil axis, its last entry the centre. Then
# follow current, turns, radius, and the length and thickness of the winding. With zero length and thickness the coil
# is a thin loop. All lengths are in metres, currents in ampere and fields in tesla.

R = 0.1
onAxis(x) = CoordinateSystem([1, 0, 0], [0, 1, 0], [x, 0, 0])
loop(x) = CircularCoil(onAxis(x), 1.0, 1, R, 0.0, 0.0; analyticWireSegments = true)

pair(d) = ComposedField([loop(-d / 2), loop(d / 2)])
helmholtz = pair(R);

# A field is evaluated by indexing it with a position. At the centre of a Helmholtz pair, the textbook gives
# ``B = (4/5)^{3/2} \mu_0 I / R``. Both numbers in microtesla:

B0 = helmholtz[0.0, 0.0, 0.0][1]
textbook = (4 / 5)^(3 / 2) * μ₀ / R
(computed = 1e6 * B0, textbook = 1e6 * textbook)

# ## Why one radius?
#
# Closer together, the field peaks between the loops. Further apart, it has two peaks with a dip in the middle. Just in
# between lies the distance at which the field is flat in the centre:

x = range(-0.6R, 0.6R; length = 241)
onAxisField(f, x) = f[x, 0.0, 0.0][1]
deviation(f) = 100 .* (onAxisField.(Ref(f), x) ./ onAxisField(f, 0.0) .- 1)

fig = Figure(size = (760, 380))
ax = Axis(fig[1, 1]; limits = (-0.6, 0.85, -21, 5),
          xlabel = "position on the axis / R", ylabel = "deviation from the centre / %",
          title = "At a distance of R the field is flat in the centre")
for (d, color) in ((0.8, ORANGE), (1.0, BLUE), (1.2, AQUA))
  y = deviation(pair(d * R))
  lines!(ax, x / R, y; color)
  text!(ax, 0.62, y[end]; text = "$d R apart", align = (:left, :center))
end
fig

# ## How large is the uniform region?
#
# `evaluateField` computes a whole slice, using all threads. The bands show how far the field differs from the one at
# the centre. The orange dots are the loops, cut by the plane.

xs = range(-0.09, 0.09; length = 361)
ys = range(-0.115, 0.115; length = 461)
B = evaluateField(helmholtz, xs, ys; plane = :z, offset = 0.0)
err = 100 .* hypot.(B[1, :, :] .- B0, B[2, :, :], B[3, :, :]) ./ B0

bands = cgrad(["#14519a", "#257de0", "#6aa9ec", "#b7d6f7"], 4; categorical = true)
fig = Figure(size = (620, 600))
ax = Axis(fig[1, 1]; aspect = DataAspect(), limits = (-90, 90, -115, 115),
          xlabel = "x / mm", ylabel = "y / mm", xticks = -80:40:80)
band = [searchsortedfirst([0.1, 1, 5, 20], e) for e in err]     # 5: more than 20 %
heatmap!(ax, 1e3xs, 1e3ys, band;
         colormap = bands, colorrange = (0.5, 4.5), highclip = "#f4f9ff")
foreach(coil -> drawCut!(ax, coil), helmholtz.fields)
Colorbar(fig[1, 2]; colormap = bands, colorrange = (0, 4),
         ticks = (0:4, ["0", "0.1 %", "1 %", "5 %", "20 %"]),
         label = "deviation from the field at the centre")
fig

# The largest deviation within a quarter of a radius around the centre, in percent:

maximum(err[hypot.(xs, ys') .<= R / 4])

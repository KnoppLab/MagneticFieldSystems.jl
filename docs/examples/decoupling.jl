# # Two coils that do not see each other
#
# Neighbouring coils couple: a changing current in one induces a voltage in the other. Receive arrays in magnetic
# resonance imaging avoid this with a neat trick. They let neighbouring coils **overlap**, by just the right amount.
# This page finds that amount.

using MagneticFieldSystems, CairoMakie
include(joinpath(pkgdir(MagneticFieldSystems), "docs", "examples", "style.jl"));  #hide
set_theme!(docsTheme());  #hide
CairoMakie.activate!(px_per_unit = 2);  #hide

# The colours and the look of the figures are defined in
# [`style.jl`](https://github.com/KnoppLab/MagneticFieldSystems.jl/blob/main/docs/examples/style.jl).

# ## Mutual inductance
#
# Take two flat loops of 5 cm radius, one 2 mm above the other, as on the two sides of a thick circuit board. The upper
# one is moved sideways by ``d``.

R = 0.05
flat(x, z) = CoordinateSystem([0, 0, 1], [0, 1, 0], [x, 0, z])
flatLoop(x, z) = CircularCoil(flat(x, z), 1.0, 1, R, 0.0, 0.0; numSegments = 500)
M(d) = mutualInductance(flatLoop(0.0, 0.0), flatLoop(d, 0.002));

# On top of each other, the field lines of one loop cross the other in the same direction. Side by side, they return
# through the neighbour in the opposite direction. So the mutual inductance changes its sign somewhere in between:

(onTop = 1e9 * M(0.0), sideBySide = 1e9 * M(2R))      # nH

# ## The right overlap
#
# Bisection finds the zero:

function zeroOf(f, a, b)
  while b - a > 1e-7
    c = (a + b) / 2
    f(a) * f(c) <= 0 ? (b = c) : (a = c)
  end
  return (a + b) / 2
end

d0 = zeroOf(M, R, 2R)
d0 / R

# The centres have to be about one and a half radii apart.

d = range(0.5R, 3R; length = 101)

fig = Figure(size = (760, 520))
ax = Axis(fig[2, 1]; limits = (0.5, 3, -30, 90),
          xlabel = "distance of the centres / R", ylabel = "mutual inductance / nH")
hlines!(ax, 0; color = MUTED, linewidth = 1)
lines!(ax, d / R, 1e9 .* M.(d); color = BLUE)
scatter!(ax, d0 / R, 0;
         color = ORANGE, markersize = 14, strokecolor = :white, strokewidth = 2)
text!(ax, d0 / R + 0.05, 6; text = "no coupling at $(round(d0 / R; digits = 2)) R")

sketch = Axis(fig[1, 1]; aspect = DataAspect(), limits = (-1.3, 13.3, -1.1, 1.9))
hidedecorations!(sketch); hidespines!(sketch)
for (x0, δ, label) in ((0.0, 0.7, "coupled, M > 0"),
                       (4.6, d0 / R, "decoupled"),
                       (9.7, 2.2, "coupled, M < 0"))
  arc!(sketch, Point2f(x0, 0), 1, 0, 2π; color = BLUE)
  arc!(sketch, Point2f(x0 + δ, 0), 1, 0, 2π; color = ORANGE)
  text!(sketch, x0 + δ / 2, 1.2; text = label, align = (:center, :bottom))
end
rowsize!(fig.layout, 1, Relative(0.3))
fig

# ## How much it helps
#
# A current of 1 A at 100 kHz in one loop induces the voltage ``2\pi f |M| I`` in the other. Side by side it is, in
# millivolt,

voltage(M) = 1e3 * 2π * 100e3 * abs(M)
voltage(M(2R))

# and at the right overlap, even if the position is off by half a millimetre:

voltage(M(d0 + 0.5e-3))

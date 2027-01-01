# # A strong field without current
#
# Put magnets in a circle and turn each one a little further than its neighbour. Done right, their fields add up inside
# the ring and cancel outside: a **Halbach ring**. It makes a strong, uniform field without any power supply, and small
# magnetic resonance scanners are built this way. This page builds one, and then turns it into a magnet with a
# dial.

using MagneticFieldSystems, CairoMakie, LinearAlgebra
include(joinpath(pkgdir(MagneticFieldSystems), "docs", "examples", "style.jl"));  #hide
set_theme!(docsTheme());  #hide
CairoMakie.activate!(px_per_unit = 2);  #hide

# ## The ring
#
# Sixteen bars with a square cross-section stand on a circle, each with one side facing the centre. The magnetization
# of the bar at the angle ``\varphi`` points in the direction ``2\varphi``. Seen from the bar, which is itself turned by
# ``\varphi``, this is the angle ``\varphi`` again. A magnetization is given in the axes of the magnet, so a vector does
# the job. The keyword `turn` rotates the whole ring; it will be useful later.

J = 1.3                                        # polarization in tesla
N = 16

function halbachRing(radius, side, length; turn = 0.0)
  bars = map(range(0, 2π; length = N + 1)[1:N]) do φ
    u = [cos(φ + turn), sin(φ + turn), 0]      # away from the centre
    v = [-sin(φ + turn), cos(φ + turn), 0]
    place = CoordinateSystem(u, v, radius * u)
    PermanentMagnetCuboid(place, [J * cos(φ), J * sin(φ), 0], side, side, length)
  end
  return ComposedField(bars)
end

ring = halbachRing(37e-3, 12e-3, 80e-3)
1e3 * ring[0.0, 0.0, 0.0]                      # mT

# About a third of a tesla, in one direction. The picture shows why the ring is so useful: the field is uniform inside,
# and there is hardly any outside. The arrows are the magnetizations of the bars.

function drawRing!(ax, ring; color = ORANGE)
  for bar in ring.fields
    c, R, a = bar.c.t, bar.c.R, bar.length / 2
    corners = [c + R * [x, y, 0] for (x, y) in ((-a, -a), (a, -a), (a, a), (-a, a))]
    poly!(ax, [Point2f(1e3p[1], 1e3p[2]) for p in corners];
          color = :white, strokecolor = color, strokewidth = 2)
    m = normalize(R * bar.magnetization) * 1.2a
    arrows2d!(ax, [Point2f(1e3(c - m / 2)[1:2]...)], [Vec2f(1e3m[1:2]...)];
              color, shaftwidth = 2, tipwidth = 7, tiplength = 6)
  end
end

s = range(-65e-3, 65e-3; length = 261)
B = evaluateField(ring, s, s; plane = :z, offset = 0.0)
magnitude = 1e3 .* hypot.(B[1, :, :], B[2, :, :], B[3, :, :])
line(p) = Point2f(ring[p[1] / 1e3, p[2] / 1e3, 0.0][1:2])

fig = Figure(size = (660, 560))
ax = Axis(fig[1, 1]; aspect = DataAspect(), limits = (-65, 65, -65, 65),
          xlabel = "x / mm", ylabel = "y / mm")
hm = heatmap!(ax, 1e3s, 1e3s, magnitude; colormap = MAGNITUDE, colorrange = (0, 500))
streamplot!(ax, line, -28 .. 28, -28 .. 28; color = _ -> (:white, 0.8), linewidth = 1.5,
            arrow_size = 9, gridsize = (12, 12), density = 0.7)
drawRing!(ax, ring)
Colorbar(fig[1, 2], hm; label = "|B| / mT")
fig

# ## How long does it have to be?
#
# For endless bars there is a simple formula. Seen from the centre, each bar of cross-section ``a^2`` acts like a line
# of dipoles, and all of them pull in the same direction:
# ``B_\infty = N J a^2 / (2\pi r^2)``. Real bars end somewhere, and that costs field:

textbook = N * J * 12e-3^2 / (2π * 37e-3^2)
lengths = range(5e-3, 300e-3; length = 60)
centre = [halbachRing(37e-3, 12e-3, L)[0.0, 0.0, 0.0][1] for L in lengths]

fig = Figure(size = (720, 360))
ax = Axis(fig[1, 1]; limits = (0, 300, 0, 400),
          xlabel = "length of the bars / mm", ylabel = "field in the centre / mT",
          title = "Twice the diameter is long enough")
hlines!(ax, 1e3textbook; color = MUTED, linewidth = 1.5)
text!(ax, 4, 1e3textbook + 6; text = "endless bars, textbook", color = MUTED)
lines!(ax, 1e3lengths, 1e3centre; color = BLUE)
fig

# The longest ring reaches this share of the formula:

centre[end] / textbook

# ## A magnet with a dial
#
# A permanent magnet cannot be switched off. Two of them can. Put a second ring around the first one, 1.6 times as large
# in every dimension. A magnet scaled as a whole makes the same field in its centre, so both rings are equally strong.
# Turned by 180° against each other, they cancel. Every value in between is just a matter of the angle:

inner = ring
outer(turn) = halbachRing(1.6 * 37e-3, 1.6 * 12e-3, 1.6 * 80e-3; turn)
dial(turn) = norm((inner + outer(turn))[0.0, 0.0, 0.0])

turns = range(0, 2π; length = 73)
fig = Figure(size = (820, 470))
ax = Axis(fig[2, 1:3]; xlabel = "angle between the rings / °",
          ylabel = "field in the centre / mT", xticks = 0:90:360,
          limits = (-6, 366, -25, 720))
lines!(ax, rad2deg.(turns), 1e3 .* dial.(turns); color = BLUE)
for (k, turn) in enumerate((0.0, π / 2, π))
  top = Axis(fig[1, k]; aspect = DataAspect(), limits = (-72, 72, -72, 72),
             title = "$(round(Int, rad2deg(turn)))°", titlealign = :center)
  hidedecorations!(top); hidespines!(top)
  both = inner + outer(turn)
  drawRing!(top, outer(turn); color = BLUE)
  drawRing!(top, inner)
  b = 40 / 0.7 * both[0.0, 0.0, 0.0][1:2]      # the field, as an arrow in the centre
  norm(b) > 1 && arrows2d!(top, [Point2f(-b / 2)], [Vec2f(b)];
                           color = INK, shaftwidth = 4, tipwidth = 14, tiplength = 12)
  scatter!(ax, rad2deg(turn), 1e3 * dial(turn); color = ORANGE, markersize = 14,
           strokecolor = :white, strokewidth = 2)
end
rowsize!(fig.layout, 1, Relative(0.45))
fig

# The magnets have to be held, though. This is the torque that the field of the inner ring exerts on the outer one at
# 90°, added up over its bars, in newton metres. It is negative and pulls the ring back to 0°:

sum(torque(bar, inner; about = [0, 0, 0]) for bar in outer(π / 2).fields)[3]

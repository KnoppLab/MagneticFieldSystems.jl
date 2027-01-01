# Pictures of the documentation that are not part of an example: title picture, logo, the cards of the home page and
# the building blocks on the page Concepts.  julia --project=docs docs/pictures.jl
using MagneticFieldSystems, LinearAlgebra, CairoMakie
include(joinpath(@__DIR__, "examples", "style.jl"))

const PUBLIC = joinpath(@__DIR__, "src", "public")

# ---- title picture and logo: two coils with opposed currents, cut through their axis

loop(x, I) = CircularCoil(CoordinateSystem([1, 0, 0], [0, 1, 0], [x, 0, 0]), I, 1, 0.1, 0.0, 0.0; analyticWireSegments = true)
field = ComposedField([loop(-0.07, 1.0), loop(0.07, -1.0)])
onDisc(x, y) = hypot(x, y) < 0.16

function picture(file, n; lines = true, dot = 30)
  fig = Figure(size = (n, n), backgroundcolor = :transparent, figure_padding = 0)
  ax = Axis(fig[1, 1]; aspect = DataAspect(), limits = (-165, 165, -165, 165), backgroundcolor = :transparent)
  hidedecorations!(ax); hidespines!(ax)
  s = range(-0.165, 0.165; length = 600)
  B = evaluateField(field, s, s; plane = :z, offset = 0.0)
  level = [onDisc(s[i], s[j]) ? min(1e6 * norm(B[:, i, j]), 12.0)^0.6 : NaN for i in eachindex(s), j in eachindex(s)]
  heatmap!(ax, 1e3s, 1e3s, level; colormap = MAGNITUDE, colorrange = (0, 12^0.6), nan_color = :transparent, interpolate = false)
  if lines
    # Field lines of an axisymmetric field are the contours of the flux ψ(x, ρ) = ∫₀^ρ Bx ρ' dρ'.
    ρ = range(0, 0.165; length = 800)
    Bx = evaluateField(field, s, ρ; plane = :z, offset = 0.0)[1, :, :]
    ψ = cumsum(Bx .* ρ'; dims = 2) .* step(ρ)
    ψ = [hypot(x, r) < 0.16 ? p : NaN for (x, r, p) in zip(repeat(s, 1, 800), repeat(ρ', 600), ψ)]
    top = maximum(abs, filter(isfinite, ψ))
    levels = sort([sgn * q * top for sgn in (-1, 1) for q in (0.015, 0.06, 0.13, 0.22, 0.33, 0.46, 0.61, 0.78)])
    for side in (1, -1)
      contour!(ax, 1e3s, side * 1e3ρ, ψ; levels, color = (:white, 0.75), linewidth = 1.6)
    end
  end
  arc!(ax, Point2f(0, 0), 160, 0, 2π; color = :white, linewidth = n / 130)
  scatter!(ax, [-70, -70, 70, 70], [100, -100, 100, -100]; color = ORANGE, markersize = dot, strokecolor = :white, strokewidth = dot / 8)
  save(file, fig; px_per_unit = 2)
end

picture(joinpath(PUBLIC, "hero.png"), 560)
picture(joinpath(PUBLIC, "logo.png"), 96; lines = false, dot = 17)

# ---- cards: a field map that fills the picture, white field lines, the sources in orange. Lengths in mm.

const W, H = 480, 270
place(u, v, c) = CoordinateSystem(u, v, c)

function card(draw!, file, field; half, top, plane = :z, offset = 0.0, gamma = 0.6, lines = true, shift = (0, 0))
  fig = Figure(size = (W, H), figure_padding = 0)
  w, h = half, half * H / W
  ax = Axis(fig[1, 1]; limits = (shift[1] - w, shift[1] + w, shift[2] - h, shift[2] + h))
  hidedecorations!(ax); hidespines!(ax)
  a = range(shift[1] - w, shift[1] + w; length = 480)
  b = range(shift[2] - h, shift[2] + h; length = 270)
  B = evaluateField(field, a ./ 1e3, b ./ 1e3; plane, offset = offset / 1e3)
  level = [min(norm(B[:, i, j]) / top, 1.0)^gamma for i in eachindex(a), j in eachindex(b)]
  heatmap!(ax, a, b, level; colormap = MAGNITUDE, colorrange = (0, 1), interpolate = true)
  if lines
    k = plane == :z ? [1, 2] : plane == :y ? [1, 3] : [2, 3]
    at(p) = plane == :z ? [p[1], p[2], offset] ./ 1e3 : plane == :y ? [p[1], offset, p[2]] ./ 1e3 : [offset, p[1], p[2]] ./ 1e3
    streamplot!(ax, p -> Point2f(field[at(p)][k]), (shift[1] - w) .. (shift[1] + w), (shift[2] - h) .. (shift[2] + h);
                color = _ -> (:white, 0.65), linewidth = 1.3, arrow_size = 0, gridsize = (36, 20), density = 1.0,
                stepsize = half / 300, maxsteps = 1000)
  end
  draw!(ax)
  save(joinpath(PUBLIC, "cards", file), fig; px_per_unit = 2)
end

mkpath(joinpath(PUBLIC, "cards"))
along(x) = place([1, 0, 0], [0, 1, 0], [x, 0, 0])
dots!(ax, x, y) = scatter!(ax, x, y; color = ORANGE, markersize = 20, strokecolor = :white, strokewidth = 2.5)
body!(ax, points) = poly!(ax, points; color = (:white, 0.92), strokecolor = ORANGE, strokewidth = 3)

coil(x, I) = CircularCoil(along(x), I, 1, 0.1, 0.0, 0.0; analyticWireSegments = true)
card("helmholtz.png", coil(-0.05, 1.0) + coil(0.05, 1.0); half = 215, top = 25e-6) do ax
  dots!(ax, [-50, -50, 50, 50], [100, -100, 100, -100])
end
card("fieldfreepoint.png", coil(-0.087, 1.0) + coil(0.087, -0.8); half = 215, top = 12e-6) do ax
  dots!(ax, [-87, -87, 87, 87], [100, -100, 100, -100])
end

flat(x) = CircularCoil(place([0, 0, 1], [0, 1, 0], [x, 0, 0]), 1.0, 1, 0.05, 0.0, 0.0; analyticWireSegments = true)
card("decoupling.png", flat(-0.038) + flat(0.038); half = 125, top = 60e-6, offset = 4.0, lines = false, gamma = 0.8) do ax
  for (x, c) in ((-38, ORANGE), (38, :white))
    arc!(ax, Point2f(x, 0), 50, 0, 2π; color = c, linewidth = 5)
  end
end

upright(z) = place([0, 0, 1], [1, 0, 0], [0, 0, z])
magnet = PermanentMagnetCylinder(upright(6.5e-3), 1.2, 5e-3, 5e-3)
plate = magnetize(SoftIronCuboid(upright(-2e-3), 1000, 4e-3, 60e-3, 60e-3; cells = (2, 30, 30)), magnet)
card("ironplate.png", magnet + plate; half = 22, top = 0.5, plane = :y, offset = 1.0, shift = (0.03, 4.02)) do ax
  body!(ax, Rect2f(-5, 4, 10, 5))
  poly!(ax, Rect2f(-30, -4, 60, 4); color = :transparent, strokecolor = ORANGE, strokewidth = 3)
end

bars = map(range(0, 2π; length = 17)[1:16]) do φ
  u = [cos(φ), sin(φ), 0]
  PermanentMagnetCuboid(place(u, [-sin(φ), cos(φ), 0], 0.037u), 1.3 .* [cos(φ), sin(φ), 0], 0.012, 0.012, 0.08)
end
card("halbach.png", ComposedField(bars); half = 84, top = 0.6) do ax
  for bar in bars
    c, R = 1e3bar.c.t, bar.c.R
    body!(ax, [Point2f((c + R * [x, y, 0])[1:2]) for (x, y) in ((-6, -6), (6, -6), (6, 6), (-6, 6))])
    m = R * bar.magnetization * 6.5
    arrows2d!(ax, [Point2f((c - m / 2)[1:2])], [Vec2f(m[1:2])]; color = ORANGE, shaftwidth = 2, tipwidth = 7, tiplength = 6)
  end
end

path(t) = [0.06 * sin(2π * t), 0.05 * sin(4π * t) * 0.8]
hidden = PermanentMagnetSphere(place([0, 0, 1], [1, 0, 0], [path(0.87)..., 0.05]), 1.2, 3e-3)
card("hiddenmagnet.png", hidden; half = 128, top = 130e-6, lines = false, gamma = 0.7) do ax
  s = [Point2f(x, y) for x in -100:50:100 for y in -50:50:50]
  scatter!(ax, s; marker = :rect, markersize = 15, color = (:white, 0.9), strokecolor = MUTED, strokewidth = 1)
  lines!(ax, [1e3 * Point2f(path(t)) for t in range(0, 0.87; length = 300)]; color = (ORANGE, 0.9), linewidth = 3.5)
  dots!(ax, [1e3path(0.87)[1]], [1e3path(0.87)[2]])
end

# ---- building blocks, for the page Concepts

# prism along u over a star with five points
star = [(isodd(k) ? 0.009 : 0.02) .* (cospi(k / 5), sinpi(k / 5)) for k in 0:9]
corners = [SVector(x, p...) for x in (-0.004, 0.004) for p in [star; [(0.0, 0.0)]]]
sides = [t for k in 1:10 for n in (mod1(k + 1, 10),)
         for t in ((11, n, k), (22, k + 11, n + 11), (k, n, n + 11), (k, n + 11, k + 11))]
blocks = [
  "CircularCoil" => CircularCoil(along(0.0), 1.0, (1, 6), 0.02, 0.014, 0.0; numSegments = 1200),
  "RectangularCoil" => RectangularCoil(along(0.0), 1.0, (4, 1), 0.036, 0.036, 0.008, 0.0, 0.01; numSegments = 1200),
  "PermanentMagnetCuboid" => PermanentMagnetCuboid(along(0.0), 1.2, 0.03, 0.022, 0.022),
  "PermanentMagnetCylinder" => PermanentMagnetCylinder(along(0.0), 1.2, 0.017, 0.016; innerRadius = 0.008),
  "PermanentMagnetSphere" => PermanentMagnetSphere(along(0.0), 1.2, 0.015),
  "PermanentMagnetMesh" => PermanentMagnetMesh(along(0.0), 1.2, corners, sides),
  "SoftIronCuboid" => SoftIronCuboid(along(0.0), 1000, 0.006, 0.04, 0.04),
  "Magnetometer" => Magnetometer(along(0.0)),
]
fig = Figure(size = (1120, 540), backgroundcolor = :white, fontsize = 15)
for (k, (name, part)) in enumerate(blocks)
  row, col = divrem(k - 1, 4) .+ 1
  ax = Axis3(fig[row, col]; aspect = :data, limits = (-0.024, 0.036, -0.024, 0.024, -0.024, 0.024), azimuth = 1.0,
             elevation = 0.35, title = name, titlecolor = INK, titlefont = :regular, protrusions = (0, 0, 0, 24))
  hidedecorations!(ax); hidespines!(ax)
  part isa PermanentMagnetMesh ? plot!(ax, part; strokewidth = 1) : plot!(ax, part)
  # the direction u of the coordinate system, from the surface of the part outwards
  x0 = part isa Union{AbstractCoil,Magnetometer} ? 0.0 : maximum(BoundingBox(part))[1]
  lines!(ax, [Point3f(x0, 0, 0), Point3f(0.033, 0, 0)]; color = ORANGE, linewidth = 3)
  text!(ax, Point3f(0.035, 0, 0); text = "u", color = ORANGE, font = :bold, align = (:center, :center), fontsize = 17)
end
save(joinpath(PUBLIC, "blocks.png"), fig; px_per_unit = 2)

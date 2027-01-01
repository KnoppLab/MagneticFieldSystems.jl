# Title picture and logo of the documentation: two coils with opposed currents, cut through their axis, with the
# magnitude of the field and its field lines.  julia --project=docs docs/hero.jl
using MagneticFieldSystems, LinearAlgebra
include(joinpath(@__DIR__, "examples", "style.jl"))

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

picture(joinpath(@__DIR__, "src", "public", "hero.png"), 560)
picture(joinpath(@__DIR__, "src", "public", "logo.png"), 96; lines = false, dot = 17)

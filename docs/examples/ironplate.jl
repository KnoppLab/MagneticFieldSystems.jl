# # A magnet on an iron plate
#
# Everyone knows how a magnet snaps to a fridge. How strong is the pull, and how quickly does it fade? This page
# computes the force between a cylinder magnet and an iron plate, and checks it with a mirror image.

using MagneticFieldSystems, CairoMakie, LinearAlgebra
include(joinpath(pkgdir(MagneticFieldSystems), "docs", "examples", "style.jl"));  #hide
set_theme!(docsTheme());  #hide
CairoMakie.activate!(px_per_unit = 2);  #hide

# ## Magnet and plate
#
# The magnet is a cylinder of 5 mm radius and 5 mm length with a polarization of 1.2 T along its axis. Magnets are
# placed like coils: the axis points along the first direction of the `CoordinateSystem`. The plate has a relative
# permeability of 1000, is 4 mm thick, and its surface lies at ``z = 0``.

upright(z) = CoordinateSystem([0, 0, 1], [1, 0, 0], [0, 0, z])
R, L = 5e-3, 5e-3
magnet(gap) = PermanentMagnetCylinder(upright(gap + L / 2), 1.2, R, L)
plate = SoftIronCuboid(upright(-2e-3), 1000, 4e-3, 60e-3, 60e-3; cells = (2, 30, 30));

# Iron makes no field of its own. It answers to one: `magnetize` divides the plate into cells and finds the
# magnetization of all of them together. The result is a field like any other and is added to the one of the magnet.

m = magnet(4e-3)
iron = magnetize(plate, m)
total = m + iron;

# The field lines bend into the plate and run along it, and little field is left below. The slice lies 1 mm beside the
# middle, through the centres of the cells, because the field jumps a little from cell to cell:

x = range(-18e-3, 18e-3; length = 180)
z = range(-12e-3, 16e-3; length = 141)
B = evaluateField(total, x, z; plane = :y, offset = 1e-3)
magnitude = 1e3 .* hypot.(B[1, :, :], B[2, :, :], B[3, :, :])
line(p) = (b = total[p[1] / 1e3, 1e-3, p[2] / 1e3]; Point2f(b[1], b[3]))

fig = Figure(size = (720, 500))
ax = Axis(fig[1, 1]; aspect = DataAspect(), xlabel = "x / mm", ylabel = "z / mm",
          limits = (-18, 18, -12, 16))
hm = heatmap!(ax, 1e3x, 1e3z, magnitude; colormap = MAGNITUDE, colorrange = (0, 500))
streamplot!(ax, line, -18 .. 18, -12 .. 16; color = _ -> (INK, 0.45), linewidth = 1,
            arrow_size = 7, gridsize = (24, 20), density = 0.8)
outline(x0, z0, w, h) = poly!(ax, Rect2f(x0, z0, w, h); color = :transparent,
                              strokecolor = ORANGE, strokewidth = 2.5)
outline(-5, 4, 10, 5)
outline(-18, -4, 36, 4)
text!(ax, 0, 6.5; text = "magnet", align = (:center, :center), color = :white)
text!(ax, 17.5, 0.3; text = "iron", align = (:right, :bottom), color = INK)
Colorbar(fig[1, 2], hm; label = "|B| / mT")
fig

# ## The pull
#
# `force` gives the force of an external field on a magnet or a coil. Here, the external field is the one of the iron
# alone. For a large plate with a high permeability there is an independent answer: the iron acts like a second
# magnet, the mirror image of the first one behind the surface.

gaps = [1, 1.5, 2, 3, 4, 6, 8, 10] .* 1e-3
pull = [-force(magnet(g), magnetize(plate, magnet(g)))[3] for g in gaps]
mirror = [-force(magnet(g), magnet(-g - L))[3] for g in gaps]

fig = Figure(size = (720, 380))
ax = Axis(fig[1, 1]; xlabel = "gap / mm", ylabel = "force / N", yscale = log10,
          yticks = ([0.1, 0.3, 1, 3, 10], ["0.1", "0.3", "1", "3", "10"]),
          limits = (0, 11.5, nothing, nothing), title = "The pull fades quickly with the gap")
lines!(ax, 1e3gaps, mirror; color = BLUE, label = "mirror image")
scatter!(ax, 1e3gaps, pull; color = ORANGE, markersize = 11, label = "iron plate, computed")
axislegend(ax; position = :rt, framevisible = false)
fig

# The computed force stays a little below the mirror image. One reason is that the real plate is neither endless nor
# infinitely permeable. The other is the size of the cells. This is how the force at the smallest gap, relative to the
# mirror image, changes when they get smaller:

function relativePull(cells)
  finer = SoftIronCuboid(upright(-2e-3), 1000, 4e-3, 40e-3, 40e-3; cells)
  return -force(magnet(gaps[1]), magnetize(finer, magnet(gaps[1])))[3] / mirror[1]
end
relativePull.([(1, 10, 10), (2, 20, 20), (3, 30, 30)])

# Checking the cell size in this way is part of every calculation with iron.

# ## Is the iron saturated?
#
# The model is linear. Real iron saturates at about 2 T, so this is worth a look before trusting a result. The
# largest flux density 1 mm below the surface of the plate, in tesla, for the smallest gap:

near = magnet(gaps[1]) + magnetize(plate, magnet(gaps[1]))
maximum(norm(near[x, 1e-3, -1e-3]) for x in range(-19e-3, 19e-3; length = 77))

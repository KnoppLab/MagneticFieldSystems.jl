# # Where is the magnet?
#
# A small magnet moves around in a closed box. Nobody can see it, but a few magnetic field sensors under the box can
# feel it. This is enough to tell where it is and how it is oriented, and it is how swallowed capsules are followed
# through the body. Here we do it with a grid of sixteen sensors, in the presence of the Earth's magnetic field.

using MagneticFieldSystems, CairoMakie, LinearAlgebra, Random
include(joinpath(pkgdir(MagneticFieldSystems), "docs", "examples", "style.jl"));  #hide
set_theme!(docsTheme());  #hide
CairoMakie.activate!(px_per_unit = 2);  #hide

# ## The sensors
#
# A `Magnetometer` measures the field at a point, along one direction. Ours lie in a plane, 5 cm apart, and point
# upwards. One more sensor stands aside. Every channel is the difference between a sensor of the grid and this
# reference, a **gradiometer**: what is the same everywhere, like the field of the Earth, drops out.

up(x, y) = CoordinateSystem([0, 0, 1], [0, 1, 0], [x, y, 0])
pitch = (-0.075, -0.025, 0.025, 0.075)
grid = [Magnetometer(up(x, y)) for x in pitch for y in pitch]
reference = Magnetometer(up(0.4, 0.0))

receiver = Receiver([[s, reference] for s in grid]; factors = [[1.0, -1.0] for _ in grid])
system = MagneticFieldSystem(ComposedField([grid; reference]), receiver);

# ## A measurement
#
# The magnet is a sphere of 3 mm radius. It follows a path in the shape of an eight, between 6 and 12 cm above the
# sensors, and tumbles on the way. We compute what every sensor reads in the field of the magnet and of the Earth, and
# add noise of 20 nT.

earth = HomogenousField([20e-6, 0.0, -45e-6])

function magnet(t)
  position = [0.06 * sin(2π * t), 0.05 * sin(4π * t), 0.09 + 0.03 * cos(2π * t)]
  u = normalize([0.5 * cos(6t), 0.5 * sin(6t), 1.0])
  v = normalize(cross(u, [1, 0, 0]))
  return PermanentMagnetSphere(CoordinateSystem(u, v, position), 1.2, 3e-3)
end

rng = Xoshiro(1)
function readings(magnet)
  world = magnet + earth
  r(sensor) = measure(sensor, world) + 20e-9 * randn(rng)
  return [r(s) - r(reference) for s in grid]
end

1e6 * extrema(readings(magnet(0.0)))[2]        # the largest reading in microtesla

# ## Finding it
#
# We look for six numbers: the position ``\mathbf{r}`` and the magnetic moment ``\mathbf{m}``. By reciprocity, channel
# ``c`` reads ``\mathbf{p}_c(\mathbf{r})\cdot\mathbf{m}``, where the sensitivity ``\mathbf{p}_c`` comes from
# `rxSensitivities`. Its derivatives are available too, and this is all that a least-squares fit needs. The damping
# `λ` keeps the first steps in check:

function locate(y, r, m; λ = 1e-2)
  misfit(r, m) = y - rxSensitivities(system, r)' * m
  for _ in 1:50
    P, D = rxSensitivities(system, r), rxSensitivityJacobians(system, r)
    dr = reduce(vcat, [m' * D[:, :, c] for c in eachindex(y)])
    A = [dr P']                                # derivatives by position and moment
    H = A' * A
    step = (H + λ * Diagonal(H)) \ (A' * misfit(r, m))
    rNew, mNew = r + step[1:3], m + step[4:6]
    if norm(misfit(rNew, mNew)) < norm(misfit(r, m))
      r, m, λ = rNew, mNew, λ / 10
    else
      λ *= 10
    end
    norm(step[1:3]) < 1e-7 && break
  end
  return r, m
end;

# The first search starts with a rough guess, each of the following ones at the last result:

times = range(0, 1; length = 61)[1:60]
track = let r = [0.0, 0.0, 0.1], m = [0.0, 0.0, 0.1]
  map(times) do t
    r, m = locate(readings(magnet(t)), r, m)
    (; r, m)
  end
end
truth = [magnet(t).c.t for t in times];

# ## The result

fig = Figure(size = (860, 430))
ax = Axis(fig[1, 1]; aspect = DataAspect(), limits = (-95, 95, -95, 95),
          xlabel = "x / mm", ylabel = "y / mm", title = "From above")
scatter!(ax, [1e3 .* Point2f(s.c.t[1:2]) for s in grid]; marker = :rect, markersize = 16,
         color = GRIDCOLOR, strokecolor = MUTED, strokewidth = 1)
fine = range(0, 1; length = 400)
lines!(ax, [1e3 .* Point2f(magnet(t).c.t[1:2]) for t in fine]; color = BLUE)
scatter!(ax, [1e3 .* Point2f(p.r[1:2]) for p in track]; color = ORANGE, markersize = 9,
         strokecolor = :white, strokewidth = 1)

side = Axis(fig[1, 2]; limits = (0, 1, 0, 140), xlabel = "time",
            ylabel = "height above the sensors / mm", title = "From the side")
lines!(side, fine, [1e3 * magnet(t).c.t[3] for t in fine]; color = BLUE,
       label = "true path")
scatter!(side, times, [1e3 * p.r[3] for p in track]; color = ORANGE, markersize = 9,
         strokecolor = :white, strokewidth = 1, label = "found by the sensors")
axislegend(side; position = :rb, framevisible = false)
fig

# The median and the largest error of the position, in millimetres:

errors = sort([1e3 * norm(p.r - r) for (p, r) in zip(track, truth)])
(median = errors[30], largest = errors[end])

# The size of the moment was not given to the fit. It comes out as well, compared with the true value:

(found = norm(track[1].m), truth = norm(magneticMoment(magnet(0.0))))

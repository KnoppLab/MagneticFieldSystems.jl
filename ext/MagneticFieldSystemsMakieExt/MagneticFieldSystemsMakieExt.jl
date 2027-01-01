module MagneticFieldSystemsMakieExt

using MagneticFieldSystems, Makie, LinearAlgebra, Printf

function plotcolors(i::Integer)
  plotcolors_ = [RGBf.(0/255,73/255,146/255), # blue
	  RGBf.(239/255,123/255,5/255),	# orange (dark)
	  RGBf.(138/255,189/255,36/255),	# green
	  RGBf.(178/255,34/255,41/255), # red
	  RGBf.(170/255,156/255,143/255), # mocca
	  RGBf.(87/255,87/255,86/255),	# black (text)
	  RGBf.(255/255,223/255,0/255), # yellow
	  RGBf.(104/255,195/255,205/255),# light blue
	  RGBf.(45/255,198/255,214/255), # cyan
	  RGBf.(193/255,216/255,237/255)]

  return plotcolors_[mod1(i,length(plotcolors_))]
end

function Makie.plot!(ax, cc::ComposedField; shift=[0,0,0], scale=1)
  for l=1:length(cc.fields)
    plot!(ax, cc.fields[l]; shift, scale)
  end
  return
end

function Makie.plot!(ax, coil::AbstractCoil; shift=[0,0,0], scale=1)
  wire = getGlobalWire(coil)

  x = wire.positions[1,:].*scale .+shift[1]
  y = wire.positions[2,:].*scale .+shift[2]
  z = wire.positions[3,:].*scale .+shift[3]
  lines!(ax, x, y, z, color = coil.color, linewidth = 3.0)
  # linestyle = :dotted
  return
end

const MAGNETCOLOR = (plotcolors(4), 0.7)
const IRONCOLOR = (plotcolors(5), 0.9)

function Makie.plot!(ax, cuboid::Union{PermanentMagnetCuboid,SoftIronCuboid};
                     shift=[0,0,0], scale=1,
                     color=cuboid isa SoftIronCuboid ? IRONCOLOR : MAGNETCOLOR,
                     strokecolor=:black,
                     strokewidth=1.5)
  dx, dy, dz = cuboid.length, cuboid.width, cuboid.height

  local_corners = [
    [-dx/2, -dy/2, -dz/2], # 1
    [ dx/2, -dy/2, -dz/2], # 2
    [ dx/2,  dy/2, -dz/2], # 3
    [-dx/2,  dy/2, -dz/2], # 4
    [-dx/2, -dy/2,  dz/2], # 5
    [ dx/2, -dy/2,  dz/2], # 6
    [ dx/2,  dy/2,  dz/2], # 7
    [-dx/2,  dy/2,  dz/2], # 8
  ]

  # Transform local corners to global coordinate system
  pts = [Point3f((cuboid.c.t .+ cuboid.c.R * (lc .* scale) .+ shift)...) for lc in local_corners]

  # 12 Triangles (2 per face for the 6 faces)
  tri_indices = [
    1, 2, 3,  1, 3, 4, # bottom (-z)
    5, 7, 6,  5, 8, 7, # top (+z)
    1, 6, 2,  1, 5, 6, # front (-y)
    2, 7, 3,  2, 6, 7, # right (+x)
    3, 8, 4,  3, 7, 8, # back (+y)
    4, 5, 1,  4, 8, 5  # left (-x)
  ]

  # 12 outline edges (24 endpoints)
  edges = [
    (1,2), (2,3), (3,4), (4,1), # bottom loop
    (5,6), (6,7), (7,8), (8,5), # top loop
    (1,5), (2,6), (3,7), (4,8)  # vertical pillars
  ]
  edge_pts = Point3f[]
  for (i, j) in edges
    push!(edge_pts, pts[i], pts[j])
  end

  mesh!(ax, pts, tri_indices; color=color, shading=NoShading)
  if strokewidth > 0
    linesegments!(ax, edge_pts; color=strokecolor, linewidth=strokewidth)
  end
  return
end

# Surface of revolution around the u axis of `c`: `profile` lists the points (x, ρ).
function _revolution!(ax, c, profile; shift, scale, color, shading=NoShading, n=48)
  φ = range(0, 2π; length=n + 1)
  P = [c.t .+ c.R * ([x, ρ * cos(p), ρ * sin(p)] .* scale) .+ shift for (x, ρ) in profile, p in φ]
  surface!(ax, getindex.(P, 1), getindex.(P, 2), getindex.(P, 3); color=fill(Makie.to_color(color), size(P)), shading)
  return P
end

# Opaque, because the facets of a translucent surface show through each other.
function Makie.plot!(ax, m::PermanentMagnetSphere; shift=[0,0,0], scale=1, color=plotcolors(4))
  _revolution!(ax, m.c, [(m.radius * cos(t), m.radius * sin(t)) for t in range(0, π; length=25)]; shift, scale, color, shading=Makie.automatic)
  return
end

function Makie.plot!(ax, m::PermanentMagnetCylinder; shift=[0,0,0], scale=1, color=plotcolors(4),
                     strokecolor=:black, strokewidth=1.5)
  h, a, b = m.length / 2, m.innerRadius, m.radius
  P = _revolution!(ax, m.c, [(-h, a), (-h, b), (h, b), (h, a), (-h, a)]; shift, scale, color)
  if strokewidth > 0
    for k in (a > 0 ? (1:4) : (2:3))
      lines!(ax, [Point3f(p...) for p in P[k, :]]; color=strokecolor, linewidth=strokewidth)
    end
  end
  return
end

# Flat triangles with corners of their own, a little darker the more they face down, and lines where the surface bends by more than 30°.
function Makie.plot!(ax, m::PermanentMagnetMesh; shift=[0,0,0], scale=1, color=plotcolors(4),
                     strokecolor=:black, strokewidth=1.5)
  P = [Point3f((m.c.t .+ m.c.R * (v .* scale) .+ shift)...) for v in m.vertices]
  base = Makie.to_color(color)
  function shade(f)
    a, b, c = P[f]
    N = cross(b - a, c - a)
    s = iszero(N) ? 1.0 : 0.8 + 0.2 * dot(normalize(N), normalize(Vec3f(0.3, 0.5, 0.8)))
    return RGBAf(s * base.r, s * base.g, s * base.b, base.alpha)
  end
  mesh!(ax, [P[i] for f in m.faces for i in f], collect(1:3length(m.faces));
        color=[shade(f) for f in m.faces for _ in 1:3], shading=NoShading)
  if strokewidth > 0
    normals = Dict{Tuple{Int,Int},Vector{SVector{3,Float64}}}()
    for f in m.faces
      a, b, c = m.vertices[f]
      N = cross(b - a, c - a)
      iszero(N) && continue
      for (i, j) in ((f[1], f[2]), (f[2], f[3]), (f[3], f[1]))
        push!(get!(normals, minmax(i, j), SVector{3,Float64}[]), normalize(N))
      end
    end
    bends(n) = any(k -> dot(n[1], k) < cosd(30), n)
    linesegments!(ax, [P[i] for (e, n) in normals if bends(n) for i in e]; color=strokecolor, linewidth=strokewidth)
  end
  return
end

# A magnetometer is a dot with a line along its sensitive axis, `size` metres long.
function Makie.plot!(ax, s::Magnetometer; shift=[0,0,0], scale=1, color=plotcolors(1), size=0.01)
  p = s.c.t .* 1.0 .+ shift
  q = p .+ s.c.R[:, 1] .* (size * scale)
  lines!(ax, [Point3f(p...), Point3f(q...)]; color, linewidth=3)
  scatter!(ax, [Point3f(p...)]; color, markersize=12)
  return
end

# Fallback for general AbstractField elements
function Makie.plot!(ax, field::AbstractField; shift=[0,0,0], scale=1)
  # Default no-op for generic/virtual fields (e.g., HomogenousField, GradientField)
  return
end

function Makie.plot!(ax, system::MagneticFieldSystem)
  plot!(ax, system.generators)
  return
end

function Makie.plot(fig::Figure, obj::Union{MagneticFieldSystem,ComposedField,AbstractCoil,AbstractPermanentMagnet,SoftIronCuboid}; 
                    title="Magnetic System", kargs...)

  bbox = BoundingBox(obj)
  bbmin = minimum(bbox)
  bbmax = maximum(bbox)
  limits = (bbmin[1], bbmax[1], bbmin[2], bbmax[2], bbmin[3], bbmax[3])

  ax = Axis3(fig[1,1], xlabel="x / m", ylabel="y / m", zlabel="z / m",
                 aspect=:data, protrusions = (50, 30, 30, 30); title, limits)

  plot!(ax, obj; kargs...)
  return ax
end

function Makie.plot(obj::Union{MagneticFieldSystem,ComposedField,AbstractCoil,AbstractPermanentMagnet,SoftIronCuboid}; 
               size=(800,500), kargs...)
  fig = Figure(;size)
  plot(fig, obj; kargs...)
  return fig
end

function Makie.plot!(ax, c::CoordinateSystem; scale=1.0)
  centerP = Point3f(c.t...)
  factor = 0.01 * scale 

  # prepare origins and directions for plotting
  origins = [centerP, centerP, centerP]
  directions = [
      Vec3f(c.R[:,1]...) * factor, 
      Vec3f(c.R[:,2]...) * factor, 
      Vec3f(c.R[:,3]...) * factor  
  ]
  # u -> green, v -> blue, w -> yellow
  cols = [plotcolors(3), plotcolors(1), plotcolors(7)]
  # plot 3D arrows 
  pl = arrows3d!(ax, origins, directions;
    shaftradius = factor * 0.1,        
    shaftlength = factor * 0.7,                
    color = cols,
    tiplength = factor * 0.3,     
    tipradius = factor * 0.2,                  
  )
  return pl
end

include("FieldPlot.jl")
include("MagneticFieldViewer.jl")
  
end
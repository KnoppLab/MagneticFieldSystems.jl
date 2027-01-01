export SoftIronCuboid, IronResponse, magnetize

"""
    SoftIronCuboid([name,] c, μr, length, width, height; cells = nothing)

Cuboid of a linear soft magnetic material with the relative permeability `μr`, placed like a
[`PermanentMagnetCuboid`](@ref). It generates no field of its own: [`magnetize`](@ref) computes its
response to a field. `cells` is the number of cells along the three edges; by default, about 500
nearly cubic cells are used.

The material neither saturates nor remembers. Check that `B` in the iron stays well below its
saturation (about 2 T for iron, 0.3 T to 0.5 T for ferrites).
"""
struct SoftIronCuboid <: AbstractField
  name::String
  c::CoordinateSystem
  μr::Float64
  length::Float64
  width::Float64
  height::Float64
  cells::NTuple{3,Int}
  function SoftIronCuboid(name::Union{String,Nothing}, c::CoordinateSystem, μr, length, width, height; cells = nothing)
    μr > 1 || throw(ArgumentError("μr must be larger than 1"))
    if isnothing(cells)
      edge = cbrt(length * width * height / 500)
      cells = max.(1, round.(Int, (length, width, height) ./ edge))
    end
    new(newFieldName(SoftIronCuboid, name), c, μr, length, width, height, Tuple(cells))
  end
end

SoftIronCuboid(c::CoordinateSystem, args...; kargs...) = SoftIronCuboid(nothing, c, args...; kargs...)

Base.getindex(::SoftIronCuboid, pos::AbstractVector) = zero(SVector{3,float(eltype(pos))})

BoundingBox(m::SoftIronCuboid) = _rotatedBox(m.c, (m.length, m.width, m.height))

function toDict(m::SoftIronCuboid)
  params = invoke(toDict, Tuple{AbstractField}, m)
  merge!(params, Dict{String,Any}("type" => "SoftIronCuboid", "name" => m.name, "permeability" => m.μr,
         "length" => m.length, "width" => m.width, "height" => m.height, "cells" => collect(m.cells)))
  return params
end

SoftIronCuboid(p::Dict) = SoftIronCuboid(p["name"], CoordinateSystem(p), p["permeability"], p["length"], p["width"],
                                         p["height"]; cells = get(p, "cells", nothing))

_size(m::SoftIronCuboid) = SVector(m.length, m.width, m.height)
_halfCell(m::SoftIronCuboid) = _size(m) ./ (2 .* SVector(m.cells))
# Centre of the cell (i, j, k) in the axes of the cuboid
_cellCentre(m::SoftIronCuboid, i, j, k) = -_size(m) / 2 + (2 .* SVector(i, j, k) .- 1) .* _halfCell(m)

"""
Field of magnetized iron, the result of [`magnetize`](@ref). It is the response alone; add it to the
field that caused it.
"""
struct IronResponse <: AbstractField
  pieces::Vector{SoftIronCuboid}
  J::Vector{Array{SVector{3,Float64},3}}     # polarization of the cells in the axes of their piece [T]
end

function Base.getindex(f::IronResponse, pos::AbstractVector)
  p = SVector{3}(pos)
  T = float(eltype(p))
  # A point inside the iron belongs to exactly one cell. On a face between cells it is moved into that cell by a
  # billionth of the cell size, so that the sum over all cells and the polarization refer to the same side.
  Jinside = zero(SVector{3,T})
  for (m, J) in zip(f.pieces, f.J)
    r = inv(m.c)(p)
    all(abs.(r) .< _size(m) / 2) || continue
    h = _halfCell(m)
    n = clamp.(floor.(Int, (r + _size(m) / 2) ./ 2h) .+ 1, 1, SVector(m.cells))
    centre = _cellCentre(m, n...)
    Jinside = m.c.R * J[n...] * one(T)
    p = m.c(clamp.(r, centre - (1 - 1e-9) * h, centre + (1 - 1e-9) * h))
    break
  end
  B = Jinside
  for (m, J) in zip(f.pieces, f.J)
    r, h = inv(m.c)(p), _halfCell(m)
    H = zero(SVector{3,T})
    for n in CartesianIndices(J)
      H += cuboidTensor(r - _cellCentre(m, n[1], n[2], n[3]), h) * J[n]
    end
    B += m.c.R * H
  end
  return B
end

BoundingBox(f::IronResponse) = BoundingBox(BoundingBox.(f.pieces))

magneticMoment(f::IronResponse) = sum(m.c.R * sum(J) * 8prod(_halfCell(m)) / μ₀ for (m, J) in zip(f.pieces, f.J))

# Mean of `f` over a box with the half edges h around the origin, by Gauss quadrature
function _boxMean(f, h, nodes)
  return sum(f(h .* SVector(x, y, z)) * (u * v * w / 8) for (x, u) in nodes, (y, v) in nodes, (z, w) in nodes)
end

# Tensor of a cell, averaged over another one that is displaced by r. Far away, the centre is enough.
function _meanTensor(r, hSource, hTarget, Rrel, nodes)
  norm(r) > 8 * max(maximum(hSource), maximum(hTarget)) && return cuboidTensor(r, hSource)
  return _boxMean(q -> cuboidTensor(r + Rrel * q, hSource), hTarget, nodes)
end

"""
    magnetize(iron, source) -> IronResponse

Response of soft iron, one [`SoftIronCuboid`](@ref) or a vector of them, to the field `source`. The
total field is `source + magnetize(iron, source)`.

Every piece is divided into cuboid cells of uniform magnetization, and the magnetizations of all
cells are solved for together (method of moments), so that the cells and pieces act on each other.
The material law holds for the mean field of every cell. The memory needed grows with the square of
the number of cells; the error decreases with their size and is largest at edges. Repeat with more
cells to see how large it is.
"""
magnetize(iron::SoftIronCuboid, source::AbstractField) = magnetize([iron], source)

function magnetize(irons::AbstractVector{SoftIronCuboid}, source::AbstractField)
  nodes = collect(zip(_gaussLegendre(4)...))
  offsets = cumsum([0; [prod(m.cells) for m in irons]])
  N = offsets[end]
  A = Matrix{Float64}(undef, 3N, 3N)
  b = Vector{Float64}(undef, 3N)
  block(k) = 3k-2:3k
  # Unknowns: polarizations J of the cells in the axes of their piece. In every cell, with the mean taken over
  # the cell, J/χ = ⟨μ₀H⟩ = ⟨B_source⟩ + ∑ ⟨T⟩ J, where T is the field of the surface charges of a cell.
  # Means instead of values at the centres: at high permeability, the latter leave closed loops of
  # magnetization undetermined, which then show up as layers of alternating strength.
  for (s, ms) in enumerate(irons)
    cs, hs = CartesianIndices(ms.cells), _halfCell(ms)
    # Within a piece, the coupling depends only on the distance of the cells; mirroring changes signs.
    table = Array{SMatrix{3,3,Float64,9},3}(undef, ms.cells)
    Threads.@threads for d in cs
      table[d] = _meanTensor(2 .* SVector(Tuple(d) .- 1) .* hs, hs, hs, one(SMatrix{3,3,Float64}), nodes)
    end
    for (t, mt) in enumerate(irons)
      ct, ht = CartesianIndices(mt.cells), _halfCell(mt)
      Rrel = SMatrix{3,3,Float64}(transpose(ms.c.R) * mt.c.R)
      Threads.@threads for q in 1:length(cs)
        for a in 1:length(ct)
          T = if s == t
            d = Tuple(ct[a] - cs[q])
            σ = SVector(map(x -> x < 0 ? -1.0 : 1.0, d))
            (σ * σ') .* table[(abs.(d) .+ 1)...]
          else
            r = inv(ms.c)(mt.c(_cellCentre(mt, Tuple(ct[a])...))) - _cellCentre(ms, Tuple(cs[q])...)
            transpose(Rrel) * _meanTensor(r, hs, ht, Rrel, nodes)
          end
          A[block(offsets[t] + a), block(offsets[s] + q)] .= s == t && a == q ? I / (ms.μr - 1) - T : -T
        end
      end
    end
    Threads.@threads for q in 1:length(cs)
      centre = _cellCentre(ms, Tuple(cs[q])...)
      B = _boxMean(p -> SVector{3,Float64}(source[ms.c(centre + p)]), hs, nodes)
      b[block(offsets[s] + q)] .= transpose(ms.c.R) * B
    end
  end
  x = lu!(A) \ b
  J = [[SVector{3}(x[block(offsets[s] + q)]) for q in LinearIndices(m.cells)] for (s, m) in enumerate(irons)]
  return IronResponse(collect(irons), J)
end

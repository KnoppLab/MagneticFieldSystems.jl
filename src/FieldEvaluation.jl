export evaluateField, evaluateField!, evaluateSensitivities, evaluateSensitivities!, evaluateFieldFromSensitivities!

"""
    evaluateField(field::AbstractField, x::AbstractVector, y::AbstractVector, z::AbstractVector) -> Array{Float64, 4}

Computes the 3D magnetic field `B` over the Cartesian grid defined by `x`, `y`, and `z`.
Returns an Array of dimensions `(3, length(x), length(y), length(z))`.
The computation is multi-threaded across grid points.
"""
function evaluateField(field::AbstractField, x::AbstractVector, y::AbstractVector, z::AbstractVector)
  B = Array{Float64, 4}(undef, 3, length(x), length(y), length(z))
  evaluateField!(B, field, x, y, z)
  return B
end

"""
    evaluateField!(B::AbstractArray{<:Real, 4}, field::AbstractField, x::AbstractVector, y::AbstractVector, z::AbstractVector; progress_callback=nothing)

In-place multi-threaded calculation of the 3D magnetic field `B` of size `(3, length(x), length(y), length(z))`.
"""
function evaluateField!(B::AbstractArray{<:Real, 4}, field::AbstractField, x::AbstractVector, y::AbstractVector, z::AbstractVector; progress_callback=nothing)
  nx, ny, nz = length(x), length(y), length(z)
  @assert size(B, 1) == 3 && size(B, 2) == nx && size(B, 3) == ny && size(B, 4) == nz "Array dimensions mismatch"

  total_work = ny * nz
  completed_work = Threads.Atomic{Int}(0)
  update_interval = max(1, total_work ÷ 50)

  Threads.@threads :dynamic for idx in 1:total_work
    iz = (idx - 1) ÷ ny + 1
    iy = (idx - 1) % ny + 1

    @inbounds z_val = z[iz]
    @inbounds y_val = y[iy]
    for ix in 1:nx
      @inbounds x_val = x[ix]
      b = field[SVector{3, Float64}(x_val, y_val, z_val)]
      @inbounds B[1, ix, iy, iz] = b[1]
      @inbounds B[2, ix, iy, iz] = b[2]
      @inbounds B[3, ix, iy, iz] = b[3]
    end

    c_done = Threads.atomic_add!(completed_work, 1) + 1
    if !isnothing(progress_callback) && (c_done % update_interval == 0 || c_done == total_work)
      progress_callback(c_done / total_work)
    end
  end
  return B
end

"""
    evaluateField(fs::MagneticFieldSystem, x::AbstractVector, y::AbstractVector, z::AbstractVector; currents=fs.source.currents, progress_callback=nothing) -> Array{Float64, 4}

Computes the 3D magnetic field of a `MagneticFieldSystem`: its channels with the specified `currents`, plus its
magnets and ideal fields.
"""
function evaluateField(fs::MagneticFieldSystem, x::AbstractVector, y::AbstractVector, z::AbstractVector; currents=fs.source.currents, progress_callback=nothing)
  B = Array{Float64, 4}(undef, 3, length(x), length(y), length(z))
  evaluateField!(B, fs, x, y, z; currents=currents, progress_callback=progress_callback)
  return B
end

function evaluateField!(B::AbstractArray{<:Real, 4}, fs::MagneticFieldSystem, x::AbstractVector, y::AbstractVector, z::AbstractVector; currents=fs.source.currents, progress_callback=nothing)
  if length(fs.source) > 0 && !all(isempty, fs.source.connectedCoils)
    # Evaluate sensitivities and combine with currents
    S = evaluateSensitivities(fs.source, x, y, z; progress_callback=progress_callback)
    evaluateFieldFromSensitivities!(B, S, currents)
    static = staticField(fs)
    isempty(static.fields) || (B .+= evaluateField(static, x, y, z))
  else
    evaluateField!(B, fs.generators, x, y, z; progress_callback=progress_callback)
  end
  return B
end

"""
    evaluateSensitivities(c::CurrentSource, x::AbstractVector, y::AbstractVector, z::AbstractVector; progress_callback=nothing) -> Array{Float64, 5}

Computes the sensitivities for all channels in `CurrentSource` on the grid.
Returns an Array of dimensions `(3, length(c), length(x), length(y), length(z))`.
"""
function evaluateSensitivities(c::CurrentSource, x::AbstractVector, y::AbstractVector, z::AbstractVector; progress_callback=nothing)
  nChannels = length(c)
  S = Array{Float64, 5}(undef, 3, nChannels, length(x), length(y), length(z))
  evaluateSensitivities!(S, c, x, y, z; progress_callback=progress_callback)
  return S
end

"""
    evaluateSensitivities!(S::AbstractArray{<:Real, 5}, c::CurrentSource, x::AbstractVector, y::AbstractVector, z::AbstractVector; progress_callback=nothing)

In-place multi-threaded calculation of sensitivities for each channel in `CurrentSource`.
"""
function evaluateSensitivities!(S::AbstractArray{<:Real, 5}, c::CurrentSource, x::AbstractVector, y::AbstractVector, z::AbstractVector; progress_callback=nothing)
  nx, ny, nz = length(x), length(y), length(z)
  nChannels = length(c)
  @assert size(S) == (3, nChannels, nx, ny, nz) "Sensitivity array dimensions mismatch"

  fill!(S, 0.0)
  total_work = ny * nz
  completed_work = Threads.Atomic{Int}(0)
  # Report progress in regular granular steps to avoid UI lockup
  update_interval = max(1, total_work ÷ 50)

  # Pre-extract wires for all coils to avoid rebuilding DiscreteWire in every grid evaluation
  channel_wires = [
    [coil isa AbstractCoil ? getWire(coil) : nothing for coil in c.connectedCoils[ch]]
    for ch in 1:nChannels
  ]

  # Parallelize across y and z slices for fine-grained progress and maximal multi-core throughput
  Threads.@threads :dynamic for idx in 1:total_work
    iz = (idx - 1) ÷ ny + 1
    iy = (idx - 1) % ny + 1

    @inbounds z_val = z[iz]
    @inbounds y_val = y[iy]

    for ix in 1:nx
      @inbounds x_val = x[ix]
      pos = SVector{3, Float64}(x_val, y_val, z_val)
      for ch in 1:nChannels
        coils = c.connectedCoils[ch]
        factors = c.factors[ch]
        wires = channel_wires[ch]
        for l in 1:length(coils)
          coil = coils[l]
          factor = factors[l]
          wire = wires[l]
          s = if coil isa AbstractCoil && !isnothing(wire)
            sensitivity(coil, pos, wire) * factor
          else
            sensitivity(coil, pos) * factor
          end
          @inbounds S[1, ch, ix, iy, iz] += s[1]
          @inbounds S[2, ch, ix, iy, iz] += s[2]
          @inbounds S[3, ch, ix, iy, iz] += s[3]
        end
      end
    end

    c_done = Threads.atomic_add!(completed_work, 1) + 1
    if !isnothing(progress_callback) && (c_done % update_interval == 0 || c_done == total_work)
      progress_callback(c_done / total_work)
    end
  end
  return S
end

"""
    evaluateSensitivities(receiver::Receiver, x::AbstractVector, y::AbstractVector, z::AbstractVector) -> Array{Float64, 5}
"""
function evaluateSensitivities(receiver::Receiver, x::AbstractVector, y::AbstractVector, z::AbstractVector)
  nChannels = length(receiver)
  S = Array{Float64, 5}(undef, 3, nChannels, length(x), length(y), length(z))
  evaluateSensitivities!(S, receiver, x, y, z)
  return S
end

function evaluateSensitivities!(S::AbstractArray{<:Real, 5}, receiver::Receiver, x::AbstractVector, y::AbstractVector, z::AbstractVector)
  nx, ny, nz = length(x), length(y), length(z)
  nChannels = length(receiver)
  @assert size(S) == (3, nChannels, nx, ny, nz) "Sensitivity array dimensions mismatch"

  fill!(S, 0.0)

  channel_wires = [
    [coil isa AbstractCoil ? getWire(coil) : nothing for coil in receiver.sensors[ch]]
    for ch in 1:nChannels
  ]

  Threads.@threads for iz in 1:nz
    @inbounds z_val = z[iz]
    for iy in 1:ny
      @inbounds y_val = y[iy]
      for ix in 1:nx
        @inbounds x_val = x[ix]
        pos = SVector{3, Float64}(x_val, y_val, z_val)
        for ch in 1:nChannels
          coils = receiver.sensors[ch]
          factors = receiver.factors[ch]
          wires = channel_wires[ch]
          for l in 1:length(coils)
            coil = coils[l]
            factor = factors[l]
            wire = wires[l]
            s = if coil isa AbstractCoil && !isnothing(wire)
              sensitivity(coil, pos, wire) * factor
            else
              sensitivity(coil, pos) * factor
            end
            @inbounds S[1, ch, ix, iy, iz] += s[1]
            @inbounds S[2, ch, ix, iy, iz] += s[2]
            @inbounds S[3, ch, ix, iy, iz] += s[3]
          end
        end
      end
    end
  end
  return S
end

"""
    evaluateField(field::AbstractField, u::AbstractVector, v::AbstractVector; plane=:z, offset=0.0) -> Array{Float64, 3}
    evaluateField(fs::MagneticFieldSystem, u::AbstractVector, v::AbstractVector; plane=:z, offset=0.0, currents=fs.source.currents) -> Array{Float64, 3}

Computes the 2D magnetic field `B` on a planar slice defined by `plane` (:x, :y, or :z)
at position `offset` along the remaining axis. The `(u, v)` coordinates span the plane:
- `plane=:x` → YZ-plane (u→y, v→z, offset→x)
- `plane=:y` → XZ-plane (u→x, v→z, offset→y)
- `plane=:z` → XY-plane (u→x, v→y, offset→z) (default)

Returns an Array of dimensions `(3, length(u), length(v))`.
The slice is computed by embedding into a 3D grid with a singleton dimension and delegating
to the multi-threaded 3D `evaluateField!`.
"""
function evaluateField(field::Union{AbstractField, MagneticFieldSystem}, u::AbstractVector, v::AbstractVector; plane::Symbol=:z, offset::Real=0.0, kws...)
  local singleton_dim::Int
  if plane === :x
    x, y, z = [Float64(offset)], collect(Float64, u), collect(Float64, v)
    singleton_dim = 2
  elseif plane === :y
    x, y, z = collect(Float64, u), [Float64(offset)], collect(Float64, v)
    singleton_dim = 3
  elseif plane === :z
    x, y, z = collect(Float64, u), collect(Float64, v), [Float64(offset)]
    singleton_dim = 4
  else
    error("plane must be one of :x, :y, :z (got $plane)")
  end

  B3d = Array{Float64, 4}(undef, 3, length(x), length(y), length(z))
  evaluateField!(B3d, field, x, y, z; kws...)
  return dropdims(B3d, dims=singleton_dim)  # squeezes the singleton → (3, nu, nv)
end

"""
    evaluateFieldFromSensitivities!(B::AbstractArray{<:Real, 4}, S::AbstractArray{<:Real, 5}, currents::AbstractVector)

Rapidly combines precalculated sensitivities `S` with new channel `currents` (instantaneous < 1ms update).
"""
function evaluateFieldFromSensitivities!(B::AbstractArray{<:Real, 4}, S::AbstractArray{<:Real, 5}, currents::AbstractVector)
  nChannels, nx, ny, nz = size(S, 2), size(S, 3), size(S, 4), size(S, 5)
  @assert size(B) == (3, nx, ny, nz) "B array dimensions mismatch"
  @assert length(currents) == nChannels "Number of currents must match number of channels in sensitivities"

  Threads.@threads for iz in 1:nz
    for iy in 1:ny
      for ix in 1:nx
        bx = 0.0
        by = 0.0
        bz = 0.0
        for ch in 1:nChannels
          @inbounds I_ch = currents[ch]
          @inbounds bx += S[1, ch, ix, iy, iz] * I_ch
          @inbounds by += S[2, ch, ix, iy, iz] * I_ch
          @inbounds bz += S[3, ch, ix, iy, iz] * I_ch
        end
        @inbounds B[1, ix, iy, iz] = bx
        @inbounds B[2, ix, iy, iz] = by
        @inbounds B[3, ix, iy, iz] = bz
      end
    end
  end
  return B
end

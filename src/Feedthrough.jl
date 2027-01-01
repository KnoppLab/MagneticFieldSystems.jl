export AbstractFeedthrough, MutualInductanceFeedthrough, SampledFeedthrough, mutualInductances

"""
Direct coupling from the currents of the source channels to the voltages induced in the RX
channels, without a magnetic sample. `response(ft, f)` returns the complex matrix H(f) [V/A]
of size nRx × nSource: a source current Re(Î e^{2πift}) induces Re(H(f) Î e^{2πift}) at the
sensor output (for magnetometers the flux density [T/A]), before the RX transfer function.
"""
abstract type AbstractFeedthrough end

"""
    MutualInductanceFeedthrough(receiver, source)
    MutualInductanceFeedthrough(M, fluxChange = trues(size(M, 1)))

Feedthrough from the geometry, see [`mutualInductances`](@ref). For a channel of coils, `M[c, d]` [H]
is the mutual inductance of RX channel `c` and source channel `d`: u = −M dI/dt, H(f) = −2πi f M.
For a channel of magnetometers, marked by `fluxChange[c] = false`, `M[c, d]` [T/A] is the reading per
ampere: H(f) = M.
"""
struct MutualInductanceFeedthrough <: AbstractFeedthrough
  M::Matrix{Float64}
  fluxChange::Vector{Bool}
  function MutualInductanceFeedthrough(M, fluxChange = trues(size(M, 1)))
    length(fluxChange) == size(M, 1) || throw(ArgumentError("fluxChange needs one entry per RX channel"))
    new(M, fluxChange)
  end
end

response(ft::MutualInductanceFeedthrough, f::Real) = ifelse.(ft.fluxChange, -2π * im * f, 1.0 + 0.0im) .* ft.M

"""
    SampledFeedthrough(freq, H)

Measured feedthrough: `H[c, d, k]` [V/A] at frequency `freq[k]` (ascending), interpolated
linearly in real and imaginary part and held constant outside the range.
"""
struct SampledFeedthrough <: AbstractFeedthrough
  freq::Vector{Float64}
  H::Array{ComplexF64,3}
  function SampledFeedthrough(freq, H)
    issorted(freq) || throw(ArgumentError("frequencies must be ascending"))
    size(H, 3) == length(freq) || throw(ArgumentError("H must have one slice per frequency"))
    new(collect(Float64, freq), Array{ComplexF64,3}(H))
  end
end

function response(ft::SampledFeedthrough, f::Real)
  fr = ft.freq
  f ≤ fr[1] && return ft.H[:, :, 1]
  f ≥ fr[end] && return ft.H[:, :, end]
  k = searchsortedlast(fr, f)
  α = (f - fr[k]) / (fr[k+1] - fr[k])
  return (1 - α) .* ft.H[:, :, k] .+ α .* ft.H[:, :, k+1]
end

Base.:(==)(a::MutualInductanceFeedthrough, b::MutualInductanceFeedthrough) = a.M == b.M && a.fluxChange == b.fluxChange
Base.:(==)(a::SampledFeedthrough, b::SampledFeedthrough) = a.freq == b.freq && a.H == b.H

"""
    mutualInductances(receiver, source) -> Matrix (nRx × nSource)

Coupling of source and receive channels from the geometry, summed over the coils and sensors with
their channel factors: mutual inductances [H] for channels of coils, flux density per ampere [T/A]
for channels of magnetometers.
"""
function mutualInductances(rx::Receiver, tx::CurrentSource)
  M = zeros(length(rx), length(tx))
  for c in 1:length(rx), d in 1:length(tx)
    for (a, fa) in zip(rx.sensors[c], rx.factors[c]), (b, fb) in zip(tx.connectedCoils[d], tx.factors[d])
      M[c, d] += fa * fb * _coupling(a, b)
    end
  end
  return M
end

_coupling(a::AbstractCoil, b::AbstractCoil) = mutualInductance(a, b)
_coupling(a::Magnetometer, b::AbstractCoil) = dot(_sensorAxis(a), sensitivity(b, a.c.t))

MutualInductanceFeedthrough(rx::Receiver, tx::CurrentSource) =
  MutualInductanceFeedthrough(mutualInductances(rx, tx), measuresFluxChange(rx))

function toDict(ft::MutualInductanceFeedthrough)
  Dict{String,Any}("type" => "MutualInductance", "size" => collect(size(ft.M)), "M" => vec(ft.M), "fluxChange" => ft.fluxChange)
end

function toDict(ft::SampledFeedthrough)
  Dict{String,Any}("type" => "Sampled", "size" => collect(size(ft.H)), "freq" => ft.freq,
                   "re" => vec(real.(ft.H)), "im" => vec(imag.(ft.H)))
end

function Feedthrough(params::Dict)
  sz = Tuple(Int.(params["size"]))
  if params["type"] == "MutualInductance"
    return MutualInductanceFeedthrough(reshape(Float64.(params["M"]), sz), get(params, "fluxChange", trues(sz[1])))
  elseif params["type"] == "Sampled"
    return SampledFeedthrough(Float64.(params["freq"]), reshape(complex.(Float64.(params["re"]), Float64.(params["im"])), sz))
  end
  error("unknown feedthrough type $(params["type"])")
end

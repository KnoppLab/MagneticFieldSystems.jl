export AbstractFeedthrough, MutualInductanceFeedthrough, SampledFeedthrough, mutualInductances

"""
Direct coupling from the currents of the source channels to the voltages induced in the RX
channels, without a magnetic sample. `response(ft, f)` returns the complex matrix H(f) [V/A]
of size nRx × nSource: a source current Re(Î e^{2πift}) induces Re(H(f) Î e^{2πift}) at the
RX coil terminals, before the RX transfer function.
"""
abstract type AbstractFeedthrough end

"""
    MutualInductanceFeedthrough(M)

Feedthrough by mutual inductances `M[c, d]` [H] between RX channel `c` and source channel `d`:
u = −M dI/dt, H(f) = −2πi f M.
"""
struct MutualInductanceFeedthrough <: AbstractFeedthrough
  M::Matrix{Float64}
end

response(ft::MutualInductanceFeedthrough, f::Real) = (-2π * im * f) .* ft.M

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

Base.:(==)(a::MutualInductanceFeedthrough, b::MutualInductanceFeedthrough) = a.M == b.M
Base.:(==)(a::SampledFeedthrough, b::SampledFeedthrough) = a.freq == b.freq && a.H == b.H

"""
    mutualInductances(receiver, source) -> Matrix (nRx × nSource) [H]

Mutual inductances between RX and source channels from the coil geometry:
M[c, d] = Σ fₐ f_b M_ab over the coils a of RX channel c and b of source channel d with their
channel factors.
"""
function mutualInductances(rx::InductiveReceiver, tx::CurrentSource)
  M = zeros(length(rx), length(tx))
  for c in 1:length(rx), d in 1:length(tx)
    for (a, fa) in zip(rx.connectedCoils[c], rx.factors[c]), (b, fb) in zip(tx.connectedCoils[d], tx.factors[d])
      M[c, d] += fa * fb * mutualInductance(a, b)
    end
  end
  return M
end

function toDict(ft::MutualInductanceFeedthrough)
  Dict{String,Any}("type" => "MutualInductance", "size" => collect(size(ft.M)), "M" => vec(ft.M))
end

function toDict(ft::SampledFeedthrough)
  Dict{String,Any}("type" => "Sampled", "size" => collect(size(ft.H)), "freq" => ft.freq,
                   "re" => vec(real.(ft.H)), "im" => vec(imag.(ft.H)))
end

function Feedthrough(params::Dict)
  sz = Tuple(Int.(params["size"]))
  if params["type"] == "MutualInductance"
    return MutualInductanceFeedthrough(reshape(Float64.(params["M"]), sz))
  elseif params["type"] == "Sampled"
    return SampledFeedthrough(Float64.(params["freq"]), reshape(complex.(Float64.(params["re"]), Float64.(params["im"])), sz))
  end
  error("unknown feedthrough type $(params["type"])")
end

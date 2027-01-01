export evaluateInductanceMatrix, evaluateInductanceMatrix!

"""
    evaluateInductanceMatrix(coils::Vector{<:AbstractCoil}; progress_callback=nothing) -> Matrix{Float64}

Computes the inductance / mutual inductance matrix `M` of size `(N, N)` for a list of coils.
Diagonal elements `M[i, i]` represent self-inductances `L_i`, off-diagonals `M[i, j]` represent mutual inductances `M_ij`.
Multi-threaded and symmetric (`M[i, j] == M[j, i]`).
"""
function evaluateInductanceMatrix(coils::Vector{<:AbstractCoil}; progress_callback=nothing)
  N = length(coils)
  M = zeros(Float64, N, N)
  evaluateInductanceMatrix!(M, coils; progress_callback=progress_callback)
  return M
end

function evaluateInductanceMatrix(sys::MagneticFieldSystem; progress_callback=nothing)
  coils = AbstractCoil[f for f in sys.generators.fields if f isa AbstractCoil]
  return evaluateInductanceMatrix(coils; progress_callback=progress_callback)
end

function evaluateInductanceMatrix!(M::Matrix{Float64}, coils::Vector{<:AbstractCoil}; progress_callback=nothing)
  N = length(coils)
  @assert size(M) == (N, N) "Matrix dimensions mismatch"

  # Pairs (i, j) with i <= j
  pairs = Tuple{Int, Int}[]
  for i in 1:N
    for j in i:N
      push!(pairs, (i, j))
    end
  end

  total_pairs = length(pairs)
  completed = Threads.Atomic{Int}(0)

  Threads.@threads for p in pairs
    i, j = p
    val = mutualInductance(coils[i], coils[j])
    M[i, j] = val
    M[j, i] = val

    c = Threads.atomic_add!(completed, 1) + 1
    if !isnothing(progress_callback)
      progress_callback(c / total_pairs)
    end
  end

  return M
end

using FibonacciChain, LinearAlgebra, Random

# Real open-boundary MPS for the periodic OBF circuit. Each tensor is
# (left bond, spin, right bond). The orthogonality center is tracked explicitly.
_obf_left(A) = reshape(A, :, size(A, 3))
_obf_right(A) = reshape(A, size(A, 1), :)

function _obf_move!(A, from, to)
    for i in from:to-1
        F = qr(_obf_left(A[i]))
        A[i] = reshape(Matrix(F.Q), size(A[i], 1), 2, :)
        A[i+1] = reshape(F.R * _obf_right(A[i+1]), :, 2, size(A[i+1], 3))
    end
    for i in from:-1:to+1
        F = qr(transpose(_obf_right(A[i])))
        A[i] = reshape(copy(transpose(Matrix(F.Q))), :, 2, size(A[i], 3))
        A[i-1] = reshape(_obf_left(A[i-1]) * transpose(F.R), size(A[i-1], 1), 2, :)
    end
    return to
end

# Eigenvalues are ascending. Apply the cap first and count its discarded
# weight against the relative cutoff, as in the ITensor truncation rule.
function _obf_basis(ρ, cap, cutoff)
    vals, vecs = LinearAlgebra.LAPACK.syevd!('V', 'U', ρ)
    n = length(vals)
    dropped = max(0, n - cap)
    budget = cutoff * sum(x -> max(x, 0.0), vals)
    for i in 1:dropped
        budget -= max(vals[i], 0.0)
    end
    while dropped < n-1 && max(vals[dropped+1], 0.0) <= budget
        dropped += 1
        budget -= max(vals[dropped], 0.0)
    end
    return vecs[:, n:-1:dropped+1]
end

# A contiguous gate has at most eight spin configurations. The Pauli word
# permutes them with a sign, without touching either external bond.
function _obf_local(A, i, word, c, a, config)
    last = i + length(String(word)) - 1
    d = size(A[i], 1)
    block = A[i]
    for j in i+1:last
        block = reshape(_obf_left(block) * _obf_right(A[j]), d, :, size(A[j], 3))
    end
    out = similar(block)
    flip = word in (:X, :XZZ) ? 1 : word == :ZZX ? 4 : 0
    zmask = word == :X ? 0 : word == :XZZ ? 6 : 3
    @inbounds for r in axes(block, 3), s in 0:size(block, 2)-1
        coeff = isodd(count_ones(s & zmask)) ? -a : a
        for l in 1:d
            out[l,s+1,r] = c * block[l,s+1,r] + coeff * block[l,xor(s,flip)+1,r]
        end
    end
    B = copy(A)
    for j in i:last-1
        M = reshape(out, 2d, :)
        U = _obf_basis(M * transpose(M), min(config.maxdim, size(M, 2)), config.cutoff)
        B[j] = reshape(U, d, 2, :)
        d = size(U, 2)
        out = reshape(transpose(U) * M, d, :, size(block, 3))
    end
    B[last] = out
    return B, last
end

# For a wrap gate cI+aP, carry the two product terms separately. With the
# center at L their left bases are isometric, with cross overlap E[j].
# This avoids building a doubled-bond MPO and contracting its four blocks.
function _obf_wrap(A, i, word, c, a, config)
    L = length(A)
    PA = copy(A)
    for (offset, op) in enumerate(String(word))
        j = mod1(i + offset - 1, L)
        PA[j] = op == 'X' ? A[j][:, 2:-1:1, :] : copy(A[j])
        op == 'Z' && (PA[j][:,2,:] .*= -1)
    end
    E = Vector{Matrix{Float64}}(undef, L-1)
    E[1] = transpose(_obf_left(A[1])) * _obf_left(PA[1])
    for j in 2:L-1
        tmp = E[j-1] * _obf_right(PA[j])
        E[j] = transpose(_obf_left(A[j])) * reshape(tmp, :, size(A[j], 3))
    end
    B = similar(A)
    R = c * _obf_right(A[L])
    T = a * _obf_right(PA[L])
    for j in L:-1:2
        cross = transpose(R) * (E[j-1] * T)
        ρ = transpose(R) * R + transpose(T) * T + cross + transpose(cross)
        V = _obf_basis(ρ, min(config.maxdim, 2 * size(R, 1)), config.cutoff)
        B[j] = reshape(copy(transpose(V)), size(V, 2), 2, :)
        d = size(A[j-1], 1)
        R = reshape(_obf_left(A[j-1]) * (R * V), d, :)
        T = reshape(_obf_left(PA[j-1]) * (T * V), d, :)
    end
    B[1] = reshape(R + T, 1, 2, :)
    return B, 1
end

function _obf_branch(A, site, word, c, a, config, wrap)
    B, center = wrap ? _obf_wrap(A, site, word, c, a, config) :
        _obf_local(A, site, word, c, a, config)
    return B, center, norm(B[center])
end

include("obf_parity_mps.jl")

_obf_center_data(A::Array{Float64,3}) = A
_obf_singular_values(A::Array{Float64,3}) = svdvals(_obf_left(A))

function _obf_entropy(A, center, cuts)
    work = copy(A)
    entropies = Float64[]
    for cut in cuts
        center = _obf_move!(work, center, cut)
        p = abs2.(_obf_singular_values(work[cut]))
        entropy = -sum(x -> x > 1e-12 ? x * log(x) : 0.0, p)
        push!(entropies, abs(entropy) < 1e-14 ? 0.0 : entropy)
    end
    return entropies
end

"""
    obf_array_mps(model, config, samples=nothing; parity=false)

Periodic real OBF trajectories from |+...+>, with per-event compression.
Set parity=true for the even global X parity sector. Its packed tensors
use the X basis, with the same total maxdim across both bond sectors.
Use mode=:sample for fixed-record replay. Born sampling uses the compressed
false-branch probability and its complement, as in bulk_evolution. Replay
uses the selected branch norm. Density-matrix truncation can differ from
SVD near the cutoff or degenerate Schmidt values.
"""
function obf_array_mps(model::AnyonModel{SpinHalf,:OBF}, config::MeasureConfig, samples=nothing; parity::Bool=false)
    L = model.N
    model.pbc && L >= 4 || throw(ArgumentError("need periodic OBF with L >= 4"))
    config.truncate_every_events == 1 && config.mindim == 1 && config.maxdim > 0 &&
        1e-14 <= config.cutoff < 1 || throw(ArgumentError("need per-event compression, mindim=1, maxdim>0 and cutoff >= 1e-14"))
    config.mode in (:Born, :sample) || throw(ArgumentError("invalid mode"))
    (config.track_y_expectation || config.enforce_fibonacci_constraint) &&
        throw(ArgumentError("Fibonacci observables and constraints are unavailable for OBF"))
    periods = config.t₂ - config.t₁ + 1
    periods >= 0 || throw(ArgumentError("invalid time window"))
    born = config.mode == :Born
    born && !isnothing(samples) && throw(ArgumentError("use :sample for fixed records"))
    record = born ? falses(14periods, L) : samples
    record isa BitMatrix && size(record) == (14periods, L) || throw(DimensionMismatch("expected (14T,L) record"))
    A = parity ? _obf_parity_initial(L) : [fill(inv(sqrt(2.0)), 1, 2, 1) for _ in 1:L]
    return _obf_array_evolve(A, model, config, record, periods, born)
end

function _obf_array_evolve(A, model, config, record, periods, born)
    L = length(A)
    center = 1
    fe = zeros(Float32, 14periods)
    ee = zeros(Float32, periods)
    for row in axes(record, 1)
        τ = row == 14periods && config.enable_τ_eff ? config.τ/2 : config.τ
        sites, layer, u = FibonacciChain._obtain_measurement_config(model, row, τ)
        word = layer.measure_operator
        c = u >= 100 ? 0.5 : cosh(u/2) / sqrt(2cosh(u))
        a = u >= 100 ? 0.5 : sinh(u/2) / sqrt(2cosh(u))
        word in (:XZZ, :ZZX) && (a = -a)
        width = length(String(word))
        energy = 0.0
        for i in sites
            wrap = i + width - 1 > L
            center = _obf_move!(A, center, wrap ? L : i)
            bit = !born && record[row,i]
            B, next, n = _obf_branch(A, i, word, c, bit ? -a : a, config, wrap)
            p = n^2
            # The legacy Born path uses 1-p_false even when truncation
            # changes the norm of the selected true branch.
            draw = born ? rand(config.rng) : 0.0
            config.verbose && born && @show draw
            if born && draw >= p
                record[row,i] = true
                B, next, n = _obf_branch(A, i, word, c, -a, config, wrap)
                p = 1 - p
            end
            n > 0 && isfinite(n) && p > 0 || error("invalid branch at layer $row, site $i")
            _obf_center_data(B[next]) ./= n
            A, center = B, next
            energy -= log(p)
        end
        fe[row] = energy
        if row % 14 == 0
            ee[row÷14] = only(_obf_entropy(A, center, (L÷2,)))
        end
    end
    return (; samples=record, free_energys=fe, entanglement_entropys=ee,
        final_EElis=_obf_entropy(A, center, 1:L-1), tensors=A)
end

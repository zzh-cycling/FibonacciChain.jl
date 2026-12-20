"""
        build_extended_basis(k_total::Int, basis::Vector{T}) where {T<:BitStr}
        build_extended_basis(basis::Vector{ET}, ::Type{T}) where {k_total, ET, T<:BitStr{k_total, Int}}

Construct the extended basis that concatenates `k_total` reference qubits (as a prefix)
with the anyon constraint system basis.

# Arguments
- `k_total::Int`: Total number of reference qubits to include as prefix.
- `basis::Vector{T}`: Sorted anyon basis of the system (suffix).
- `::Type{T}`: BitStr type for the extended basis when using the low-level interface.

# Returns
- `Vector{T}`: Sorted extended basis with reference prefix concatenated to system basis.

# Notes
- Reference bits occupy the highest-order positions (leftmost) in the binary representation.
- Use high-level `build_extended_basis(k_total, basis)` for convenience; low-level variant
    accepts the extended `BitStr` type.
"""
function build_extended_basis(
    basis::Vector{ET},
    ::Type{T},
) where {k_total,ET,T<:BitStr{k_total,Int}}
    # Column-major storage puts the entire physical basis under each
    # successive prefix, already in integer order.
    paths = issorted(basis) ? basis : sort(basis)
    return vec([join(T(r), path) for path in paths, r in 0:(2^k_total-1)])
end
build_extended_basis(k_total::Int, basis::Vector{ET}) where {ET} =
    build_extended_basis(basis, BitStr{k_total,Int})

function reference_measure_basismap(
    model::AnyonModel,
    ::Type{T},
    ::Type{newT},
    τ::Float64,
    state::ET,
    i::Int,
    sign::Bool;
    k_old::Int64 = 1,
) where {N,M,T<:BitStr{N},ET,newT<:BitStr{M}}
    # default for PBC system, map basis
    @assert k_old >= 0 "k_old must be at least 0, but got $(k_old)"
    @assert M == N + k_old "The output basis should be with length $(N + k_old), but got $M"

    mask = bmask(newT, 1:N...)
    action_state = T(takesystem(state, mask))
    return measure_basismap(model, τ, action_state, i, sign)

end

num_digits(::Type{<:BitStr{N}}) where {N} = N

function _reference_dimension(model::AnyonModel{FibonacciAnyon})
    n = model.N
    return model.pbc && n >= 2 ? _open_path_count(n-1) + _open_path_count(n-3) : _open_path_count(n)
end
_reference_dimension(model::AnyonModel{SpinHalf}) = 1 << model.N
_reference_dimension(model) = length(anyon_basis(model))

function _reference_columns(state, dimension)
    n, remainder = divrem(length(state), dimension)
    iszero(remainder) && ispow2(n) || throw(DimensionMismatch("invalid reference state length"))
    return n
end

function _reference_measuremap_impl!(
    mapped_state::Vector{ET},
    model::AnyonModel,
    ::Type{T},
    ::Type{pretype},
    τ::Float64,
    state::Vector{ET},
    idx::Int,
    sign::Bool,
    extended_basis::Vector{newT},
) where {N,k_old,T<:BitStr{N},ET,newT<:BitStr,pretype<:BitStr{k_old,Int}}
    @assert N == model.N && num_digits(newT) == N + k_old "Incompatible reference basis"
    length(mapped_state) == length(state) == length(extended_basis) ||
        throw(DimensionMismatch("reference state and extended basis lengths must match"))
    # build_extended_basis orders complete copies of the physical basis
    # by reference prefix. The gate acts identically in every column.
    d = _reference_dimension(model)
    frame = reshape(state, d, 1 << k_old)
    out = reshape(mapped_state, size(frame))
    if _use_fib_map(model, idx, ET)
        # The zero-prefix block already contains the physical path integers.
        _fib_measuremap!(out, view(extended_basis,1:d), model, τ, frame, idx, sign)
    else
        basis = anyon_basis(model.basis, T; pbc=model.pbc)
        _measuremap_frame_impl!(out, basis, model, τ, frame, idx, sign)
    end
    return mapped_state
end

"""
    reference_measuremap!(mapped_state, model, ::Type{T}, ::Type{pretype}, τ, state, idx, sign; extended_basis)

In-place version of `reference_measuremap` that writes result into pre-allocated `mapped_state` buffer.
"""
function reference_measuremap!(
    mapped_state::Vector{ET},
    model::AnyonModel,
    ::Type{T},
    ::Type{pretype},
    τ::Float64,
    state::Vector{ET},
    idx::Int,
    sign::Bool;
    extended_basis::Vector{newT},
) where {N,k_old,T<:BitStr{N},ET,newT<:BitStr,pretype<:BitStr{k_old,Int}}
    return _reference_measuremap_impl!(
        mapped_state,
        model,
        T,
        pretype,
        τ,
        state,
        idx,
        sign,
        extended_basis,
    )
end

function reference_measuremap(
    model::AnyonModel,
    ::Type{T},
    ::Type{pretype},
    τ::Float64,
    state::Vector{ET},
    idx::Int,
    sign::Bool;
    extended_basis::Vector{newT},
) where {N,k_old,T<:BitStr{N},ET,newT<:BitStr,pretype<:BitStr{k_old,Int}}
    # input a superposition state with reference qubit, and output the measured state. k_old is the number of reference qubits in the state.
    if model.measure_operator ∈ [:Ferro, :Antiferro]
        @assert model.pbc || (2 <= idx <= model.N-1) "Index idx must be in [2, N-1] for open BC (Fibonacci)"
    elseif model.measure_operator == :ZZ
        @assert model.pbc || (1 <= idx <= model.N-1) "Index idx must be in [1, N-1] for open BC (ZZ)"
    elseif model.measure_operator ∈ (:X, :Z, :reset, :resetFibo)
        @assert model.pbc || (1 <= idx <= model.N) "Index idx must be in [1, N] for open BC (X)"
    elseif model.measure_operator == :SWAP
        @assert model.pbc || (1 <= idx <= model.N-1) "Index idx must be in [1, N-1] for open BC (SWAP)"
    else
        error("Unknown measure class: $(model.basis)")
    end
    @assert ET != Int "The state should be a Float or Complex list, not an integer list"
    @assert num_digits(newT) == N + k_old "The output basis should be with length $(N + k_old), but got $(num_digits(newT))"

    mapped_state = similar(state)
    return _reference_measuremap_impl!(
        mapped_state,
        model,
        T,
        pretype,
        τ,
        state,
        idx,
        sign,
        extended_basis,
    )
end

"""
    reference_measuremap(model::AnyonModel, τ::Float64, state::Vector{ET}, idx::Int, sign::Bool;
                         extended_basis::Vector{newT}, k_old::Int64=1)
    reference_measuremap(model::AnyonModel, ::Type{T}, ::Type{pretype}, τ::Float64, state::Vector{ET},
                         idx::Int, sign::Bool; extended_basis::Vector{newT})

Apply a measurement operator to a quantum state with reference qubits.

This function extends `measuremap` to handle states that include reference qubits, 
preserving the reference qubit subspace while applying measurements to the system.

# Arguments
- `model::AnyonModel`: Anyon model containing system parameters
- `τ::Float64`: Measurement strength parameter
- `state::Vector{ET}`: Quantum state vector with reference qubits
- `idx::Int`: Site index for measurement
- `sign::Bool`: Measurement outcome (false=0, true=1)
- `extended_basis::Vector{newT}`: Extended basis including reference qubits
- `k_old::Int64=1`: Number of reference qubits in the state

# Returns
- `Vector{ET}`: The post-measurement state (unnormalized)

# Notes
The extended basis must be constructed via `build_extended_basis` before calling this function.
"""
reference_measuremap(
    model::AnyonModel,
    τ::Float64,
    state::Vector{ET},
    idx::Int,
    sign::Bool;
    extended_basis::Vector{newT},
    k_old::Int64 = 1,
) where {ET,newT} = reference_measuremap(
    model,
    BitStr{model.N,Int},
    BitStr{k_old,Int},
    τ,
    state,
    idx,
    sign,
    extended_basis = extended_basis,
)

function concat_bell_pair(
    N::Int,
    current_state::Vector{ET},
    extended_basis_old,
    extended_basis;
    site_idx::Int64,
    k_old::Int64 = 1,
    new_dim::Int64 = 2^(N+k_old),
    verbose = false,
) where {ET}
    # inds is the indices of the basis that has 0 at site_idx. flipped_inds is the indices of the Bell pair corresponding basis in the extended_basis. existed is the indices of the flipped basis that exists in the constraint Hilbert space.
    inds = findall(x -> x!=0.0, current_state)

    new_state = zeros(ET, new_dim)
    T = BitStr{N + k_old,Int}
    fl=bmask(T, N)
    X(state, i) = flip(state, fl >> (i-1))

    basis0 =
        extended_basis_old[inds] .&
        bmask(BitStr{N + k_old,Int}, setdiff(1:N, N-site_idx+1)...)
    basis1 = X.(basis0, site_idx)
    basis00 = join.(Ref(BitStr{1,Int}(bit"0")), basis0)
    basis11 = join.(Ref(BitStr{1,Int}(bit"1")), basis1)
    inds00 = indexin(basis00, extended_basis)
    inds11 = indexin(basis11, extended_basis)
    existed00 = findall(!isnothing, inds00)
    existed11 = findall(!isnothing, inds11)
    inds00 = inds00[existed00]
    inds11 = inds11[existed11]

    verbose &&
        @show current_state, basis0, basis1, basis00, basis11, inds00, inds11, new_state

    new_state[inds00] += current_state[inds[existed00]]
    new_state[inds11] += current_state[inds[existed11]]
    new_state ./= norm(new_state)

    verbose && @show new_state

    return new_state
end

"""
    add_reference_qubits(model::AnyonModel, state::Vector{ET}, site_idx::Int64; 
                         k_new::Int=1, verbose::Bool=false) -> Vector{ET}

Add reference qubits to a quantum state at specified site using copy method for correlation measurements.

# Principle

Reference qubits are ancillary qubits used to probe spatial and temporal correlations in 
monitored quantum systems. The key idea is to create a maximally entangled state between 
the reference qubit and a system qubit at a specific site, enabling measurement of 
correlations through the reference qubit's reduced density matrix.

## Copy Method

Creates a controlled-copy (CNOT-like) entanglement:
- If the system qubit at `site_idx` is in state |0⟩, the reference qubit becomes |0⟩
- If the system qubit at `site_idx` is in state |1⟩, the reference qubit becomes |1⟩

Mathematically, for a state |ψ⟩ = α|0⟩ + β|1⟩ at `site_idx`:
```
    |ψ⟩ → α|00⟩ + β|11⟩  (system ⊗ reference)
    |ψ⟩ → α|A0⟩ + β|B1⟩  (system ⊗ reference), where A, B are orthogonal states
```

This preserves the original state's structure while creating classical correlation.

For reset method (measure system qubit first, then create Bell pair), use 
[`add_reference_qubits_reset`](@ref) instead.

## Basis Structure

The extended basis combines reference qubits (prefix) with the Fibonacci/Ising 
constraint basis (suffix):
```
    |extended_basis⟩ = |ref₁ ref₂ ... refₖ⟩ ⊗ |system basis⟩
```

Reference qubits are stored as the leftmost (highest) bits in the binary representation.

# Arguments
- `model::AnyonModel`: Anyon model containing system size N, boundary conditions, etc.
- `state::Vector{ET}`: Quantum state vector (may already contain k_old reference qubits)
- `site_idx::Int64`: Site index for reference qubit insertion (1 ≤ site_idx ≤ N)
- `k_new::Int=1`: Use 1 to prepend a reference bit or 0 to return a normalized copy.
- `verbose::Bool=false`: Enable verbose output for debugging

# Returns
- `Vector{ET}`: New normalized state with reference qubit added

# Notes
- Each system qubit can only be entangled with one reference qubit
- To add multiple reference qubits at different sites, call this function multiple times
- The number of existing reference qubits (k_old) is automatically deduced from state length
- State dimension grows as: new_dim = 2^(k_old + k_new) × len(Fibonacci_basis)

# Example
```julia
# Add first reference qubit at site 1
state1 = add_reference_qubits(model, initial_state, 1)

# Add second reference qubit at site N÷2
state2 = add_reference_qubits(model, state1, N÷2)

# Now state2 has 2 reference qubits for 2-point correlation measurement
```

See also: [`add_reference_qubits_reset`](@ref), [`reference_rdm`](@ref), [`reference_evolution`](@ref), [`build_extended_basis`](@ref)
"""
function add_reference_qubits(
    model::AnyonModel,
    state::Vector{ET},
    site_idx::Int64;
    k_new::Int = 1,
    verbose::Bool = false,
)::Vector{ET} where {ET}
    # Add k_new reference qubits to the state at the specified site_idx using :copy mode.
    # For :reset mode, use add_reference_qubits_reset instead.
    N = model.N
    @assert 1 <= site_idx <= N "Site index must be in the range [1, $(N)]"
    1 >= k_new >= 0 || error("k_new must be in [0,1]")
    basis_F = anyon_basis(model)
    _reference_columns(state, length(basis_F))
    verbose && @info "Using copy way to add reference qubit"
    k_new == 0 && return normalize(state)
    frame = reshape(state, length(basis_F), :)
    return vec(_copy_reference_site(basis_F, frame, N-site_idx))
end

# A site can be read from the physical basis once or supplied as a
# precomputed mask for many trajectories on the same geometry.
function _copy_reference_site(basis, frame::AbstractMatrix, shift)
    d, n = size(frame)
    length(basis) == d || throw(DimensionMismatch("invalid physical basis"))
    mask = 1 << shift
    result = similar(frame, d, 2n)
    return _copy_reference_columns!(result, frame, i -> !iszero(Int(basis[i]) & mask))
end

# Columns label the existing reference bits. A copy insertion prepends
# one bit, so each amplitude goes into the same column or the upper half.
function _copy_reference_bit(state::AbstractMatrix, bits)
    d, n = size(state)
    return _copy_reference_bit!(similar(state, d, 2n), state, bits)
end

function _copy_reference_bit!(result, state::AbstractMatrix, bits)
    d, n = size(state)
    length(bits) == d || throw(DimensionMismatch("invalid reference bit mask"))
    size(result) == (d,2n) || throw(DimensionMismatch("invalid reference buffer"))
    return _copy_reference_columns!(result, state, i -> bits[i])
end

function _copy_reference_columns!(result, state, bit_at)
    d, n = size(state)
    for j in 1:n
        @inbounds @simd for i in 1:d
            x = state[i,j]
            bit = bit_at(i)
            result[i,j] = ifelse(bit, zero(x), x)
            result[i,j+n] = ifelse(bit, x, zero(x))
        end
    end
    result ./= norm(vec(result))
    return result
end

"""
    add_reference_qubits_reset(model::AnyonModel, state::Vector{ET}, site_idx::Int64; 
                                k_new::Int=1, verbose::Bool=false) -> Tuple{Float64, Float64, Vector{ET}, Vector{ET}}

Add reference qubits using reset method: first measures/resets the system qubit, then creates a Bell pair.

# Principle
1. Project the system qubit onto |0⟩ or |1⟩ basis (strong measurement)
2. Create a Bell pair between the reset qubit and reference qubit
3. Returns both branches with their probabilities

This method is useful when you want to prepare a known initial state before 
adding the reference qubit.

# Arguments
- `model::AnyonModel`: Anyon model containing system size N, boundary conditions, etc.
- `state::Vector{ET}`: Quantum state vector (may already contain k_old reference qubits)
- `site_idx::Int64`: Site index for reference qubit insertion (1 ≤ site_idx ≤ N)
- `k_new::Int=1`: Number of new reference qubits to add (must be 0 or 1)
- `verbose::Bool=false`: Enable verbose output for debugging

# Returns
- `Tuple{Float64, Float64, Vector{ET}, Vector{ET}}`: 
  (prob₀, prob₁, state_after_0, state_after_1) for both measurement branches

See also: [`add_reference_qubits`](@ref), [`reference_rdm`](@ref), [`reference_evolution`](@ref)
"""
function add_reference_qubits_reset(
    model::AnyonModel,
    state::Vector{ET},
    site_idx::Int64;
    k_new::Int = 1,
    verbose::Bool = false,
)::Tuple{Float64,Float64,Vector{ET},Vector{ET}} where {ET}
    # Reset mode: measure/reset qubit, then concat with new reference qubit.
    N = model.N
    @assert 1 <= site_idx <= N "Site index must be in the range [1, $(N)]"
    1 >= k_new >= 0 || error("k_new must be in [0,1]")

    basis_F = anyon_basis(model)
    len_F = length(basis_F)

    # old reference qubit number, k_old
    k_old = round(Int, log2(length(state) ÷ len_F))
    length(state) == (2^k_old * len_F) || error(
        "state length is not compatible with ($(k_old), $(N)), can not deduce k_old from state length",
    )
    @assert k_old >= 0 "k_old must be non-negative, but got $(k_old)"

    # new reference prefix
    k_total = k_old + k_new
    new_dim = 2^k_total * len_F
    extended_basis = build_extended_basis(k_total, basis_F)
    extended_basis_old = build_extended_basis(k_old, basis_F)

    verbose && @info "Using reset way to add reference qubit"
    # NEED to do RESET qubit to 0 or +!!! then concat with the new reference qubit. 

    reset_model = _with_measure_operator(model, reset_type(model))
    state_after_0 = reference_measuremap(
        reset_model,
        1000.0,
        state,
        site_idx,
        false,
        extended_basis = extended_basis_old,
        k_old = k_old,
    )
    state_after_1 = reference_measuremap(
        reset_model,
        1000.0,
        state,
        site_idx,
        true,
        extended_basis = extended_basis_old,
        k_old = k_old,
    )

    prob_sqrt0 = state_after_0' * state_after_0
    prob_sqrt1 = 1 - prob_sqrt0

    verbose && @info "Reset probabilities: prob_0 = $(prob_sqrt0), prob_1 = $(prob_sqrt1)"

    current_statep = state_after_0 ./ sqrt(prob_sqrt0)
    current_statem = state_after_1 ./ sqrt(prob_sqrt1)

    new_statep = concat_bell_pair(
        N,
        current_statep,
        extended_basis_old,
        extended_basis,
        site_idx = site_idx,
        k_old = k_old,
        new_dim = new_dim,
    )
    new_statem = concat_bell_pair(
        N,
        current_statem,
        extended_basis_old,
        extended_basis,
        site_idx = site_idx,
        k_old = k_old,
        new_dim = new_dim,
    )

    return (prob_sqrt0, prob_sqrt1, new_statep, new_statem)
end

reset_type(model::AnyonModel{FibonacciAnyon}) = :reset
reset_type(model::AnyonModel{SpinHalf,:Ising}) = (model.measure_operator == :X) ? :X : :reset

# Internal helper: rebuild a model of the same kind with a different measure_operator.
_with_measure_operator(model::AnyonModel{FibonacciAnyon}, measure_operator::Symbol) =
    AnyonModel(model.basis, model.N; pbc = model.pbc, measure_operator = measure_operator)
_with_measure_operator(model::AnyonModel{SpinHalf,M}, measure_operator::Symbol) where {M} =
    AnyonModel(model.basis, model.N; model_type = M, pbc = model.pbc, measure_operator = measure_operator)

"""
    reference_rdm(model::AnyonModel, subsystems::Vector{Int64}, state::Vector{ET}; traceref::Bool=true)

Compute the reduced density matrix for a state with reference qubits.

# Arguments
- `model::AnyonModel`: Anyon model containing system parameters
- `subsystems::Vector{Int64}`: Indices of system sites to keep (not trace out)
- `state::Vector{ET}`: Quantum state vector with reference qubits
- `traceref::Bool=true`: If `true`, keep the selected reference qubits;
                          if `false`, keep the selected physical sites

# Returns
- `Matrix{ET}`: The reduced density matrix

# Notes
- Subsystem indices count from the right of the binary string representation
- The number of reference qubits `k_old` is automatically deduced from the state length
"""
function reference_rdm(
    model::AnyonModel,
    subsystems::Vector{Int64},
    state::Vector{ET};
    traceref::Bool = true,
) where {ET}
    len_F = _reference_dimension(model)
    k_old = trailing_zeros(_reference_columns(state, len_F))
    if traceref
        isempty(subsystems) && return ones(ET,1,1)
        all(i -> 1 <= i <= k_old, subsystems) && allunique(subsystems) ||
            throw(ArgumentError("invalid reference subsystem"))
        mask = sum(i -> 1 << (k_old-i), subsystems)
        return _reference_prefix_rdm(reshape(state,len_F,:), mask)
    end
    ref_model = AnyonModel(SpinHalf(), k_old; model_type = :Ising, pbc = false)
    return disjoint_rdm(ref_model, model, Int[], subsystems, state;
        pbcB = length(subsystems) == model.N)
end

# Prefix labels are ordered from the most significant reference bit.
# Sum each matrix element in the same environment order as disjoint_rdm.
function _reference_prefix_rdm(frame, mask)
    labels = 0:size(frame,2)-1
    kept = [r for r in labels if (r & mask) == r]
    ρ = zeros(eltype(frame), length(kept), length(kept))
    for env in labels
        iszero(env & mask) || continue
        @inbounds for b in eachindex(kept), a in eachindex(kept)
            j, k = env + kept[a] + 1, env + kept[b] + 1
            value = ρ[a,b]
            for i in axes(frame,1)
                value += frame[i,j] * conj(frame[i,k])
            end
            ρ[a,b] = value
        end
    end
    return ρ
end

# Trace out the physical basis once for all three pair entropies.
# The reference columns are 00, 01, 10, 11 with the newest bit first.
function _reference_pair_entropies(state::AbstractMatrix)
    size(state,2) == 4 || throw(DimensionMismatch("expected two references"))
    ρ = Hermitian(conj!(state' * state))
    ρ1 = Matrix{eltype(ρ)}(undef,2,2)
    ρ2 = similar(ρ1)
    for j in 1:2, i in 1:2
        ρ1[i,j] = ρ[2i-1,2j-1] + ρ[2i,2j]
        ρ2[i,j] = ρ[i,j] + ρ[i+2,j+2]
    end
    return ee(ρ1), ee(ρ2), ee(Matrix(ρ))
end

"""
    reference_boundary_evolution(model::AnyonModel, state::Vector{T}, measure_config::MeasureConfig,
                                 sample::Union{Nothing, BitVector}=nothing; layer_idx::Int64=1)

Perform a single measurement layer evolution on a state with reference qubits.

# Arguments
- `model::AnyonModel`: Anyon model containing system parameters
- `state::Vector{T}`: Quantum state vector with reference qubits
- `measure_config::MeasureConfig`: Configuration containing τ, mode, rng, etc.
- `sample::Union{Nothing, BitVector}=nothing`: Predefined measurement outcomes for `:sample` mode
- `layer_idx::Int64=1`: Layer index (1-based) to determine measurement pattern

# Returns
- `Measurement_outcome_boundary`: A struct containing:
  - `state::Vector{T}`: Post-measurement state
  - `sample::BitVector`: Measurement outcomes for this layer
  - `free_energy::Float32`: Free energy contribution from this layer

# Notes
- In `:Born` mode, samples are generated probabilistically via Born rule
- In `:sample` mode, `sample` must be provided as input
"""
function reference_boundary_evolution(
    model::AnyonModel,
    state::Vector{T},
    measure_config::MeasureConfig,
    sample::Union{Nothing,BitVector} = nothing;
    layer_idx::Int64 = 1,
) where {T}
    mode = measure_config.mode
    mode ∈ (:sample, :Born) || error("mode must be one of :sample, :Born")

    τ = measure_config.τ
    τ_eff = measure_config.enable_τ_eff ? τ/2 : τ
    rng = mode == :Born ? measure_config.rng : nothing
    mode == :sample && isnothing(sample) && error("Missing measurement sample")
    return _reference_boundary(model, τ_eff, state, layer_idx, rng, sample;
        verbose=measure_config.verbose)
end

function _reference_frame(state, basis)
    n = _reference_columns(state, length(basis))
    return reshape(copy(state), length(basis), n)
end

function _reference_boundary(model, τ, state, layer_idx, rng, sample; verbose=false)
    basis = anyon_basis(model)
    frame = _reference_frame(state, basis)
    config = _obtain_measurement_config(model, layer_idx, τ)
    record = isnothing(rng) ? sample : BitVector(undef,length(first(config)))
    frame, _, cost = _reference_frame_layer!(frame, similar(frame), basis, config, record, rng, verbose)
    return Measurement_outcome_boundary(vec(frame), record, cost)
end

# The columns are coherent reference sectors, not independent trajectories.
# One joint probability and one outcome apply to the entire frame. Replay
# uses the selected branch norm, while Born retains the original 1-p₀ rule.
function _reference_frame_layer!(frame, buffer, basis, config, record, rng, verbose)
    sites, model, strength = config
    length(record) == length(sites) || throw(DimensionMismatch("invalid reference layer size"))
    cost = isnothing(rng) ? zero(real(eltype(frame))) : 0.0
    for (column, site) in enumerate(sites)
        sign = isnothing(rng) ? record[column] : false
        _measuremap_frame_impl!(buffer, basis, model, strength, frame, site, sign)
        probability = sum(abs2, buffer)
        if !isnothing(rng)
            random_number = rand(rng)
            verbose && @show random_number
            record[column] = !(random_number < probability)
            if record[column]
                _measuremap_frame_impl!(buffer, basis, model, strength, frame, site, true)
                probability = 1 - probability
            end
        end
        cost -= log(probability)
        verbose && @show -log(probability)
        buffer .*= inv(sqrt(probability))
        frame, buffer = buffer, frame
    end
    return frame, buffer, Float32(cost)
end

function _check_reference_basis(model, state, extended_basis, k_old)
    num_digits(eltype(extended_basis)) == model.N + k_old &&
        length(extended_basis) == length(state) ||
        throw(DimensionMismatch("incompatible extended basis"))
end


"""
    _reference_apply_measurement_layer(model::AnyonModel, τ::Float64, state::Vector{ET},
                                       layer_sample::BitVector, layer_idx::Int64;
                                       extended_basis::Vector{newT}, k_old::Int64=1) where {ET, newT}

Apply deterministic measurements to a layer with given outcomes for states with reference qubits.

# Arguments
- `model::AnyonModel`: Anyon model containing system parameters
- `τ::Float64`: Measurement strength parameter
- `state::Vector{ET}`: Quantum state vector with reference qubits
- `layer_sample::BitVector`: Measurement outcomes for the layer
- `layer_idx::Int64`: Layer index (1-based) to determine measurement pattern
- `extended_basis::Vector{newT}`: Extended basis with reference qubits
- `k_old::Int64=1`: Number of reference qubits in the state

# Returns
- `Measurement_outcome_boundary`: A struct containing the post-measurement state, sample, and total free energy.
"""
function _reference_apply_measurement_layer(
    model::AnyonModel,
    τ::Float64,
    state::Vector{ET},
    layer_sample::BitVector,
    layer_idx::Int64;
    extended_basis::Vector{newT},
    k_old::Int64 = 1,
) where {ET,newT}

    _check_reference_basis(model, state, extended_basis, k_old)
    return _reference_boundary(model, τ, state, layer_idx, nothing, layer_sample)
end


"""
    _reference_stochastic_measurement_layer(model::AnyonModel, τ_eff::Float64, state::Vector{T}, 
                            rng::MersenneTwister=MersenneTwister(), layer_idx::Int64=1;
                            extended_basis::Vector{newT}, k_old::Int64=1, 
                            verbose::Bool=false) where {T, newT}

Perform random measurement on a layer using Born rule sampling for states with reference qubits.

# Arguments
- `model::AnyonModel`: Anyon model containing system parameters
- `τ_eff::Float64`: Effective measurement strength parameter
- `state::Vector{T}`: Quantum state vector with reference qubits
- `rng::MersenneTwister=MersenneTwister()`: Random number generator
- `layer_idx::Int64=1`: Layer index (1-based) to determine measurement pattern
- `extended_basis::Vector{newT}`: Extended basis with reference qubits
- `k_old::Int64=1`: Number of reference qubits in the state
- `verbose::Bool=false`: Whether to print debug information

# Returns
- `Measurement_outcome_boundary`: A struct containing the post-measurement state, sample outcomes, and free energy.
"""
function _reference_stochastic_measurement_layer(
    model::AnyonModel,
    τ_eff::Float64,
    state::Vector{T},
    rng::MersenneTwister = MersenneTwister(),
    layer_idx::Int64 = 1;
    extended_basis::Vector{newT},
    k_old::Int64 = 1,
    verbose::Bool = false,
) where {T,newT}

    _check_reference_basis(model, state, extended_basis, k_old)
    return _reference_boundary(model, τ_eff, state, layer_idx, rng, nothing; verbose)
end


"""
    reference_bulk_evolution(model::AnyonModel, state::Vector{T}, measure_config::MeasureConfig,
                             samples::Union{Nothing,BitMatrix}=nothing) where{T}

Perform bulk measurement evolution from t₁ to t₂ on quantum state with reference qubits.

# Arguments
- `model::AnyonModel`: Anyon model containing system parameters
- `state::Vector{T}`: Initial quantum state vector with reference qubits
- `measure_config::MeasureConfig`: Configuration struct containing τ, t₁, t₂, mode, rng, etc.
- `samples::Union{Nothing,BitMatrix}=nothing`: Predefined measurement sequences for `:sample` mode

# Returns
- `Measurement_outcome_bulk`: A struct containing:
  - `state::Vector{T}`: Final joint state
  - `samples::BitMatrix`: Measurement outcome sequences
  - `free_energys::Vector{Float32}`: Free energy for each layer

# Notes
- In `:Born` mode, samples are generated probabilistically via Born rule
- In `:sample` mode, `samples` must be provided as input
- The state should already contain reference qubits added via `add_reference_qubits`
"""
function reference_bulk_evolution(
    model::AnyonModel,
    state::Vector{T},
    measure_config::MeasureConfig,
    samples::Union{Nothing,BitMatrix} = nothing,
) where {T}
    mode = measure_config.mode
    mode ∈ (:sample, :Born) || error("mode must be one of :sample, :Born")

    mode == :sample && isnothing(samples) && error("When mode=:sample, samples must be provided as BitMatrix")
    return _reference_evolve(model, state, measure_config, mode == :Born ? nothing : samples,
        anyon_basis(model), false)
end

function _reference_evolve(model, state, config, fixed, basis, track_reference_entropy)
    periods = config.t₂ - config.t₁ + 1
    periods >= 0 || error("t₂ must be >= t₁")
    dims = (2periods, _samples_per_layer(model))
    samples = isnothing(fixed) ? BitMatrix(undef,dims) : fixed
    size(samples) == dims || error("sample size should be $dims")
    rng = isnothing(fixed) ? config.rng : nothing
    frame = _reference_frame(state, basis)
    buffer = similar(frame)
    costs = zeros(Float32,2periods)
    entropies = zeros(Float32,periods)
    for layer in 1:2periods
        τ = layer == 2periods && config.enable_τ_eff ? config.τ/2 : config.τ
        schedule = _obtain_measurement_config(model, layer, τ)
        frame, buffer, costs[layer] = _reference_frame_layer!(frame, buffer, basis,
            schedule, view(samples,layer,:), rng, config.verbose && isnothing(fixed))
        if track_reference_entropy && iseven(layer)
            entropies[layer÷2] = ee(_reference_prefix_rdm(frame, size(frame,2)-1))
        end
    end
    return Measurement_outcome_bulk(vec(frame), samples, costs, entropies)
end

"""
    _reference_born_measure(model::AnyonModel, state::Vector{ET}, measure_config::MeasureConfig;
                            extended_basis::Vector{newT}, k_old::Int64=1) where {ET, newT}

Evolve a reference qubit state using probabilistic Born-rule sampling.

This compatibility entry point accepts a prebuilt extended basis.

# Arguments
- `model::AnyonModel`: The anyon model.
- `state::Vector{ET}`: The initial state with reference qubits.
- `measure_config::MeasureConfig`: Configuration containing `τ`, `t₁`, `t₂`, `rng`, etc.
- `extended_basis::Vector{newT}`: Extended basis with reference qubits.
- `k_old::Int64=1`: Number of reference qubits in the state.
- `track_reference_entropy::Bool=false`: Record the entropy of a single reference
  qubit after each period.

# Returns
- `Measurement_outcome_bulk`: A struct containing:
  - `state::Vector{ET}`: Final joint state.
  - `samples::BitMatrix`: The generated measurement outcome sequences.
  - `free_energys::Vector{Float32}`: The free energy for each measurement layer.
"""
function _reference_born_measure(
    model::AnyonModel{AT},
    current_state::Vector{ET},
    measure_config::MeasureConfig;
    extended_basis::Vector{newT},
    k_old::Int64 = 1,
    track_reference_entropy::Bool = false,
) where {AT,ET,newT}
    _check_reference_basis(model, current_state, extended_basis, k_old)
    return _reference_evolve(model, current_state, measure_config, nothing,
        anyon_basis(model), track_reference_entropy)
end

"""
    topological_charge_sharpening(model::AnyonModel{FibonacciAnyon},
                                  state::Vector,
                                  measure_config::MeasureConfig,
                                  samples::Union{Nothing,BitMatrix}=nothing)

Entangle the total topological charge of a Fibonacci chain with an ancilla qubit and
evolve the joint state with Born-rule or fixed-sample measurement dynamics.

For the two eigenvalues of the topological charge operator `Y`,
`y₁ = ϕ` and `yτ = -1/ϕ`, the input state is decomposed as

```
    |ψ⟩ = P₁|ψ⟩ + Pτ|ψ⟩,
```

and the joint state is prepared as

```
    |0⟩ₐ Pτ|ψ⟩ + |1⟩ₐ P₁|ψ⟩.
```

The returned `Measurement_outcome_bulk.entanglement_entropys` contains the
von Neumann entropy of the ancilla after every full measurement period. This
entropy is the charge-sharpening diagnostic: it vanishes when the trajectory has
learned the total topological charge.

# Arguments
- `model`: Periodic Fibonacci anyon model.
- `state`: State vector in the system anyon basis, without reference qubits.
- `measure_config`: Evolution parameters. Its mode must be `:Born` or `:sample`.
- `samples`: Fixed measurement record required when `mode = :sample`. Its size must
  be `(2Δt, model.N ÷ 2)`, where `Δt = t₂ - t₁ + 1`.

# Returns
- `Measurement_outcome_bulk`: Final joint state, measurement record, free energies,
  and the ancilla entropy trajectory.
"""
function topological_charge_sharpening(
    model::AnyonModel{FibonacciAnyon},
    state::Vector{ET},
    measure_config::MeasureConfig,
    samples::Union{Nothing,BitMatrix} = nothing,
) where {ET}
    model.pbc || error("topological charge sharpening requires periodic boundary conditions")
    mode = measure_config.mode
    mode ∈ (:Born, :sample) || error("mode must be one of :Born, :sample")

    basis = anyon_basis(model)
    length(state) == length(basis) || error(
        "state length must equal the Fibonacci anyon basis dimension $(length(basis)), got $(length(state))",
    )

    state_norm = norm(state)
    iszero(state_norm) && error("state must have nonzero norm")
    normalized_state = state ./ state_norm

    ϕ = (1 + √5) / 2
    y₁ = ϕ
    yτ = -inv(ϕ)
    Ystate = topological_charge_map(model) * normalized_state
    state_y₁ = (Ystate .- yτ .* normalized_state) ./ (y₁ - yτ)
    state_yτ = (y₁ .* normalized_state .- Ystate) ./ (y₁ - yτ)

    # build_extended_basis orders the ancilla-|0⟩ block before the ancilla-|1⟩ block.
    joint_state = vcat(state_yτ, state_y₁)
    joint_state ./= norm(joint_state)
    mode == :sample && isnothing(samples) && error("When mode=:sample, samples must be provided as BitMatrix")
    return _reference_evolve(model, joint_state, measure_config,
        mode == :Born ? nothing : samples, basis, true)
end

"""
    _reference_sample_measure(model::AnyonModel, state::Vector{ET}, samples::BitMatrix,
                              measure_config::MeasureConfig;
                              extended_basis::Vector{newT}, k_old::Int64=1) where {ET, newT}

Evolve a reference qubit state using a predefined measurement trajectory.

This compatibility entry point accepts a prebuilt extended basis.

# Arguments
- `model::AnyonModel`: The anyon model.
- `state::Vector{ET}`: The initial state with reference qubits.
- `samples::BitMatrix`: The predefined measurement outcomes.
- `measure_config::MeasureConfig`: Configuration containing `τ`, `t₁`, `t₂`, etc.
- `extended_basis::Vector{newT}`: Extended basis with reference qubits.
- `k_old::Int64=1`: Number of reference qubits in the state.
- `track_reference_entropy::Bool=false`: Record the entropy of a single reference
  qubit after each period.

# Returns
- `Measurement_outcome_bulk`: A struct containing:
  - `state::Vector{ET}`: Final joint state.
  - `samples::BitMatrix`: The input measurement outcome sequences.
  - `free_energys::Vector{Float32}`: The free energy for each measurement layer.
"""
function _reference_sample_measure(
    model::AnyonModel{AT},
    current_state::Vector{ET},
    samples::BitMatrix,
    measure_config::MeasureConfig;
    extended_basis::Vector{newT},
    k_old::Int64 = 1,
    track_reference_entropy::Bool = false,
) where {AT,ET,newT}
    _check_reference_basis(model, current_state, extended_basis, k_old)
    return _reference_evolve(model, current_state, measure_config, samples,
        anyon_basis(model), track_reference_entropy)
end


"""
    reference_evolution(model::AnyonModel, forward::Vector{ET}, measure_config::MeasureConfig, 
                        sample::Union{BitMatrix, Nothing}=nothing) -> Measurement_outcome_bulk

Compute temporal/spatial correlation between two spacetime points using cached forward evolution.

This function avoids recomputing the forward evolution up to time `t₁` by using the cached 
`forward` states, then adds reference qubits and continues evolution to measure correlations.

# Spacetime Diagram
```
    | ---->|
    forward
          Ref1                    x₁ = 1            
           |
           |
          Ref2 --> Ref3               x₂ = N/2
    | ----> |______| -----> |
    1      t₁   t₂=t₁+δt   Δt
    | --------------------->|
    sample
```

# Arguments
- `model::AnyonModel`: Anyon model containing system parameters (N, pbc, basis, etc.)
- `forward::ET`: Cached forward state from a previous `bulk_evolution` run
- `measure_config::MeasureConfig`: Configuration struct containing:
  - `τ::Float64`: Measurement strength parameter
  - `t₁::Int`: First time slice index for correlation
  - `t₂::Int`: Second time slice index (must be >= t₁)
  - `x₁::Int`: Site index for first reference qubit
  - `x₂::Int`: Site index for second reference qubit (must be >= x₁)
  - `mode::Symbol`: Evolution mode (`:sample` or `:Born`)
  - `rng::MersenneTwister`: Random number generator (for `:Born` mode)
  - `verbose::Bool`: Enable verbose output
- `sample::Union{BitMatrix, Nothing}=nothing`: Full measurement sample configuration for the entire evolution

# Returns
- `Measurement_outcome_bulk`: A struct containing:
  - `states::Vector{ET}`: State evolution trajectory with reference qubits
  - `samples::BitMatrix`: Measurement samples used for the evolution
  - `free_energys::Vector{Float32}`: Free energy calculated for each layer

# Correlation Types
Based on `δt = t₂ - t₁` and `δx = |x₂ - x₁|`:
- `δt > 0 && δx > 0`: 3-point correlation (both spatial and temporal), uses 3 reference qubits
- `δt == 0`: Pure 2-point spatial correlation at fixed time, uses 2 reference qubits
- `δx == 0`: Pure 2-point temporal correlation at fixed site, uses 2 reference qubits

# Notes
- The `forward` state should come from a previous `bulk_evolution` call
- Reference qubits are added via [`add_reference_qubits`](@ref) at the specified spacetime points
- In `:sample` mode, `sample` must be provided; in `:Born` mode, samples are generated via Born rule

See also: [`add_reference_qubits`](@ref), [`reference_bulk_evolution`](@ref), [`ref_correlation`](@ref)
"""
function reference_evolution(
    model::AnyonModel,
    forward::ET,
    measure_config::MeasureConfig,
    sample::BitMatrix,
) where {ET}
    # This function is used to evolve state to compute the spatial-temporal correlation at different space and time slices cache, avoiding the repeated calculation of the state evolution. INPUT the forward state evolution, given the trajectory.
    # The length of forward is to t₁, but the time length of sample is 0-> D, need to note that the input sample will be updated in :Born mode, and the smaple front part must be consistent with forward.
    # t₁ and t₂ are the indices of the time slices in the sample. Spacetime is:
    # | ---->|
    # forward
    #       Ref1                    x₁ = 1            
    #        |
    #        |
    #       Ref2 --> Ref3               x₂ = N/2
    # | ----> |______| -----> |
    # 1      t₁   t₂=t₁+δt   Δt
    # | --------------------->|
    # sample

    N = model.N
    τ = measure_config.τ
    t₁ = measure_config.t₁
    t₂ = measure_config.t₂
    x₁ = measure_config.x₁
    x₂ = measure_config.x₂
    rng = measure_config.rng
    verbose = measure_config.verbose
    mode = measure_config.mode
    n_measure = _samples_per_layer(model)
    Δt = size(sample, 1) ÷ 2
    D = size(sample, 1)   # D is the number of layers, while Δt is the true time(# period), each time slice have two layers.

    @assert size(sample, 2) == n_measure "Sample size spatial dimension must be $n_measure, but got $(size(sample, 2))"
    @assert 1 <= t₁ <= t₂ <= Δt "Time slice t₁ must before time slice t₂, both must be in the range [1, $(Δt)]"
    @assert 1 <= x₁ <= x₂ <= N "Site index x₁ must be smaller than site index x₂, both must be in the range [1, $(N)]"
    @assert mode ∈ [:sample, :Born] "mode must be one of :sample, :Born" # It will only evolve according to the mode, even if sample is given.

    # Correlation type is determined by the spacetime separation (δt, δx)
    δt = t₂ - t₁ # if δt = 0, pure spatial correlation
    δx = abs(x₂ - x₁) # if δx = 0, pure temporal correlation

    # 1) forward is the steady state at time t₁
    state = forward
    sample_layer = BitMatrix(undef, (D, n_measure))
    sample_free_energy = zeros(Float32, D)
    final_state = state  # will be overwritten

    if δt > 0 && δx > 0 # 3 ref qubits, both spatial and temporal correlation, actually 3-point correlation.
        verbose && @info "t₁ = $(t₁), t₂ = $(t₂), x₁ = $(x₁), x₂ = $(x₂), 3 refs"

        # 2) add reference qubit 1 at x₁, and reference qubit 2 at x₂
        state1 = add_reference_qubits(model, state, x₁; verbose = verbose)
        state2 = add_reference_qubits(model, state1, x₂; verbose = verbose)

        # 3) t₁ → t₂ evolution, or δt
        config1 = MeasureConfig(
            τ = τ,
            t₂ = t₁+δt,
            rng = rng,
            mode = mode,
            t₁ = t₁+1,
            verbose = verbose,
            enable_τ_eff = false,
        )
        outcome1 =
            reference_bulk_evolution(model, state2, config1, sample[(2*t₁+1):(2*t₂), :])

        # 4) add reference qubit 3 at x₂
        state3 = add_reference_qubits(model, outcome1.state, x₂; verbose = verbose)

        # 5) t₂ → D evolution
        config2 = MeasureConfig(
            τ = τ,
            t₂ = Δt,
            rng = rng,
            mode = mode,
            t₁ = t₂+1,
            verbose = verbose,
            enable_τ_eff = true,
        )
        outcome2 = reference_bulk_evolution(model, state3, config2, sample[(2*t₂+1):end, :])

        final_state = outcome2.state

        sample_layer[(2*t₁+1):(2*t₂), :] .= outcome1.samples
        sample_layer[(2*t₂+1):end, :] .= outcome2.samples
        sample_free_energy[(2*t₁+1):(2*t₂)] .= outcome1.free_energys
        sample_free_energy[(2*t₂+1):end] .= outcome2.free_energys

    elseif δt == 0 # 2 ref qubits, pure 2-point spatial correlation
        verbose &&
            @info "x₁ = $(x₁), x₂ = $(x₂), δx = $(δx), at time slice t₁ = t₂ = $(t₁), 2 refs"

        # 2) add reference qubit 1 at x₁, and reference qubit 2 at x₂
        state1 = add_reference_qubits(model, state, x₁; verbose = verbose)
        state2 = add_reference_qubits(model, state1, x₂; verbose = verbose)

        # 3) t₁ → D evolution
        config2 = MeasureConfig(
            τ = τ,
            t₂ = Δt,
            rng = rng,
            mode = mode,
            t₁ = t₁+1,
            verbose = verbose,
            enable_τ_eff = true,
        )
        # Debug: verbose && @show size(sample),  Δt, t₁, t₂, size(sample[2*t₁+1:end, :])
        outcome2 = reference_bulk_evolution(model, state2, config2, sample[(2*t₁+1):end, :])

        final_state = outcome2.state
        sample_layer[(2*t₁+1):end, :] .= outcome2.samples
        sample_free_energy[(2*t₁+1):end] .= outcome2.free_energys

    elseif δx == 0 # 2 ref qubits, pure 2-point temporal correlation
        verbose &&
            @info "t₁ = $(t₁), t₂ = $(t₂), δt = $(δt), at site x₁ = x₂ = $(x₂), 2 refs"

        # 2) add reference qubit 1 at x₂ at time slice t₁
        state1 = add_reference_qubits(model, state, x₂; verbose = verbose)

        # 3) t₁ → t₂ evolution, or δt
        config1 = MeasureConfig(
            τ = τ,
            t₂ = t₁ + δt,
            rng = rng,
            mode = mode,
            t₁ = t₁+1,
            verbose = verbose,
            enable_τ_eff = false,
        )
        outcome1 =
            reference_bulk_evolution(model, state1, config1, sample[(2*t₁+1):(2*t₂), :])

        # 4) add reference qubit 2 at x₂ at time slice t₂
        verbose && @show typeof(outcome1.state), size(outcome1.state)
        state2 = add_reference_qubits(model, outcome1.state, x₂; verbose = verbose)

        # 5) t₂ → D evolution
        config2 = MeasureConfig(
            τ = τ,
            t₂ = Δt,
            rng = rng,
            mode = mode,
            t₁ = t₂+1,
            verbose = verbose,
            enable_τ_eff = true,
        )
        outcome2 = reference_bulk_evolution(model, state2, config2, sample[(2*t₂+1):end, :])

        final_state = outcome2.state
        sample_layer[(2*t₁+1):(2*t₂), :] .= outcome1.samples
        sample_layer[(2*t₂+1):end, :] .= outcome2.samples
        sample_free_energy[(2*t₁+1):(2*t₂)] .= outcome1.free_energys
        sample_free_energy[(2*t₂+1):end] .= outcome2.free_energys
    end

    return Measurement_outcome_bulk(
        final_state,
        sample_layer,
        sample_free_energy,
        zeros(Float32, 0),
    )
end

using FibonacciChain, ITensors, ITensorMPS, LinearAlgebra, Random
isdefined(@__MODULE__, :_FibArrayMPS) || include("../fibonacci_array_mps.jl")

function _fib_operators(model, sites, joint_sites, measured, strength, sign, backend)
    if backend == :array
        a = _fib_blocks(model, sites, strength, sign)
        b = _fib_blocks(model, sites, strength, !sign)
        return [(site, a, b) for site in measured]
    end
    return [(site, FibonacciChain._joint_measurement_operator_application(
        model, sites, joint_sites, site, strength, sign),
        FibonacciChain._joint_measurement_operator_application(
        model, sites, joint_sites, site, strength, !sign)) for site in measured]
end

function _fib_history!(half, state::MPS, model, ref)
    rho = reference_rdm(model, state)
    for (r, branch) in enumerate(_staggered_mps_branches(state, ref))
        weight = real(inner(branch, branch))
        weight > 0 || continue
        rmul!(branch, inv(sqrt(weight)))
        half[r] = ee_mps(branch, model.N÷2)
    end
    return rho ./ real(tr(rho))
end

# With the center inside this three-site block its tensor norm is the
# full branch norm. Split only the selected branch, then use the same
# right-to-left truncation as for the wrap-around MPO.
function _joint_bulk_candidates(joint, site, op_a, op_b)
    work = orthogonalize(joint, site)
    block = work[site] * work[site+1] * work[site+2]
    return work, apply(op_a, block), apply(op_b, block)
end

function _truncate_joint_branch!(candidate, probability, site, L; cutoff, maxdim)
    rmul!(candidate, inv(sqrt(probability)))
    support = 1 < site < L ? (site:site+2) : (1:L+1)
    truncate!(candidate; cutoff, maxdim, site_range=support)
    retained = norm(candidate)
    isfinite(retained) && retained > 0 || error("MPS truncation removed the selected state")
    rmul!(candidate, inv(retained))
    return max(0.0, 1 - retained^2)
end

function _staggered_event(joint::_FibArrayMPS, site, op_false, op_true, draw, fixed;
    cutoff, maxdim)
    candidate, _, cost, bit, discarded = _fib_event(joint, site, op_false, op_true;
        cutoff, maxdim) do a, b
        (isnothing(fixed) ? draw < a^2 : fixed, 0.0)
    end
    return candidate, cost, bit, discarded
end

function _staggered_event(joint::MPS, site, op_false, op_true, draw, fixed; cutoff, maxdim)
    L = length(joint) - 1
    if !isnothing(fixed)
        suppressed_vacuum = fixed
        candidate = apply(suppressed_vacuum ? op_false : op_true, joint; cutoff=0.0)
        probability = norm(candidate)^2
    elseif 1 < site < L
        candidate, a, b = _joint_bulk_candidates(joint, site, op_false, op_true)
        p_false = norm(a)^2
        suppressed_vacuum = draw < p_false
        probability = suppressed_vacuum ? p_false : norm(b)^2
        candidate[site:site+2, cutoff=0.0] = suppressed_vacuum ? a : b
    else
        candidate = apply(op_false, joint; cutoff=0.0)
        probability = norm(candidate)^2
        suppressed_vacuum = draw < probability
        if !suppressed_vacuum
            candidate = apply(op_true, joint; cutoff=0.0)
            probability = norm(candidate)^2
        end
    end
    isfinite(probability) && probability > 0 ||
        error("invalid branch probability at site $site")
    discarded_weight = _truncate_joint_branch!(
        candidate, probability, site, L; cutoff, maxdim)
    return candidate, -log(probability), suppressed_vacuum, discarded_weight
end

function _staggered_mps_branches(joint, ref)
    [MPS(vcat([joint[1] * ITensors.onehot(ref => r) * joint[2]], joint[3:end])) for r in 1:2]
end

function _staggered_mps_sector_state(ψ, Y, reference; cutoff, maxdim)
    ϕ = (1 + sqrt(5)) / 2
    yψ = apply(Y, ψ; cutoff, maxdim)
    reference == 1 && return add(yψ, inv(ϕ) * ψ; cutoff, maxdim) / sqrt(5)
    add(ϕ * ψ, -yψ; cutoff, maxdim) / sqrt(5)
end

function _staggered_mps_region_entropy(ψ, region)
    grouped = movesites(ψ, region, collect(1:length(region)); cutoff=1e-14)
    ee_mps(grouped, length(region))
end

function _staggered_mps_final(joint, sites, Y, ref; cutoff, maxdim, backend=:itensor)
    L = length(sites)
    width = L ÷ 4
    A, B, C = collect(1:width), collect(width+1:2width), collect(2width+1:3width)
    regions = [A, B, C, vcat(A,B), vcat(A,C), vcat(B,C), vcat(A,B,C)]
    branches = _staggered_mps_branches(joint, ref)
    weights = [real(inner(ψ, ψ)) for ψ in branches]
    y = fill(NaN, 2)
    profiles = fill(NaN, L-1, 2)
    entropies = fill(NaN, 7, 2)
    correlation = zeros(L, L)
    occupation_weight = 0.0
    for (r, ψ) in enumerate(branches)
        weights[r] > 0 || continue
        rmul!(ψ, inv(sqrt(weights[r])))
        y[r] = real(inner(ψ', Y, ψ))
        profiles[:,r] = anyon_eelis(AnyonModel(FibonacciAnyon(), L; pbc=true), ψ)
        entropies[:,r] = [_staggered_mps_region_entropy(ψ, region) for region in regions]
        τψ = _staggered_mps_sector_state(ψ, Y, 2; cutoff, maxdim)
        occupation_weight += weights[r] * real(inner(τψ, τψ))
        if backend == :array
            correlation .+= weights[r] .* _fib_occupation(τψ)
            continue
        end
        frame = map(sites) do site
            occupied = apply(op("Proj1", site), τψ; cutoff=0.0)
            _staggered_mps_sector_state(occupied, Y, 1; cutoff, maxdim)
        end
        for i in 1:L, j in 1:i
            correlation[i,j] += weights[r] * real(inner(frame[i], frame[j]))
        end
    end
    correlation = Matrix(Hermitian(correlation, :L))
    I3 = vec(sum(entropies[1:3,:]; dims=1) - sum(entropies[4:6,:]; dims=1) + entropies[7:7,:])
    (; final_subsystem_entropy=profiles, I3, I3_component_entropies=entropies,
        y_expectation=sum(weights[r] * y[r] for r in 1:2 if weights[r] > 0),
        y_expectation_by_reference=y, reference_weights=weights,
        occupation_correlation_tau=correlation, occupation_weight_tau=occupation_weight)
end

"""
    simulate_staggered_ssb_mps(L, λ_even, λ_odd, t; seed=1, outcomes=nothing,
                               cutoff=1e-12, maxdim=128, backend=:itensor)

Born sample or replay the periodic staggered circuit, applying the odd layer
first. The reference basis is |0⟩ for y=1 and |1⟩ for y=τ. Outcome bits label
the suppressed vacuum (true) or τ (false) channel, as in the exact code.
Born probabilities are evaluated before truncating the selected branch.
`outcomes` may be a complete record or a fixed prefix. A prefix is replayed while
advancing the seed RNG, then continued with Born sampling. The optional
`period_observer(period, reference_entropy, sector_probabilities, S_half)` inspects
in-memory arrays without saving a state checkpoint.
Use `backend=:array` for real MPS evolution with neighbor-conditioned gates.
The τ projection uses twice the evolution bond cap. For occupation correlations,
`:array` contracts the subsequent vacuum projection exactly on that truncated
state, while `:itensor` compresses each projected vector at twice the cap.
Check cutoff and bond dimension convergence before interpreting large systems.
"""
function simulate_staggered_ssb_mps(
    L::Int,
    λ_even::Real,
    λ_odd::Real,
    t::Int;
    seed::Int=1,
    outcomes::Union{Nothing,BitMatrix}=nothing,
    cutoff::Float64=1e-12,
    maxdim::Int=128,
    period_observer=nothing,
    backend::Symbol=:itensor,
)
    backend in (:itensor, :array) || throw(ArgumentError("expected :itensor or :array"))
    iseven(L) && L >= 4 || throw(ArgumentError("L must be even and at least 4"))
    t >= 0 || throw(ArgumentError("t must be nonnegative"))
    all(λ -> !isnan(λ) && λ >= 0, (λ_even, λ_odd)) ||
        throw(ArgumentError("layer strengths must be nonnegative"))
    maxdim >= 1 && cutoff >= 0 || throw(ArgumentError("invalid truncation settings"))
    replay_layers = isnothing(outcomes) ? 0 : size(outcomes,1)
    isnothing(outcomes) || (size(outcomes,2)==L÷2 && iseven(replay_layers) && replay_layers<=2t) ||
        throw(DimensionMismatch("outcomes must contain at most 2t complete layers with L/2 events"))
    rng = MersenneTwister(seed)
    model = AnyonModel(FibonacciAnyon(), L; pbc=true)
    ψ, sites = initial_mps(L)
    Y = topological_charge_mpo(sites; pbc=true)
    ref = Index(2, "Qubit,Site,n=ref")
    joint_sites = vcat([ref], sites)
    y1, yτ = (_staggered_mps_sector_state(ψ, Y, r; cutoff, maxdim) for r in 1:2)
    joint = add(FibonacciChain._embed_system_state_with_ancilla(y1, ref, 1),
        FibonacciChain._embed_system_state_with_ancilla(yτ, ref, 2); cutoff, maxdim)
    rmul!(joint, inv(sqrt(real(inner(joint, joint)))))

    operators = map(enumerate((λ_odd, λ_even))) do (layer, λ)
        sites_to_measure, layer_model, strength = FibonacciChain._obtain_measurement_config(
            model, layer + 1, min(Float64(λ), 1000.0))
        _fib_operators(layer_model, sites, joint_sites, sites_to_measure, strength, false, backend)
    end
    record = falses(2t, L÷2)
    reference_entropy = zeros(t+1)
    sector_probabilities = zeros(t+1, 2)
    S_half = fill(NaN, t+1, 2)
    sample_free_energy = zeros(2t)
    max_bond_dimension = maxlinkdim(joint)
    max_discarded_weight = 0.0
    backend == :array && (joint = _fib_array(joint))
    ρ = zeros(2,2)
    for period in 0:t
        if period > 0
            for layer in 1:2
                index = 2(period-1) + layer
                for (event, (site, op_false, op_true)) in enumerate(operators[layer])
                    # Replay consumes the same draw as a fresh event.
                    draw = rand(rng)
                    fixed = index <= replay_layers ? outcomes[index,event] : nothing
                    joint, cost, suppressed_vacuum, discarded_weight = _staggered_event(
                        joint, site, op_false, op_true, draw, fixed; cutoff, maxdim)
                    sample_free_energy[index] += cost
                    record[index,event] = suppressed_vacuum
                    max_discarded_weight = max(max_discarded_weight, discarded_weight)
                    max_bond_dimension = max(max_bond_dimension, _fib_maxdim(joint))
                end
            end
        end
        ρ = _fib_history!(view(S_half,period+1,:), joint, model, ref)
        reference_entropy[period+1] = ee(ρ)
        sector_probabilities[period+1,:] = real.(diag(ρ))
        isnothing(period_observer) || period_observer(period,reference_entropy,sector_probabilities,S_half)
    end

    backend == :array && (joint = _fib_itensor(joint, joint_sites))
    free_energy = vcat(0.0, cumsum(sample_free_energy[1:2:end] + sample_free_energy[2:2:end]))
    (; seed, reference_entropy, sector_probabilities, S_half, sample_free_energy, free_energy,
        _staggered_mps_final(joint, sites, Y, ref; cutoff, maxdim=2maxdim, backend)..., reference_density_matrix=ρ,
        outcomes=record, max_bond_dimension, max_discarded_weight)
end

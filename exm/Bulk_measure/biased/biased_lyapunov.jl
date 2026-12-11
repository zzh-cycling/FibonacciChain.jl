isdefined(@__MODULE__, :simulate_biased_smc) || include("biased_monitored_dynamics.jl")
isdefined(@__MODULE__, :StaggeredGateCache) || include("../staggered/staggered_ssb.jl")

"""
    biased_lyapunov_spectrum(population; n_states=5, sector=:all, frame_seed=0)

Replay the physical Kraus products of a `simulate_biased_smc` population with
the staggered bounded-block QR implementation. Bias changes the record measure;
no scalar exp(s*h/2) is added to the Kraus maps. `sector` restricts the QR frame,
not the sampling initial state. The weighted mean retains absorbing -Inf rank
losses. These are running QR estimates, not singular-value exponents.
Particles from one population are correlated; this function does not assign SEMs.
"""
function biased_lyapunov_spectrum(population; n_states::Int=5, sector::Symbol=:all,
    frame_seed::Integer=0, rank_rtol::Real=100eps(Float64), qr_block_strength::Real=8.0)
    L = population.L
    count = length(population.weights)
    count>0 && all(isfinite,population.weights) && minimum(population.weights)>=0 &&
        isapprox(sum(population.weights),1;atol=1e-10) || throw(ArgumentError("invalid population weights"))
    size(population.samples)==(2population.t,L÷2,count) || throw(DimensionMismatch("invalid records"))
    strengths = (atanh(population.gamma_odd),atanh(population.gamma_even))
    cache = StaggeredGateCache(L)
    exponents = fill(-Inf,n_states,population.t,count)
    ranks = zeros(Int,population.t,count)
    leakage = sector==:all ? nothing : zeros(population.t,count)
    for particle in 1:count
        spectrum = staggered_lyapunov_spectrum(L,strengths,BitMatrix(population.samples[:,:,particle]);
            n_states,sector,seed=frame_seed+particle-1,rank_rtol,qr_block_strength,gate_cache=cache,
            terminal_half_strength=population.terminal_half_strength)
        exponents[:,:,particle]=spectrum.lyapunov_exponents
        ranks[:,particle]=spectrum.numerical_rank
        isnothing(leakage) || (leakage[:,particle]=spectrum.sector_leakage)
    end
    mean_exponents = zeros(n_states,population.t)
    for particle in 1:count
        population.weights[particle]>0 || continue
        mean_exponents .+= population.weights[particle].*exponents[:,:,particle]
    end
    return (; lyapunov_exponents=exponents, average_lyapunov_exponents=mean_exponents,
        free_energy_spectrum=-mean_exponents,numerical_rank=ranks,sector_leakage=leakage,
        sector,frame_seed,rank_rtol,qr_block_strength,
        missing_value_convention="-Inf: absorbing projective rank loss, retained in the ensemble mean",
        method="physical_Kraus_running_QR_tilted_record_mean",time_unit="complete_odd_then_even_period")
end

"""Replay an existing compact/ensemble record file; no trajectory generation."""
function biased_lyapunov_spectrum(data::AbstractDict;kwargs...)
    gamma_even=haskey(data,"gamma_even") ? data["gamma_even"] : data["gamma"]
    gamma_odd=get(data,"gamma_odd",gamma_even)
    periods=haskey(data,"t") ? data["t"] : data["periods"]
    population=(;L=Int(data["L"]),t=Int(periods),samples=data["samples"],
        weights=data["weights"],gamma_even,gamma_odd,
        terminal_half_strength=get(data,"terminal_half_strength",false))
    return biased_lyapunov_spectrum(population;kwargs...)
end

biased_lyapunov_spectrum(path::AbstractString;kwargs...) =
    biased_lyapunov_spectrum(load(path);kwargs...)

"""
    simulate_biased_lyapunov(L, t; sector=:all, n_states=5, kwargs...)

Generate a tilted population and compute its weighted QR spectrum. For
`sector=:trivial` or `:tau`, project the all-zero sampling state into that sector
before SMC. This defines a sector-initialized ensemble with its own logZ; it is
different from resolving the QR frames on mixed-initial-state records.
Use `biased_lyapunov_spectrum(population; sector)` for the latter experiment.
"""
function simulate_biased_lyapunov(L::Int,t::Int;sector::Symbol=:all,n_states::Int=5,
    frame_seed::Integer=0,rank_rtol::Real=100eps(Float64),qr_block_strength::Real=8.0,
    initial_state=nothing,kwargs...)
    sector in (:all,:trivial,:tau) || throw(ArgumentError("invalid sector"))
    model=AnyonModel(FibonacciAnyon(),L;pbc=true)
    state=_biased_initial_state(anyon_basis(model),initial_state)
    if sector!=:all
        phi=(1+sqrt(5.0))/2
        ystate=topological_charge_map(model)*state
        state=sector==:trivial ? (ystate+inv(phi)*state)/sqrt(5) : (phi*state-ystate)/sqrt(5)
        norm(state)>1e-12 || error("initial state has no support in requested sector")
        state ./= norm(state)
    end
    # Validate before generating a potentially expensive population.
    dimension=sector==:all ? length(state) : topological_sector_dimension(model,sector)
    1<=n_states<=dimension || throw(ArgumentError("n_states exceeds sector dimension"))
    population=simulate_biased_smc(L,t;initial_state=state,kwargs...)
    spectrum=biased_lyapunov_spectrum(population;n_states,sector,frame_seed,rank_rtol,qr_block_strength)
    return (;population...,spectrum...,sampling_sector=sector)
end

isdefined(@__MODULE__, :simulate_biased_smc) || include("biased_monitored_dynamics.jl")
isdefined(@__MODULE__, :_staggered_mps_final) || include("../staggered/staggered_ssb_mps.jl")

function _biased_mps_initial(L,reference_charge;cutoff,maxdim)
    psi,sites=initial_mps(L)
    Y=topological_charge_mpo(sites;pbc=true)
    ref=Index(2,"Qubit,Site,n=ref")
    joint = if reference_charge
        one=_staggered_mps_sector_state(psi,Y,1;cutoff,maxdim)
        tau=_staggered_mps_sector_state(psi,Y,2;cutoff,maxdim)
        add(FibonacciChain._embed_system_state_with_ancilla(one,ref,1),
            FibonacciChain._embed_system_state_with_ancilla(tau,ref,2);cutoff,maxdim)
    else
        FibonacciChain._embed_system_state_with_ancilla(psi,ref,1)
    end
    rmul!(joint,inv(norm(joint)))
    return joint,sites,Y,ref
end

function _biased_mps_event(rng,state::_FibArrayMPS,op_plus,op_minus,field,site,L;
    cutoff,maxdim,fixed_sample=nothing)
    next,logC,cost,chosen,discarded = _fib_event(state,site,op_plus,op_minus;cutoff,maxdim) do np,nm
        isapprox(np^2+nm^2,1;atol=1e-8) || error("MPS branch probabilities do not sum to one")
        plus,correction = _biased_smc_choice(rng,np,nm,field)
        (isnothing(fixed_sample) ? plus : !fixed_sample, correction)
    end
    return next,logC,cost,!chosen,discarded
end

function _biased_mps_event(rng,state::MPS,op_plus,op_minus,field,site,L;
    cutoff,maxdim,fixed_sample=nothing)
    if 1 < site < L
        work, plus, minus = _joint_bulk_candidates(state, site, op_plus, op_minus)
    else
        plus = apply(op_plus, state; cutoff=0.0)
        minus = apply(op_minus, state; cutoff=0.0)
    end
    np,nm=norm(plus),norm(minus)
    isapprox(np^2+nm^2,1;atol=1e-8) || error("MPS branch probabilities do not sum to one")
    chosen,logC=_biased_smc_choice(rng,np,nm,field)
    isnothing(fixed_sample) || (chosen=!fixed_sample)
    candidate,norm_branch=chosen ? (plus,np) : (minus,nm)
    norm_branch>0 || error("zero-probability MPS replay branch")
    cost=-2log(norm_branch)
    if 1 < site < L
        work[site:site+2, cutoff=0.0] = candidate
        candidate = work
    end
    discarded = _truncate_joint_branch!(candidate, norm_branch^2, site, L; cutoff, maxdim)
    return candidate,logC,cost,!chosen,discarded
end

"""
    simulate_biased_smc_mps(L,t; gamma_even, gamma_odd=gamma_even, beta=0,
        nparticles=1000, ess_threshold=0.5, reference_charge=false,
        cutoff=1e-12, maxdim=128, terminal_half_strength=false, seed=1, backend=:itensor)

MPS population dynamics for the same globally tilted record ensemble as the
exact SMC. `reference_charge=true` tags the y=1/tau projections with one passive
reference; otherwise it is a product spectator and the system starts in |00...0>.
Kraus probabilities and the proposal correction are computed before truncation.
`max_discarded_weight` and `max_bond_dimension` diagnose the approximation;
vary cutoff/maxdim to check convergence, including during sector preparation.

Returns complete measurement records and genealogical FE, reference entropy,
posterior and half-chain EE histories. Resampling copies all these histories.
`average_reference_entropy` is the filtering (prefix-ensemble) mean;
`smoothed_reference_entropy` uses the final weights on surviving histories and
belongs to the full-horizon ensemble. Errors require independent populations.
`sector_probabilities` stores the reference diagonal; it labels physical charge
sectors only when `reference_charge=true`. `S_half` is conditional on that reference.
`samples` optionally replays one complete record (`nparticles=1`); its logZ is
NaN because a fixed record is not a Monte Carlo normalization estimate.
Use `backend=:array` for real neighbor-conditioned evolution. Observers receive
ITensorMPS snapshots and the returned states remain ITensorMPS objects.
As in staggered MPS, `:array` removes the second occupation projection's
truncation, so finite-bond-dimension correlations can differ.
All returned states are in-memory only; omit `states` when saving replay data.
"""
function simulate_biased_smc_mps(L::Int,t::Int;gamma_even::Real,
    gamma_odd::Real=gamma_even,beta::Real=0,h=nothing,nparticles::Int=1000,
    ess_threshold::Real=0.5,seed::Integer=1,reference_charge::Bool=false,
    cutoff::Real=1e-12,maxdim::Int=128,terminal_half_strength::Bool=false,
    samples=nothing,final_observables::Bool=true,period_observer=nothing,backend::Symbol=:itensor)
    backend in (:itensor,:array) || throw(ArgumentError("expected :itensor or :array"))
    L>=4 && iseven(L) && t>=0 || throw(ArgumentError("need even L>=4 and t>=0"))
    nparticles>0 && 0<=ess_threshold<=1 || throw(ArgumentError("invalid population parameters"))
    isfinite(cutoff) && cutoff>=0 && maxdim>=1 || throw(ArgumentError("invalid truncation parameters"))
    isnothing(samples) || (nparticles==1 && size(samples)==(2t,L÷2)) ||
        throw(ArgumentError("replay requires one particle and one complete record"))
    fields=_biased_fields(gamma_odd,gamma_even,beta,h)
    model=AnyonModel(FibonacciAnyon(),L;pbc=true)
    initial,sites,Y,ref=_biased_mps_initial(L,reference_charge;cutoff,maxdim)
    joint_sites=vcat([ref],sites)
    gates=Dict()
    states=backend==:array ? fill(_fib_array(initial),nparticles) : [deepcopy(initial) for _ in 1:nparticles]
    record=falses(2t,L÷2,nparticles)
    record_free_energy=zeros(nparticles)
    free_energy=zeros(t+1,nparticles)
    reference_entropy=zeros(t+1,nparticles)
    sector_probabilities=zeros(t+1,2,nparticles)
    S_half=fill(NaN,t+1,2,nparticles)
    average_reference_entropy=zeros(t+1)
    ess_history=zeros(2t)
    resampled_layers=Int[]
    weights=fill(inv(nparticles),nparticles)
    logweights=fill(-log(nparticles),nparticles)
    logZ=0.0
    max_discarded_weight=0.0
    max_bond_dimension=maxlinkdim(initial)
    rng=MersenneTwister(seed)
    for time in 0:t
        if time>0
            for parity in 1:2
                layer=2(time-1)+parity
                gamma=parity==1 ? gamma_odd : gamma_even
                terminal=terminal_half_strength && layer==2t
                lambda=atanh(gamma)
                terminal && (lambda/=2)
                field=terminal ? fields[parity]/2 : fields[parity]
                operators=get!(gates,(parity,lambda)) do
                    measured,layer_model,strength=FibonacciChain._obtain_measurement_config(
                        model,parity+1,min(Float64(lambda),1000.0))
                    _fib_operators(layer_model,sites,joint_sites,measured,strength,true,backend)
                end
                for (column,(site,op_plus,op_minus)) in enumerate(operators), particle in 1:nparticles
                    fixed=isnothing(samples) ? nothing : samples[layer,column]
                    state,logC,cost,bit,discarded=_biased_mps_event(rng,states[particle],
                        op_plus,op_minus,field,site,L;cutoff,maxdim,fixed_sample=fixed)
                    states[particle]=state
                    record[layer,column,particle]=bit
                    record_free_energy[particle]+=cost
                    logweights[particle]+=logC
                    max_discarded_weight=max(max_discarded_weight,discarded)
                    max_bond_dimension=max(max_bond_dimension,_fib_maxdim(state))
                end
                shift=maximum(logweights)
                weights=exp.(logweights.-shift)
                total=sum(weights)
                weights./=total
                logZ+=shift+log(total)
                logweights.-=shift+log(total)
                ess_history[layer]=inv(sum(abs2,weights))
                if layer<2t && _biased_should_resample(ess_history[layer],nparticles,ess_threshold)
                    parents=_biased_systematic_parents(rng,weights)
                    states=backend==:array ? states[parents] : [deepcopy(states[parent]) for parent in parents]
                    record=record[:,:,parents]
                    record_free_energy=record_free_energy[parents]
                    free_energy=free_energy[:,parents]
                    reference_entropy=reference_entropy[:,parents]
                    sector_probabilities=sector_probabilities[:,:,parents]
                    S_half=S_half[:,:,parents]
                    fill!(logweights,-log(nparticles));fill!(weights,inv(nparticles))
                    push!(resampled_layers,layer)
                end
            end
        end
        for particle in 1:nparticles
            rho=_fib_history!(view(S_half,time+1,:,particle),states[particle],model,ref)
            reference_entropy[time+1,particle]=ee(rho)
            sector_probabilities[time+1,:,particle]=real.(diag(rho))
            free_energy[time+1,particle]=record_free_energy[particle]
        end
        average_reference_entropy[time+1]=dot(weights,reference_entropy[time+1,:])
        if !isnothing(period_observer)
            snapshot=backend==:array ? [_fib_itensor(x,joint_sites) for x in states] : states
            period_observer(time,snapshot,copy(weights))
        end
    end
    backend==:array && (states=[_fib_itensor(x,joint_sites) for x in states])
    observables=final_observables ? [_staggered_mps_final(state,sites,Y,ref;
        cutoff,maxdim=2maxdim,backend) for state in states] : nothing
    return (;L,t,gamma_even,gamma_odd,beta,seed,reference_charge,cutoff,maxdim,
        terminal_half_strength,states,samples=record,weights,record_free_energy,
        free_energy,reference_entropy,sector_probabilities,S_half,average_reference_entropy,
        smoothed_reference_entropy=reference_entropy*weights,ess_history,resampled_layers,
        logZ=isnothing(samples) ? logZ : NaN,max_discarded_weight,max_bond_dimension,
        final_observables=observables,h_odd=fields[1],h_even=fields[2],
        sample_convention="true: suppressed vacuum; false: suppressed tau",
        time_unit="complete_odd_then_even_period",
        sampling_mode=isnothing(samples) ? "SMC_local_tilted_proposal" : "fixed_record_replay")
end

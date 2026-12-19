isdefined(@__MODULE__, :simulate_biased_smc) || include("biased_monitored_dynamics.jl")
isdefined(@__MODULE__, :reference_correlation_summary) || include("../../reference_correlations.jl")
isdefined(@__MODULE__, :_reference_pair_entropies) || include("../reference_pair.jl")

"""
    biased_reference_sample(L, separation, seed; gamma_even, gamma_odd=gamma_even,
        beta=0, warmup, final_periods, nparticles=1000, ess_threshold=0.5)

SMC for the two-reference copy circuit, including the warmup and both insertions
in the tilted record ensemble. At zero separation the probes are antipodal;
otherwise both probe site L/2+1. Bias is normalized over this circuit's complete
horizon, so an unprobed physical record ensemble cannot be substituted.
Returns each surviving particle's record, MI and final weight. Their weighted
mean, not a mean of resampled particles without weights, is `correlation`.
"""
function biased_reference_sample(L::Int,separation::Int,seed::Int;
    gamma_even::Real,gamma_odd::Real=gamma_even,beta::Real=0,h=nothing,
    warmup::Int,final_periods::Int,nparticles::Int=1000,ess_threshold::Real=0.5,
    terminal_half_strength::Bool=false,parallel_particles::Bool=false)
    min(warmup,separation,final_periods)>=0 || throw(ArgumentError("negative time"))
    iseven(L) && L>=4 || throw(ArgumentError("need even L>=4"))
    model=AnyonModel(FibonacciAnyon(),L;pbc=true)
    basis=anyon_basis(model)
    initial=reshape(_biased_initial_state(basis,nothing),length(basis),1)
    x1=separation==0 ? 1 : L÷2+1
    x2=L÷2+1
    bits1 = [Bool(path[L-x1+1]) for path in basis]
    bits2 = x1 == x2 ? bits1 : [Bool(path[L-x2+1]) for path in basis]
    function insert(time,state)
        time==warmup && (state=_copy_reference_bit(state, bits1))
        time==warmup+separation && (state=_copy_reference_bit(state, bits2))
        return state
    end
    total=warmup+separation+final_periods
    population=simulate_biased_smc(L,total;gamma_even,gamma_odd,beta,h,seed,
        nparticles,ess_threshold,initial_state=initial,state_transform=insert,terminal_half_strength,parallel_particles)
    entropies=zeros(3,nparticles)
    for (i,state) in enumerate(population.states)
        entropies[:,i]=collect(_reference_pair_entropies(state))
    end
    correlations=vec(entropies[1,:]+entropies[2,:]-entropies[3,:])
    return (;population...,beta,warmup,separation,final_periods,x1,x2,
        reference_entropies=entropies,correlations,
        correlation=dot(population.weights,correlations),insertion="copy",
        initial_state="all_zero_fusion_path",circuit="biased_odd_then_even",
        time_unit="complete_odd_then_even_period",sample_convention="true: suppressed vacuum; false: suppressed tau")
end

"""
Independent seeds label entire SMC populations, not particles. Bootstrap pairs
whole population estimates across spatial and temporal probes. The standard
cylinder crossing formula for alpha is a scaling assumption, not a guarantee.
Records are stored as one bounded ensemble per population/probe on the compute host.
"""
function run_biased_correlation_scan(L,gamma,beta,warmup,final_periods,
    separations,seeds,output;nparticles::Int=1000,ess_threshold::Real=0.5,
    bootstrap_samples::Int=1000)
    seeds=collect(seeds);separations=collect(separations)
    length(seeds)>=2 && allunique(seeds) || throw(ArgumentError("need independent population seeds"))
    !isempty(separations) && issorted(separations) && allunique(separations) &&
        all(>(0),separations) || throw(ArgumentError("need sorted unique positive separations"))
    ispath(output) && error("output already exists")
    mkpath(output)
    spatial=zeros(length(seeds));temporal=zeros(length(seeds),length(separations))
    for (i,seed) in enumerate(seeds), (j,separation) in enumerate([0;separations])
        result=biased_reference_sample(L,separation,seed;gamma_even=gamma,beta,
            warmup,final_periods,nparticles,ess_threshold)
        j==1 ? (spatial[i]=result.correlation) : (temporal[i,j-1]=result.correlation)
        saved=(;(key=>value for (key,value) in pairs(result) if key!=:states)...)
        jldsave(joinpath(output,"dt$(separation)_population$(seed).jld2"),true;saved...)
    end
    summary=reference_correlation_summary(L,separations,spatial,temporal;bootstrap_samples)
    jldsave(joinpath(output,"averaged.jld2");seeds,gamma,beta,nparticles,ess_threshold,
        uncertainty_unit="independent_SMC_population",summary...)
    return summary
end

if abspath(PROGRAM_FILE)==@__FILE__
    length(ARGS)==11 || error("Usage: L gamma beta warmup final_periods dt_csv population_seed_start population_seed_end nparticles ess_threshold output")
    L=parse(Int,ARGS[1]);gamma,beta=parse.(Float64,ARGS[2:3])
    warmup,final_periods=parse.(Int,ARGS[4:5])
    separations=parse.(Int,split(ARGS[6],','))
    seeds=parse(Int,ARGS[7]):parse(Int,ARGS[8])
    summary=run_biased_correlation_scan(L,gamma,beta,warmup,final_periods,separations,seeds,ARGS[11];
        nparticles=parse(Int,ARGS[9]),ess_threshold=parse(Float64,ARGS[10]))
    println("alpha=$(summary.alpha), independent-population SEM=$(summary.alpha_sem)")
end

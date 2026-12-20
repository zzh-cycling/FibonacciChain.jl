isdefined(@__MODULE__, :StaggeredGateCache) || include("staggered_ssb.jl")
isdefined(@__MODULE__, :reference_correlation_summary) || include("../../reference_correlations.jl")

function run_staggered_correlation_scan(L, λ_even, λ_odd, warmup, final_periods,
    separations, seeds, output; bootstrap_samples::Int = 1000,
)
    seeds = collect(seeds)
    separations = collect(separations)
    length(seeds) >= 2 && allunique(seeds) || error("Use at least two distinct seeds")
    !isempty(separations) && all(>(0), separations) && issorted(separations) &&
        allunique(separations) || error("Use sorted unique positive temporal separations")
    ispath(output) && error("Output already exists: $output; use a new directory")
    mkpath(output)
    spatial = zeros(length(seeds))
    temporal = zeros(length(seeds), length(separations))
    gate_cache = StaggeredGateCache(L)
    plan = _staggered_reference_plan(L, (λ_odd,λ_even), gate_cache)
    masks = _staggered_reference_masks(L, plan.basis)
    save_lock = ReentrantLock()
    Threads.@threads :dynamic for i in eachindex(seeds)
        seed = seeds[i]
        warmup_data = _staggered_reference_warmup(plan, warmup, seed, nothing)
        pair_buffers = ntuple(_ -> Matrix{Float64}(undef,length(plan.basis),4), 2)
        function save_sample(result)
            separation = result.separation
            if separation == 0
                spatial[i] = result.correlation
            else
                temporal[i,searchsortedfirst(separations,separation)] = result.correlation
            end
            saved = Base.structdiff(result, (; state=nothing))
            path = joinpath(output, "dt$(separation)_seed$(seed).jld2")
            lock(save_lock) do
                jldsave(path; saved...)
            end
            return nothing
        end
        # Spatial R1 is antipodal. Temporal R1 is always at L÷2+1.
        for probes in ((0,), separations)
            _staggered_reference_series(save_sample, L, (λ_odd,λ_even), probes, seed;
                warmup, final_periods, warmup_data, gate_cache, masks, pair_buffers)
        end
        println("Completed seed $seed ($(i)/$(length(seeds)))")
    end
    summary = reference_correlation_summary(L, separations, spatial, temporal; bootstrap_samples)
    jldsave(joinpath(output, "averaged.jld2"); seeds, summary...)
    return summary
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 9 || error("Usage: julia --project=. exm/Bulk_measure/staggered_corr_calculate.jl L lambda_even lambda_odd warmup final_periods dt_csv seed_start seed_end output_dir")
    L = parse(Int, ARGS[1])
    λ_even, λ_odd = parse.(Float64, ARGS[2:3])
    warmup, final_periods = parse.(Int, ARGS[4:5])
    separations = parse.(Int, split(ARGS[6], ','))
    seeds = parse(Int, ARGS[7]):parse(Int, ARGS[8])
    result = run_staggered_correlation_scan(L, λ_even, λ_odd, warmup, final_periods,
        separations, seeds, ARGS[9])
    println("alpha = $(result.alpha), bootstrap SEM = $(result.alpha_sem)")
end

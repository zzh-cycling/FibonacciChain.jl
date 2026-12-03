include("staggered_ssb.jl")
include("../reference_correlations.jl")

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 9 || error("Usage: julia --project=. exm/Bulk_measure/staggered_corr_calculate.jl L lambda_even lambda_odd warmup final_periods dt_csv seed_start seed_end output_dir")
    L = parse(Int, ARGS[1])
    λ_even, λ_odd = parse.(Float64, ARGS[2:3])
    warmup, final_periods = parse.(Int, ARGS[4:5])
    separations = parse.(Int, split(ARGS[6], ','))
    seeds = parse(Int, ARGS[7]):parse(Int, ARGS[8])
    gate_cache = StaggeredGateCache(L)
    generate = (dt, seed) -> staggered_reference_sample(L, λ_even, λ_odd, dt, seed;
        warmup, final_periods, gate_cache)
    result = run_reference_correlation_scan(generate, L, separations, seeds, ARGS[9])
    println("alpha = $(result.alpha), bootstrap SEM = $(result.alpha_sem)")
end

using Distributed
using FibonacciChain
using ITensorMPS, ITensors
using JLD2
using Statistics
using Random

const BORN_OBF_CONFIG = joinpath(@__DIR__, "config.jl")
@everywhere include($BORN_OBF_CONFIG)

# Different factorizations can retain different subspaces near the cutoff.
# Keep their trajectories separate, using the same flags for collection.
skip_identity_layers = "--skip-identity-layers" in ARGS
parity_mps = "--parity-mps" in ARGS
array_mps = parity_mps || "--array-mps" in ARGS
array_mps && skip_identity_layers && error("Choose only one MPS optimization")
lambda_args = filter(arg -> startswith(arg, "--lambda="), ARGS)
length(lambda_args) <= 1 || error("Specify --lambda=VALUE only once")
selected_lambda = isempty(lambda_args) ? nothing : parse(Float64, split(only(lambda_args), '=')[2])
isnothing(selected_lambda) || (isfinite(selected_lambda) && 0 <= selected_lambda) ||
    error("Expected a nonnegative finite coupling")
if array_mps
    backend = joinpath(@__DIR__, "obf_array_mps.jl")
    @everywhere include($backend)
end
@everywhere const OBF_PARITY_MPS = $parity_mps
@everywhere const OBF_ARRAY_MPS = $array_mps
@everywhere const OBF_SKIP_IDENTITY = $skip_identity_layers
@everywhere const OBF_MPS_ROOT = if OBF_PARITY_MPS
    "exm/data/OBF/Born_dynamics_records_parity_mps"
elseif OBF_ARRAY_MPS
    "exm/data/OBF/Born_dynamics_records_array_mps"
elseif OBF_SKIP_IDENTITY
    "exm/data/OBF/Born_dynamics_records_mps_skip_identity"
else
    "exm/data/OBF/Born_dynamics_records_mps"
end

@everywhere begin
    using FibonacciChain
    using ITensorMPS, ITensors
    using JLD2
    using Statistics
    using Random

    function samples_generate_OBF(
        L::Int64,
        τind::Int64,
        λ::Float64,
        index::Int64,
        χ::Int64 = 500,
    )
        τ = τlis[τind]
        try
            t, _, _ = get_born_dynamics_params(τind, L, λ)
            rng = MersenneTwister(index)

            model = obf_model(L, λ)
            config = MeasureConfig(
                τ = τ,
                mode = :Born,
                t₂ = t*L,
                rng = rng,
                cutoff = 1e-12,
                maxdim = χ,
            )

            mps_mo = if OBF_ARRAY_MPS
                obf_array_mps(model, config; parity=OBF_PARITY_MPS)
            else
                ψ, sites = evenparity_mps(L)
                bulk_evolution(model, sites, ψ, config; skip_identity_layers = OBF_SKIP_IDENTITY)
            end
            sample, sample_free_energy = mps_mo.samples, mps_mo.free_energys
            halfchain_EE_tlis = mps_mo.entanglement_entropys

            final_EElis = OBF_ARRAY_MPS ? mps_mo.final_EElis : anyon_eelis(model, mps_mo.state)

            save(
                "$OBF_MPS_ROOT/L$(L)/gammaind$(τind)/λ$(λ)/chi$(χ)/t$(t)_samples$(index)_chi$(χ).jld2",
                "sample",
                sample,
                "sample_free_energy",
                sample_free_energy,
                "seed",
                index,
                "halfchain_EE_tlis",
                halfchain_EE_tlis,
                "final_EElis",
                final_EElis,
            )

            return (L, τ, index, :success, nothing)
        catch e
            return (L, τ, index, :failed, e)
        end
    end

    function samples_collect(L::Int64, τind::Int64, λ::Float64, χ::Int64 = 500)
        t, _, _ = get_born_dynamics_params(τind, L, λ)
        dir_path = "$OBF_MPS_ROOT/L$(L)/gammaind$(τind)/λ$(λ)/chi$(χ)"
        existing_files = filter(
            f -> startswith(f, "t$(t)_samples") && endswith(f, "_chi$(χ).jld2"),
            readdir(dir_path),
        )
        samples_num = length(existing_files)
        samples_num > 0 || error("No records for t=$t in $dir_path")
        ensemble = Vector{BitMatrix}(undef, samples_num)
        ensemble_free_energy = Vector{Vector{Float32}}(undef, samples_num)
        ensemble_seed = zeros(samples_num)
        ensemble_EE_dynamics = zeros(samples_num, t * L)
        ensemble_final_EElis = zeros(samples_num, L-1)

        for (i, fname) in enumerate(existing_files)
            sample, sample_free_energy, seed, halfchain_EE_tlis, final_EElis = load(
                joinpath(dir_path, fname),
                "sample",
                "sample_free_energy",
                "seed",
                "halfchain_EE_tlis",
                "final_EElis",
            )
            ensemble[i] = sample
            ensemble_free_energy[i] = sample_free_energy
            ensemble_seed[i] = seed
            ensemble_EE_dynamics[i, :] = halfchain_EE_tlis
            ensemble_final_EElis[i, :] = final_EElis
        end

        bulk_meanEElis = mean(ensemble_final_EElis, dims = 1)[:]
        average_EE_tlis = mean(ensemble_EE_dynamics, dims = 1)[:]
        ensemble_stderr_EElis =
            (std(ensemble_final_EElis, dims = 1) ./ sqrt(samples_num))[:]
        stderr_EE_tlis = (std(ensemble_EE_dynamics, dims = 1) ./ sqrt(samples_num))[:]

        save(
            "$OBF_MPS_ROOT/L$(L)/gammaind$(τind)/λ$(λ)/ensemble_λ$(λ)_t$(t)_chi$(χ).jld2",
            "ensemble",
            ensemble,
            "ensemble_free_energy",
            ensemble_free_energy,
            "ensemble_seed",
            ensemble_seed,
            "average_EE_tlis",
            average_EE_tlis,
            "stderr_EE_tlis",
            stderr_EE_tlis,
            "bulk_meanEElis",
            bulk_meanEElis,
            "ensemble_stderr_EElis",
            ensemble_stderr_EElis,
        )
    end

    function process_data(L::Int64, τind::Int64, λ::Float64, χ::Int64 = 500)
        # timewindow, over t, need to times L
        τ = τlis[τind]
        t, _, start = get_born_dynamics_params(τind, L, λ)
        load_data_path = "$OBF_MPS_ROOT/L$(L)/gammaind$(τind)/λ$(λ)/ensemble_λ$(λ)_t$(t)_chi$(χ).jld2"
        # The measurement records can be much larger than the FE histories.
        data = jldopen(load_data_path, "r") do file
            Dict(k => file[k] for k in ("average_EE_tlis", "stderr_EE_tlis",
                "bulk_meanEElis", "ensemble_stderr_EElis", "ensemble_free_energy", "ensemble_seed"))
        end

        average_EE_tlis, stderr_EE_tlis = data["average_EE_tlis"], data["stderr_EE_tlis"]
        bulk_meanEElis, ensemble_stderr_EElis =
            data["bulk_meanEElis"], data["ensemble_stderr_EElis"]
        ensemble_free_energy, ensemble_seed =
            data["ensemble_free_energy"], data["ensemble_seed"]

        function check_duplicates(seeds)
            if length(seeds) != length(unique(seeds))
                duplicates = findall(x -> count(==(x), seeds) > 1, unique(seeds))
                duplicate_values = unique(seeds)[duplicates]
                println("WARNING: Found duplicate seeds: $duplicate_values")
                return true
            else
                println("No duplicate seeds found in $(length(seeds)) seeds.")
                return false
            end
        end

        # Check if there are duplicates in the ensemble_seed
        has_duplicates = check_duplicates(ensemble_seed)

        timewindow = collect(start*L:L*t-2)
        temp = hcat(ensemble_free_energy...)
        time_FElis = mean(temp, dims = 2)[:]
        time_FEstderr = (std(temp, dims = 2) ./ sqrt(size(temp, 2)))[:]
        reshaped_time_FElis = sum(reshape(time_FElis, 14, L*t), dims=1)[:]
        time_FElis_window = reshaped_time_FElis[timewindow]
        bulk_FE = mean(time_FElis_window) ./2 # S/2T
        bulk_FE_stderr = std(time_FElis_window ./2) / sqrt(length(time_FElis_window))

        save(
            "$OBF_MPS_ROOT/L$(L)/gammaind$(τind)/λ$(λ)/monitored_EE_FEdynamics_λ$(λ)_t$(t)_chi$(χ).jld2",
            "average_EE_tlis",
            average_EE_tlis,
            "stderr_EE_tlis",
            stderr_EE_tlis,
            "bulk_meanEElis",
            bulk_meanEElis,
            "ensemble_stderr_EElis",
            ensemble_stderr_EElis,
            "bulk_FE",
            bulk_FE,
            "bulk_FE_stderr",
            bulk_FE_stderr,
            "time_FEstderr",
            time_FEstderr,
            "time_FElis",
            time_FElis,
            "ensemble_seed",
            ensemble_seed,
        )
    end

    # define a wrapper function for pmap
    function process_task(task)
        L, τ_idx, λ, index, χ = task
        return samples_generate_OBF(L, τ_idx, λ, index, χ)
    end
end


if length(ARGS) == 0
    println("No arguments provided.")
    println(
        "Usage: julia -p N Born_dynamics_mps.jl mode L τ_idx χ [index_start index_end] [--lambda=VALUE] [--array-mps | --parity-mps | --skip-identity-layers]",
    )
    println("Example: julia -p 16 Born_dynamics_mps.jl 2 24 7 64 1 100 --lambda=0.5 --parity-mps")
else
    mode = parse(Int64, ARGS[1])
    if mode == 1
        L = parse(Int64, ARGS[2])
        τ_idx = parse(Int64, ARGS[3])
        χ = parse(Int64, ARGS[4])

        # Use the same coupling and backend flags for generation and collection.
        grid = isnothing(selected_lambda) ? λlis : [selected_lambda]
        couplings = filter(grid) do λ
            isdir("$OBF_MPS_ROOT/L$(L)/gammaind$(τ_idx)/λ$(λ)/chi$(χ)")
        end
        isempty(couplings) && error("No matching χ=$χ directories under $OBF_MPS_ROOT")
        println("Collecting λ = $couplings")
        tasklis = [(L, τ_idx, λ, χ) for λ in couplings]

        println("Total tasks: $(length(tasklis))")
        println("Number of workers: $(nworkers())")
        println("\nStarting parallel processing...")
        pmap(tasklis; batch_size = 1) do task
            samples_collect(task...)
            process_data(task...)
            nothing
        end
    elseif mode == 2
        L = parse(Int64, ARGS[2])
        τ_idx = parse(Int64, ARGS[3])
        χ = parse(Int64, ARGS[4])
        index_start = parse(Int64, ARGS[5])
        index_end = parse(Int64, ARGS[6])
        indexlis = collect(index_start:index_end)


        λlis_local = [something(selected_lambda, 0.0)]
        println("λ = $(only(λlis_local)), output root = $OBF_MPS_ROOT")
        println("=== Parallel Sample Generation (MPS) ===")
        println("L = $L, τ_idx = $τ_idx, χ = $χ")
        println("Sample index range: $(indexlis[1]) - $(indexlis[end])")
        println("Total tasks: $(length(indexlis))")
        println("Number of workers: $(nworkers())")

        for λ in λlis_local
            mkpath("$OBF_MPS_ROOT/L$(L)/gammaind$(τ_idx)/λ$(λ)/chi$(χ)")
        end
        # create task list
        taskslis =
            [(L, τ_idx, λ, indexlis[i], χ) for λ in λlis_local for i in eachindex(indexlis)]

        # Long trajectories need one seed per dispatch for load balancing.
        println("\nStarting parallel processing...")
        results = pmap(process_task, taskslis; batch_size = 1)

        # count successes and failures
        failed_tasks = [
            (L_res, τ_res, idx_res, error) for
            (L_res, τ_res, idx_res, status, error) in results if status != :success
        ]

        success_count = count(r -> r[4] == :success, results)
        failed_count = length(failed_tasks)

        # summary report
        println("\n=== Processing Complete ===")
        println("Total tasks: $(length(taskslis))")
        println("Successes: $success_count")
        println("Failures: $failed_count")

        if failed_count > 0
            println("\n=== Failed Task Details ===")
            for (i, (L_f, τ_f, idx_f, err)) in enumerate(failed_tasks)
                println("Failed $i: L=$L_f, τ=$τ_f, index=$idx_f")
                println("Error: $err")
            end
        end
    else
        error("Unknown mode: $mode")
    end
end

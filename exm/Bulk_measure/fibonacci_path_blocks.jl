# At high bit positions, consecutive paths often have the same local
# pattern. Cache runs for streaming updates without changing the order
# of any probability reductions. Keep indexed loops near the low bits.
struct _FibPathRuns
    pairs::Vector{NTuple{3,Int}}
    vacuum::Vector{UnitRange{Int}}
    tau::Vector{UnitRange{Int}}
end

function _fib_scalar_runs(rows)
    runs = UnitRange{Int}[]
    start = first(rows)
    for k in 2:length(rows)
        if rows[k] != rows[k-1]+1
            push!(runs,start:rows[k-1])
            start = rows[k]
        end
    end
    push!(runs,start:last(rows))
    return runs
end

function _fib_path_runs(zero, one, vacuum, tau)
    pairs = NTuple{3,Int}[]
    start = 1
    for k in 2:length(zero)
        if zero[k] != zero[k-1]+1 || one[k] != one[k-1]+1
            push!(pairs,(zero[start],one[start],k-start))
            start = k
        end
    end
    push!(pairs,(zero[start],one[start],length(zero)-start+1))
    return _FibPathRuns(pairs, _fib_scalar_runs(vacuum), _fib_scalar_runs(tau))
end

# With both neighboring fusion labels zero, 000 and 010 form a pair.
# The two lists have the same order because flipping the central bit adds
# the same integer to every 000 path. The other paths are scalar channels.
struct _FibPathBlocks
    zero::Vector{Int}
    one::Vector{Int}
    vacuum::Vector{Int}
    tau::Vector{Int}
    runs::Union{Nothing,_FibPathRuns}
end

function _fib_path_blocks(basis, L, site)
    # On the ring each paired pattern leaves L-3 open sites. The 101
    # pattern also forces both outer bits to zero. Count before allocating.
    pairs = FibonacciChain._open_path_count(L-3)
    nv = FibonacciChain._open_path_count(L-5)
    nt = length(basis) - 2pairs - nv
    zero, one = Vector{Int}(undef,pairs), Vector{Int}(undef,pairs)
    vacuum, tau = Vector{Int}(undef,nv), Vector{Int}(undef,nt)
    center = 1 << (L-site)
    neighbors = (1 << (L-mod1(site-1,L))) | (1 << (L-mod1(site+1,L)))
    a = b = v = t = 0
    for (i,path) in enumerate(basis)
        x = Int(path)
        controls = x & neighbors
        if !iszero(x & center)
            b += 1
            one[b] = i
        elseif iszero(controls)
            a += 1
            zero[a] = i
        elseif controls == neighbors
            v += 1
            vacuum[v] = i
        else
            t += 1
            tau[t] = i
        end
    end
    @assert a == b == pairs && v == nv && t == nt
    runs = 2 <= site <= L-8 ? _fib_path_runs(zero,one,vacuum,tau) : nothing
    return _FibPathBlocks(zero,one,vacuum,tau,runs)
end

# Every row belongs to exactly one block, so out may alias states.
function _fib_apply_blocks!(out, states, blocks, a, b, d, vacuum, tau, input_scale=1.0)
    runs = blocks.runs
    if !isnothing(runs)
        @inbounds for r in axes(states,2)
            for (i,j,n) in runs.pairs
                @simd for k in 0:n-1
                    x, y = states[i+k,r]*input_scale, states[j+k,r]*input_scale
                    out[i+k,r] = a*x + b*y
                    out[j+k,r] = d*y + b*x
                end
            end
            for rows in runs.vacuum
                @simd for i in rows
                    out[i,r] = vacuum*(states[i,r]*input_scale)
                end
            end
            for rows in runs.tau
                @simd for i in rows
                    out[i,r] = tau*(states[i,r]*input_scale)
                end
            end
        end
        return out
    end
    @inbounds for r in axes(states, 2)
        @simd for k in eachindex(blocks.zero)
            i, j = blocks.zero[k], blocks.one[k]
            x, y = states[i,r]*input_scale, states[j,r]*input_scale
            out[i,r] = a*x + b*y
            out[j,r] = d*y + b*x
        end
        @simd for k in eachindex(blocks.vacuum)
            i = blocks.vacuum[k]
            out[i,r] = vacuum*(states[i,r]*input_scale)
        end
        @simd for k in eachindex(blocks.tau)
            i = blocks.tau[k]
            out[i,r] = tau*(states[i,r]*input_scale)
        end
    end
    return out
end

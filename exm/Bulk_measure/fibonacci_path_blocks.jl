# With both neighboring fusion labels zero, 000 and 010 form a pair.
# The two lists have the same order because flipping the central bit adds
# the same integer to every 000 path. The other paths are scalar channels.
struct _FibPathBlocks
    zero::Vector{Int}
    one::Vector{Int}
    vacuum::Vector{Int}
    tau::Vector{Int}
end

function _fib_path_blocks(basis, L, site)
    gate = _FibPathBlocks(Int[], Int[], Int[], Int[])
    for (i,path) in enumerate(basis)
        left = path[L-mod1(site-1,L)+1]
        right = path[L-mod1(site+1,L)+1]
        if iszero(left | right)
            push!(iszero(path[L-site+1]) ? gate.zero : gate.one, i)
        else
            push!(iszero(left & right) ? gate.tau : gate.vacuum, i)
        end
    end
    @assert length(gate.zero) == length(gate.one)
    gate
end

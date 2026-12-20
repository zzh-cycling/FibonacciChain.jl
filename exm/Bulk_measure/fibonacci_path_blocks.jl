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
    # On the ring each paired pattern leaves L-3 open sites. The 101
    # pattern also forces both outer bits to zero. Count before allocating.
    pairs = FibonacciChain._open_path_count(L-3)
    nv = FibonacciChain._open_path_count(L-5)
    nt = length(basis) - 2pairs - nv
    gate = _FibPathBlocks(Vector{Int}(undef,pairs), Vector{Int}(undef,pairs),
        Vector{Int}(undef,nv), Vector{Int}(undef,nt))
    center = 1 << (L-site)
    neighbors = (1 << (L-mod1(site-1,L))) | (1 << (L-mod1(site+1,L)))
    a = b = v = t = 0
    for (i,path) in enumerate(basis)
        x = Int(path)
        controls = x & neighbors
        if !iszero(x & center)
            b += 1
            gate.one[b] = i
        elseif iszero(controls)
            a += 1
            gate.zero[a] = i
        elseif controls == neighbors
            v += 1
            gate.vacuum[v] = i
        else
            t += 1
            gate.tau[t] = i
        end
    end
    @assert a == b == pairs && v == nv && t == nt
    return gate
end

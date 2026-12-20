using FibonacciChain: _copy_reference_bit, _copy_reference_bit!, _reference_pair_entropies

# The spatial first probe is at site 1. Both temporal probes and the
# spatial second probe are at L÷2+1. Compute the masks once per scan.
function _reference_pair_masks(L, basis=anyon_basis(AnyonModel(FibonacciAnyon(),Int(L); pbc=true)))
    return (; spatial=[Bool(path[L]) for path in basis],
        temporal=[Bool(path[L-L÷2]) for path in basis])
end

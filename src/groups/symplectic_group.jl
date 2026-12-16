"""
    SymplecticGroup{𝔽,T}

The manifold of [real symplectic matrices](@extref `Manifolds.SymplecticMatrices`),
of size ``2n×2n`` for some ``n∈ℕ`` is given by

```math
$(_math(:Sp))(2n, ℝ) = $(_tex(:SetDef, "p ∈ ℝ^{2n×2n}", "p^$(_tex(:transp))J_{2n}p = J_{2n}", "big"))
```

where ``J_{2n} = $(_tex(:pmatrix, "0_n & I_n", "-I_n & 0_n"))`` denotes the [`SymplecticElement`](@extref `Manifolds.SymplecticElement`).

This yields the [`SymplecticGroup`](@ref) together with the [`MatrixMultiplicationGroupOperation`](@ref) as the group operation.

The corresponding Lie algebra is given by the [`HamiltonianMatrices`](@extref `Manifolds.HamiltonianMatrices`)

```math
$(_math(:sp))(2n, ℝ) = $(_tex(:SetDef, "X ∈ ℝ^{2n×2n}", "X^+ = -X", "big")),
```

where ``⋅^+`` denotes the [`symplectic_inverse`](@extref `Manifolds.symplectic_inverse`).

See [BendokatZimmermann:2021; Section 2](@cite) for more information.

# Constructor

    SymplecticGroup(m::Int, field::AbstractNumbers=ℝ; kwargs...)

Generate the symplectic group of ``m×m`` matrices, where the size ``m = 2n`` has to be even,
so for example `SymplecticGroup(4)` is ``$(_math(:Sp))(4, ℝ)``.
All keyword arguments in `kwargs...` are passed on to [`SymplecticMatrices`](@extref `Manifolds.SymplecticMatrices`).
"""
const SymplecticGroup{𝔽, T} = LieGroup{
    𝔽, MatrixMultiplicationGroupOperation, SymplecticMatrices{𝔽, T},
}

function SymplecticGroup(n::Int, field::AbstractNumbers = ℝ; kwargs...)
    S = SymplecticMatrices(n, field; kwargs...)
    return SymplecticGroup{field, typeof(S).parameters[2]}(
        S, MatrixMultiplicationGroupOperation()
    )
end

function Base.show(
        io::IO, ::SymplecticGroup{𝔽, ManifoldsBase.TypeParameter{Tuple{n}}}
    ) where {𝔽, n}
    return print(io, "SymplecticGroup($(2 * n), $(𝔽))")
end
function Base.show(io::IO, G::SymplecticGroup{𝔽, Tuple{Int}}) where {𝔽}
    size = get_parameter(G.manifold.size)[1]
    return print(io, "SymplecticGroup($(2 * size), $(𝔽); parameter=:field)")
end

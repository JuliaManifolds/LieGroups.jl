"""
    SpecialOrthogonalGroup{T}

The special orthogonal group ``$(_math(:SO))(n)`` is the Lie group consisting of the [`MatrixMultiplicationGroupOperation`](@ref) on the
manifold of rotations [`Rotations`](@extref `Manifolds.Rotations`).

# Constructor
    SpecialOrthogonalGroup(n::Int; kwargs...)

Generate the special orthogonal group ``$(_math(:SO))(n)``.
All keyword arguments in `kwargs...` are passed on to [`Rotations`](@extref `Manifolds.Rotations`) as well.
"""
const SpecialOrthogonalGroup{T} = LieGroup{
    ManifoldsBase.ℝ, MatrixMultiplicationGroupOperation, Rotations{T},
}

function SpecialOrthogonalGroup(n::Int; kwargs...)
    R = Rotations(n; kwargs...)
    return SpecialOrthogonalGroup{typeof(R).parameters[2]}(
        R, MatrixMultiplicationGroupOperation()
    )
end

@doc "$(_doc_exp_O2_id)"
ManifoldsBase.exp(::SpecialOrthogonalGroup{ManifoldsBase.TypeParameter{Tuple{2}}}, X)
@doc "$(_doc_exp_O2_id)"
ManifoldsBase.exp!(::SpecialOrthogonalGroup{ManifoldsBase.TypeParameter{Tuple{2}}}, g, X)

@doc "$(_doc_exp_O3_id)"
ManifoldsBase.exp(::SpecialOrthogonalGroup{ManifoldsBase.TypeParameter{Tuple{3}}}, X)
@doc "$(_doc_exp_O3_id)"
ManifoldsBase.exp!(::SpecialOrthogonalGroup{ManifoldsBase.TypeParameter{Tuple{3}}}, g, X)

@doc "$(_doc_exp_O4_id)"
ManifoldsBase.exp(::SpecialOrthogonalGroup{ManifoldsBase.TypeParameter{Tuple{4}}}, X)
@doc "$(_doc_exp_O4_id)"
ManifoldsBase.exp!(::SpecialOrthogonalGroup{ManifoldsBase.TypeParameter{Tuple{4}}}, g, X)

@doc "$(_doc_get_coordinates_On)"
ManifoldsBase.get_coordinates(
    G::SpecialOrthogonalGroup,
    ::Identity{MatrixMultiplicationGroupOperation},
    X,
    ::DefaultLieAlgebraOrthogonalBasis,
)

@doc "$(_doc_get_coordinates_On)"
ManifoldsBase.get_coordinates!(
    G::SpecialOrthogonalGroup,
    c,
    ::Identity{MatrixMultiplicationGroupOperation},
    X,
    ::DefaultLieAlgebraOrthogonalBasis,
)

@doc "$(_doc_get_vector_On)"
ManifoldsBase.get_vector(
    G::SpecialOrthogonalGroup,
    ::Identity{MatrixMultiplicationGroupOperation},
    c,
    ::DefaultLieAlgebraOrthogonalBasis,
)

@doc "$(_doc_get_vector_On)"
ManifoldsBase.get_vector!(
    G::SpecialOrthogonalGroup,
    X,
    ::Identity{MatrixMultiplicationGroupOperation},
    c,
    ::DefaultLieAlgebraOrthogonalBasis,
)

function identity_element(G::SpecialOrthogonalGroup)
    return identity_element(G, AbstractMatrix{Float64})
end
function identity_element(G::SpecialOrthogonalGroup, ::Type{<:AbstractMatrix{T}}) where {T}
    e = zeros(T, ManifoldsBase.representation_size(G)...)
    return identity_element!(G, e)
end

_inv!(G::SpecialOrthogonalGroup, k, g) = copyto!(G, k, transpose(g))


_doc_jacobian_exp_SO2 = """
    jacobian_exp(M::SpecialOrthogonalGroup{TypeParameter{Tuple{2}}}, X, ::DefaultLieAlgebraOrthogonalBasis)
    jacobian_exp!(M::SpecialOrthogonalGroup{TypeParameter{Tuple{2}}}, J, X, ::DefaultLieAlgebraOrthogonalBasis)

Compute Jacobian of the Lie group exponential in a basis of the Lie algebra on the [`SpecialOrthogonalGroup`](@ref)`(2)` manifold.

It is equal to matrix ``[1]``, see [SolaDerayAtchuthan:2021](@cite), Appendix A.
The same holds on the [`OrthogonalGroup`](@ref)`(2)`, which has the same Lie algebra.
"""

@doc "$(_doc_jacobian_exp_SO2)"
jacobian_exp(::SpecialOrthogonalGroup{ManifoldsBase.TypeParameter{Tuple{2}}}, X, basis = DefaultLieAlgebraOrthogonalBasis())

@doc "$(_doc_jacobian_exp_SO2)"
function jacobian_exp!(
        ::CommonUnitarySubGroup{ManifoldsBase.ℝ, ManifoldsBase.TypeParameter{Tuple{2}}}, J::AbstractMatrix, X, ::DefaultLieAlgebraOrthogonalBasis
    )
    J .= 1
    return J
end

_doc_jacobian_exp_SO3 = raw"""
    jacobian_exp(M::SpecialOrthogonalGroup{TypeParameter{Tuple{3}}}, X, ::DefaultLieAlgebraOrthogonalBasis)
    jacobian_exp!(M::SpecialOrthogonalGroup{TypeParameter{Tuple{3}}}, J, X, ::DefaultLieAlgebraOrthogonalBasis)

Compute Jacobian of the Lie group exponential in a basis of the Lie algebra on the [`SpecialOrthogonalGroup`](@ref)`(3)` manifold. The formula reads

````math
J = 𝕀 + \frac{\cos(θ) - 1}{θ^2} X + \frac{θ - \sin(θ)}{θ^3} X^2,
````

where ``θ = \frac{1}{\sqrt{2}}\lVert X \rVert`` is the rotation angle of `X`.
It is adapted from [Chirikjian:2012](@cite), Eq. (10.86), to `LieGroups.jl` conventions.
The same holds on the [`OrthogonalGroup`](@ref)`(3)`, which has the same Lie algebra.
"""

@doc "$(_doc_jacobian_exp_SO3)"
jacobian_exp(M::SpecialOrthogonalGroup{ManifoldsBase.TypeParameter{Tuple{3}}}, X, basis = DefaultLieAlgebraOrthogonalBasis())

@doc "$(_doc_jacobian_exp_SO3)"
function jacobian_exp!(::CommonUnitarySubGroup{ManifoldsBase.ℝ, ManifoldsBase.TypeParameter{Tuple{3}}}, J::AbstractMatrix, X, ::DefaultLieAlgebraOrthogonalBasis)
    θ = sqrt(X[3, 2]^2 + X[1, 3]^2 + X[2, 1]^2)
    if θ < 1.0e-4
        # series of (cos(θ) - 1)/θ² and (θ - sin(θ))/θ³, whose closed forms lose their digits near 0;
        # the omitted terms θ⁴/720 and θ⁴/5040 are below 1e-18 for θ < 1e-4
        a = -1 / 2 + θ^2 / 24
        b = 1 / 6 - θ^2 / 120
    else
        # cos(θ) - 1 = -2sin²(θ/2) avoids the cancellation for small θ
        a = -2 * (sin(θ / 2) / θ)^2
        b = (θ - sin(θ)) / θ^3
    end
    copyto!(J, I)
    J .+= a .* X .+ b .* (X^2)
    return J
end

@doc "$(_doc_log_O2_id)"
ManifoldsBase.log(::SpecialOrthogonalGroup{ManifoldsBase.TypeParameter{Tuple{2}}}, g)

@doc "$(_doc_log_O2_id)"
ManifoldsBase.log!(::SpecialOrthogonalGroup{ManifoldsBase.TypeParameter{Tuple{2}}}, X, g)

@doc "$(_doc_log_O3_id)"
ManifoldsBase.log(::SpecialOrthogonalGroup{ManifoldsBase.TypeParameter{Tuple{3}}}, g)

@doc "$(_doc_log_O3_id)"
ManifoldsBase.log!(::SpecialOrthogonalGroup{ManifoldsBase.TypeParameter{Tuple{3}}}, X, g)

@doc "$(_doc_log_O4_id)"
ManifoldsBase.log(::SpecialOrthogonalGroup{ManifoldsBase.TypeParameter{Tuple{4}}}, g)

@doc "$(_doc_log_O4_id)"
ManifoldsBase.log!(::SpecialOrthogonalGroup{ManifoldsBase.TypeParameter{Tuple{4}}}, X, g)

#
# Since the manifold also uses the Lie algebra to represent tangent vectors push forward and pull back are the identity.
pull_back_tangent!(::CommonUnitarySubGroup, Y, g, X; kwargs...) = copyto!(Y, X)
push_forward_tangent!(::CommonUnitarySubGroup, Y, g, X; kwargs...) = copyto!(Y, X)

function Base.show(io::IO, G::SpecialOrthogonalGroup)
    size = get_parameter(G.manifold.size)[1]
    return print(io, "SpecialOrthogonalGroup($(size))")
end
function Base.show(io::IO, G::SpecialOrthogonalGroup{Tuple{Int}})
    size = get_parameter(G.manifold.size)[1]
    return print(io, "SpecialOrthogonalGroup($(size); parameter=:field)")
end

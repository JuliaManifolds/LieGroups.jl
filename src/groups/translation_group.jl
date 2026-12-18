"""
    TranslationGroup{𝔽,T}

The translation group ``$(_math(:T))(n)`` is the Lie group consisting of
the [`AdditionGroupOperation`](@ref) on some [`Euclidean`](@extref `Manifolds.Euclidean`) space.

# Constructor
    TranslationGroup(n₁,...,nᵢ; kwargs...)

Generate the translation group on ``𝔽^{n₁,…,nᵢ}`` = `Euclidean(n₁,...,nᵢ; field=𝔽)`,
which is isomorphic to the group itself. All keyword arguments in `kwargs...`
are passed on to [`Euclidean`](@extref `Manifolds.Euclidean`) as well.

We denote the Lie algebra of ``$(_math(:T))(n)`` by ``$(_math(:t))(n)``.
"""
const TranslationGroup{𝔽, T} = LieGroup{𝔽, AdditionGroupOperation, Euclidean{𝔽, T}}

function TranslationGroup(n::Int...; kwargs...)
    Rn = Euclidean(n...; kwargs...)
    return TranslationGroup{typeof(Rn).parameters...}(Rn, AdditionGroupOperation())
end

@doc raw"""
    injectivity_radius(G::TranslationGroup)

Return the injectivity radius on the [`TranslationGroup`](@ref) `G`, which is ``∞``,
since the Lie group exponential is the identity map.
"""
ManifoldsBase.injectivity_radius(::TranslationGroup) = Inf

# Euclidean space is flat
ManifoldsBase.is_flat(::TranslationGroup) = true

function Base.show(io::IO, G::TranslationGroup{𝔽}) where {𝔽}
    size = get_parameter(G.manifold.size)
    return print(io, "TranslationGroup($(join(size, ", ")); field=$(𝔽))")
end
function Base.show(io::IO, G::TranslationGroup{𝔽, <:Tuple}) where {𝔽}
    size = get_parameter(G.manifold.size)
    return print(io, "TranslationGroup($(join(size, ", ")); field=$(𝔽), parameter=:field)")
end

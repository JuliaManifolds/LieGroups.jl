"""
    UnitaryGroup{𝔽, T}

The unitary group ``$(_math(:U))(n)`` is the Lie group consisting of the [`MatrixMultiplicationGroupOperation`](@ref) on the
manifold of unitary matrices [`UnitaryMatrices`](@extref `Manifolds.GeneralUnitaryMatrices`) with absolute value of the determinant equal to one.

# Constructor
    UnitaryGroup(n::Int, 𝔽::AbstractNumbers=ℂ; kwargs...)

Generate unitary group ``$(_math(:U))(n)``.
All keyword arguments in `kwargs...` are passed on to [`UnitaryMatrices`](@extref `Manifolds.GeneralUnitaryMatrices`) as well.
"""
const UnitaryGroup{𝔽, T} = LieGroup{
    𝔽, MatrixMultiplicationGroupOperation, UnitaryMatrices{𝔽, T},
}

function UnitaryGroup(n::Int, 𝔽::AbstractNumbers = ManifoldsBase.ℂ; kwargs...)
    U = UnitaryMatrices(n, 𝔽; kwargs...)
    return UnitaryGroup{𝔽, typeof(U).parameters[2]}(U, MatrixMultiplicationGroupOperation())
end

# Ad(g)[X] = gXg^{-1} for unit quaternions as numbers
function Base.adjoint(
        ::UnitaryGroup{ℍ, ManifoldsBase.TypeParameter{Tuple{1}}}, g::Number, X::Number
    )
    return g * (X / g)
end

function ManifoldsBase.check_size(
        ::UnitaryGroup{ℍ, ManifoldsBase.TypeParameter{Tuple{1}}}, g::Number
    )
    return nothing
end
function ManifoldsBase.check_size(
        ::UnitaryGroup{ℍ, ManifoldsBase.TypeParameter{Tuple{1}}}, g, X::Number
    )
    return nothing
end

function _compose(
        ::UnitaryGroup{ℍ, ManifoldsBase.TypeParameter{Tuple{1}}}, g::Number, h::Number
    )
    return g * h
end

function conjugate(
        G::UnitaryGroup{ℍ, ManifoldsBase.TypeParameter{Tuple{1}}}, g::Number, h::Number
    )
    return g * h * inv(G, g)
end

# the differentials of the multiplication for unit quaternions as numbers
function diff_conjugate(
        ::UnitaryGroup{ℍ, ManifoldsBase.TypeParameter{Tuple{1}}},
        g::Number, h::Number, X::Number,
    )
    return g * (X / g)
end
function diff_left_compose(
        ::UnitaryGroup{ℍ, ManifoldsBase.TypeParameter{Tuple{1}}},
        g::Number, h::Number, X::Number,
    )
    return (h \ X) * h
end
function diff_right_compose(
        ::UnitaryGroup{ℍ, ManifoldsBase.TypeParameter{Tuple{1}}},
        g::Number, h::Number, X::Number,
    )
    return X
end

function Base.exp(
        ::UnitaryGroup{ManifoldsBase.ℍ, ManifoldsBase.TypeParameter{Tuple{1}}}, X::Number
    )
    return exp(X)
end
function Base.exp(
        ::UnitaryGroup{ManifoldsBase.ℍ, ManifoldsBase.TypeParameter{Tuple{1}}},
        g::Number,
        X::Number,
    )
    return g * exp(X)
end
function ManifoldsBase.exp!(
        ::UnitaryGroup{ManifoldsBase.ℍ, ManifoldsBase.TypeParameter{Tuple{1}}}, g, X
    )
    g .= exp.(X)
    return g
end

function identity_element(
        ::UnitaryGroup{ManifoldsBase.ℍ, ManifoldsBase.TypeParameter{Tuple{1}}},
        ::Type{<:Quaternion{T}},
    ) where {T}
    return Quaternions.quat(one(T))
end

function identity_element(
        G::UnitaryGroup{ManifoldsBase.ℍ, ManifoldsBase.TypeParameter{Tuple{1}}},
        ::Type{Matrix{T}},
    ) where {T <: Quaternion}
    return fill(identity_element(G, T), 1, 1)
end

_inv(::UnitaryGroup, g) = adjoint(g)
_inv!(G::UnitaryGroup, h, g) = copyto!(G, h, adjoint(g))

function inv_left_compose(
        ::UnitaryGroup{ℍ, ManifoldsBase.TypeParameter{Tuple{1}}}, g::Number, h::Number
    )
    return g \ h
end
function inv_right_compose(
        ::UnitaryGroup{ℍ, ManifoldsBase.TypeParameter{Tuple{1}}}, g::Number, h::Number
    )
    return g / h
end

function lie_bracket(
        ::LieAlgebra{
            𝔽, MatrixMultiplicationGroupOperation,
            <:UnitaryGroup{ℍ, ManifoldsBase.TypeParameter{Tuple{1}}},
        },
        X::Number, Y::Number,
    ) where {𝔽}
    return X * Y - Y * X
end

function Base.log(
        ::UnitaryGroup{ManifoldsBase.ℍ, ManifoldsBase.TypeParameter{Tuple{1}}}, g::Number
    )
    return log(g)
end
function Base.log(
        G::UnitaryGroup{ManifoldsBase.ℍ, ManifoldsBase.TypeParameter{Tuple{1}}},
        g::Number,
        h::Number,
    )
    return log(inv(G, g) * h)
end
function ManifoldsBase.log!(
        ::UnitaryGroup{ManifoldsBase.ℍ, ManifoldsBase.TypeParameter{Tuple{1}}}, X, g
    )
    X .= log.(g)
    return X
end
function ManifoldsBase.log!(
        G::UnitaryGroup{ManifoldsBase.ℍ, ManifoldsBase.TypeParameter{Tuple{1}}},
        X,
        ::Identity{MatrixMultiplicationGroupOperation},
    )
    X .= quat(0.0)
    return X
end
#
#
# A common type for all 4 groups: O, SO, SU, U, because they share quite some implementations
# Stored in this, since this is the most generic case
#
"""
    CommonUnitarySubGroup{𝔽,T}

A constant that allows to refer to several subgroups of ``$(_math(:U))(n)`` for
implementations where
* certain subgroups real/complex share a common implementation, e.g. for the same sizes `T` usually via [`TypeParameter`](@extref `ManifoldsBase.TypeParameter`)
* certain functions are the same for all sizes `T` as long as the field `𝔽` is the same
"""
const CommonUnitarySubGroup{𝔽, T} = LieGroup{
    𝔽, MatrixMultiplicationGroupOperation, <:GeneralUnitaryMatrices{𝔽, T},
}

#
#
# A common type for the Lie algebras of all 4 groups: O, SO, SU, U
# Stored in this, since this is the most generic case
#
"""
    CommonUnitarySubAlgebra{𝔽,T}

A constant that allows to refer to several sub Algebras of ``$(_math(:u))(n)`` for
implementations where
* certain sub algebras real/complex share a common implementation, e.g. for the same sizes `T` usually via [`TypeParameter`](@extref `ManifoldsBase.TypeParameter`)
* certain functions are the same for all sizes `T` as long as the field `𝔽` is the same
"""
const CommonUnitarySubAlgebra{𝔽, T} = LieAlgebra{
    𝔽, MatrixMultiplicationGroupOperation, <:CommonUnitarySubGroup{𝔽, T},
}

function Base.show(
        io::IO, ::UnitaryGroup{ManifoldsBase.ℂ, ManifoldsBase.TypeParameter{Tuple{n}}}
    ) where {n}
    return print(io, "UnitaryGroup($(n))")
end
function Base.show(io::IO, M::UnitaryGroup{ManifoldsBase.ℂ, Tuple{Int}})
    n = ManifoldsBase.get_parameter(M.manifold.size)[1]
    return print(io, "UnitaryGroup($(n); parameter=:field)")
end
function Base.show(
        io::IO, ::UnitaryGroup{ManifoldsBase.ℍ, ManifoldsBase.TypeParameter{Tuple{n}}}
    ) where {n}
    return print(io, "UnitaryGroup($(n), ℍ)")
end
function Base.show(io::IO, G::UnitaryGroup{ManifoldsBase.ℍ, Tuple{Int}})
    n = ManifoldsBase.get_parameter(G.manifold.size)[1]
    return print(io, "UnitaryGroup($(n), ℍ; parameter=:field)")
end

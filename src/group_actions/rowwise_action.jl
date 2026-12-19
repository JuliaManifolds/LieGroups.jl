"""
    RowwiseGroupAction{A<:AbstractGroupActionType} <: AbstractGroupActionType

A type for an action that applies a group action row-wise on a manifold, where a row-wise
interpretation makes sense, e.g. a matrix-manifold.

# Fields
* `action::A`: The group action to be applied row-wise.

# Constructor
    RowwiseGroupAction(action::AbstractGroupActionType)
"""
struct RowwiseGroupAction{A <: AbstractGroupActionType} <: AbstractGroupActionType
    action::A
end

function apply(::GroupAction{RowwiseGroupAction{LeftMultiplicationGroupAction}}, g, p)
    return transpose(g * transpose(p))
end
function apply!(a::GroupAction{<:RowwiseGroupAction}, q, g, p)
    b = GroupAction(a.type.action, a.group, a.manifold)
    foreach((qrow, prow) -> apply!(b, qrow, g, prow), eachrow(q), eachrow(p))
    return q
end

function diff_group_apply!(
        ::GroupAction{RowwiseGroupAction{LeftMultiplicationGroupAction}},
        Y,
        ::Identity{MatrixMultiplicationGroupOperation},
        p,
        X,
    )
    if Base.mightalias(Y, X) || Base.mightalias(Y, p)
        return Y .= p * transpose(X)
    end
    return mul!(Y, p, transpose(X))
end

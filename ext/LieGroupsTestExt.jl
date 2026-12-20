module LieGroupsTestExt
using LieGroups, Test
using ManifoldsBase
using Manifolds: AbstractMetric
using Test, Random
using LinearAlgebra: I

# === Test single functions ===
#
#
# --- A
"""
    LieGroups.Test.test_adjoint(G::AbstractLieGroup, g, X; kwargs...)

Test  `adjoint` function for a given Lie group element `g` and a Lie Algebra vector `X`

# Keyword arguments
* `test_aliased::Bool=test_mutating`: test aliased input on the mutating variants.
* `expected=missing` provide the value expected. If none is provided, the
  default from `diff_conjugate` is used
* `test_mutating::Bool=true`: test the mutating functions
"""
function LieGroups.Test.test_adjoint(
        G::AbstractLieGroup, g, X;
        expected = missing, test_mutating::Bool = true, test_aliased::Bool = test_mutating
    )
    @testset "adjoint" begin
        v = ismissing(expected) ? diff_conjugate(G, g, identity_element(G, typeof(g)), X) : expected
        𝔤 = LieAlgebra(G)
        Y1 = adjoint(G, g, X)
        @test is_point(𝔤, Y1)
        if test_mutating
            Y2 = copy(𝔤, X)
            adjoint!(G, Y2, g, X)
            @test isapprox(𝔤, Y1, Y2)
            if test_aliased
                Y3 = copy(𝔤, X)
                adjoint!(G, Y3, g, Y3)
                @test isapprox(𝔤, Y1, Y3)
            end
        end
        @test isapprox(𝔤, Y1, v)
    end
    return nothing
end

"""
    LieGroups.Test.test_apply(A::GroupAction, g, p; expected=missing)

Test  `apply`.

# Keyword arguments
* `atol::Real=0`: the absolute tolerance for the comparisons.
* `test_aliased::Bool=test_mutating`: test aliased input on the mutating variants.
* `expected=missing`: the result of the application of the group action.
* `test_mutating::Bool=true`: test the mutating functions
"""
function LieGroups.Test.test_apply(
        A::GroupAction, g, p;
        atol::Real = 0, expected = missing, test_mutating::Bool = true, test_aliased::Bool = test_mutating
    )
    return @testset "apply" begin
        q1 = apply(A, g, p)
        M = base_manifold(A)
        @test is_point(M, q1)
        if test_mutating
            q2 = copy(M, p)
            apply!(A, q2, g, p)
            @test isapprox(M, q1, q2; atol = atol)
            if test_aliased
                q3 = copy(M, p)
                apply!(A, q3, g, q3)
                @test isapprox(M, q1, q3; atol = atol)
            end
        end
        !ismissing(expected) && @test isapprox(M, q1, expected; atol = atol)
    end
end
#
#
# --- C
"""
    LieGroups.Test.test_compose(G::AbstractLieGroup, g, h; kwargs...)

Test  `compose` for given Lie group elements `g`, `h`.

# Keyword arguments

* `atol::Real=0`: the absolute tolerance for the tests of zero-vectors
* `test_aliased::Bool=test_mutating`: test aliased input on the mutating variants.
* `test_identity::Bool=true`: test that composing with the identity yields the other argument (requires `identity_element`)
* `test_inverse::Bool=true`: test that `g^{-1}g` is the identity (requires `inv`, `inv!`, and `is_identity`)
* `test_mutating::Bool=true`: test the mutating functions
"""
function LieGroups.Test.test_compose(
        G::AbstractLieGroup, g, h;
        atol::Real = 0,
        test_inverse::Bool = true, test_identity::Bool = true, test_mutating::Bool = true, test_aliased::Bool = test_mutating,
    )
    @testset "compose" begin
        k1 = compose(G, g, h)

        #test associativity
        a1 = compose(G, compose(G, g, k1), h)
        a2 = compose(G, g, compose(G, k1, h))
        @test isapprox(G, a1, a2; atol = atol)

        if test_mutating
            k2 = copy(G, g)
            compose!(G, k2, g, h)
            @test isapprox(G, k1, k2)
        end
        if test_inverse
            for g_ in [g, h]
                g_inv = inv(G, g_)
                k1 = compose(G, g_inv, g_)
                @test is_identity(G, k1; atol = atol)
                if test_mutating
                    compose!(G, k2, g_inv, g_)
                    @test isapprox(G, k1, k2; atol = atol)
                    @test is_identity(G, k2; atol = atol)
                end
            end
        end
        if test_identity
            for g_ in [g, h]
                for e in [Identity(G), identity_element(G, typeof(g))]
                    @test isapprox(G, compose(G, g_, e), g_; atol = atol)
                    @test isapprox(G, compose(G, e, g_), g_; atol = atol)
                end
            end
        end
        if test_identity && test_mutating
            for g_ in [g, h]
                for e in [Identity(G), identity_element(G, typeof(g))]
                    k1 = compose(G, g_, e)
                    compose!(G, k2, g_, e)
                    @test isapprox(G, k1, k2; atol = atol)
                    k1 = compose(G, e, g_)
                    compose!(G, k2, e, g_)
                    @test isapprox(G, k1, k2; atol = atol)
                end
            end
            e = Identity(G)
            k3 = copy(G, g)
            compose!(G, k3, e, e)
            @test is_identity(G, k3; atol = atol)
        end
        if test_mutating && test_aliased
            gg = compose(G, g, g)
            # alias left input and output
            k4 = copy(G, g)
            compose!(G, k4, k4, g)
            @test isapprox(G, k4, gg; atol = atol)
            # alias right input and output
            k5 = copy(G, g)
            compose!(G, k5, g, k5)
            @test isapprox(G, k5, gg; atol = atol)
            # alias all three
            k6 = copy(G, g)
            compose!(G, k6, k6, k6)
            @test isapprox(G, k6, gg; atol = atol)
        end
    end
    return nothing
end

"""
    LieGroups.Test.test_conjugate(G::AbstractLieGroup, g, h; expected=missing)

Test  `conjugate`.

# Keyword arguments
* `expected=missing`: the result of the conjugate with a concrete expected result.
* `test_default::Bool=true`: since the conjugate can be computed using
  `compose` and `inv`, this test checks that this default provides the same result
* `test_mutating::Bool=true`: test the mutating functions
* `test_aliased::Bool=test_mutating`: test aliased input on the mutating variants.
"""
function LieGroups.Test.test_conjugate(
        G::AbstractLieGroup, g, h;
        expected = missing, test_default::Bool = true, test_mutating::Bool = true, test_aliased::Bool = test_mutating,
    )
    @testset "conjugate" begin
        k1 = conjugate(G, g, h)
        @test is_point(G, k1, true)
        if test_mutating
            k2 = copy(G, g)
            conjugate!(G, k2, g, h)
            @test isapprox(G, k1, k2)
            if test_aliased
                k3 = copy(G, g)
                conjugate!(G, k3, k3, h)
                @test isapprox(G, k1, k3)
                k4 = copy(G, h)
                conjugate!(G, k4, g, k4)
                @test isapprox(G, k1, k4)
            end
        end
        if !ismissing(expected)
            @test isapprox(G, k1, expected)
        end
        if test_default
            @test isapprox(G, k1, compose(G, g, compose(G, h, inv(G, g))))
        end
    end
    return nothing
end

"""
    LieGroups.Test.test_copyto(G::AbstractLieGroup, g)

Test that `copyto!` works also when copying over an `Identity`.

The point `g` can be any point _but_ the `identity_element`.
The group has to be a mutating one, that is, not work on isbit types.
"""
function LieGroups.Test.test_copyto(G::AbstractLieGroup, g)
    @testset "copyto!" begin
        k = copy(G, g)
        e = Identity(G)
        copyto!(G, k, e)
        # also check that this holds both ways
        @test isapprox(G, k, Identity(G))
        @test isapprox(G, Identity(G), k)
        # Test that copying back also works
        copyto!(G, k, g)
        @test isapprox(G, k, g)
        # copy into identity only works if provided the identity
        @test copyto!(G, e, Identity(G)) == e
        # but then also always returns e
        copyto!(G, k, e)
        @test copyto!(G, e, k) == e
        # and fails if the point to copy in is not (numerically) e
        @test_throws DomainError copyto!(G, e, g)
        return nothing
    end
end

#
#
# --- D
"""
    LieGroups.Test.test_diff_apply(A::GroupAction, g, p, X; expected=missing)

Test  `diff_apply`.

# Keyword arguments
* `atol::Real=0`: the absolute tolerance for the comparisons.
* `expected=missing`: the result of the differential of the group action.
* `test_aliased::Bool=test_mutating`: test aliased input on the mutating variants.
* `test_mutating::Bool=true`: test the mutating functions
"""
function LieGroups.Test.test_diff_apply(
        A::GroupAction, g, p, X;
        atol::Real = 0, expected = missing, test_mutating::Bool = true, test_aliased::Bool = test_mutating
    )
    return @testset "diff_apply" begin
        Y1 = diff_apply(A, g, p, X)
        M = base_manifold(A)
        q = apply(A, g, p)
        @test is_vector(M, q, Y1; error = :error)
        if test_mutating
            Y2 = copy(M, p, X)
            diff_apply!(A, Y2, g, p, X)
            @test isapprox(M, q, Y1, Y2; atol = atol)
            if test_aliased
                Y3 = copy(M, p, X)
                diff_apply!(A, Y3, g, p, Y3)
                @test isapprox(M, q, Y1, Y3; atol = atol)
            end
        end
        !ismissing(expected) && @test isapprox(M, q, Y1, expected; atol = atol)
    end
end

"""
    LieGroups.Test.test_diff_group_apply(A::GroupAction, g, p, X; expected=missing)

Test  `diff_group_apply`.

# Keyword arguments
* `atol::Real=0`: the absolute tolerance for the comparisons.
* `expected=missing`: the result of the differential with respect to the group element.
* `test_aliased::Bool=test_mutating`: test aliased input on the mutating variants.
* `test_mutating::Bool=true`: test the mutating functions
"""
function LieGroups.Test.test_diff_group_apply(
        A::GroupAction, g, p, X;
        atol::Real = 0, expected = missing, test_mutating::Bool = true, test_aliased::Bool = test_mutating
    )
    return @testset "diff_group_apply" begin
        Y1 = diff_group_apply(A, g, p, X)
        G = base_lie_group(A)
        M = base_manifold(A)
        q = apply(A, g, p)
        @test is_vector(M, q, Y1; error = :error)
        𝔤 = LieAlgebra(G)
        if test_mutating
            Y2 = zero_vector(M, q)
            diff_group_apply!(A, Y2, g, p, X)
            @test isapprox(M, q, Y1, Y2; atol = atol)
            if test_aliased
                Y3 = copy(𝔤, X)
                diff_group_apply!(A, Y3, g, p, Y3)
                @test isapprox(M, q, Y1, Y3; atol = atol)
            end
        end
        e = Identity(G)
        # the identity acts trivially, so the base point is p
        @test is_vector(M, p, diff_group_apply(A, e, p, X))
        !ismissing(expected) && @test isapprox(M, q, Y1, expected; atol = atol)
    end
end

"""
    LieGroups.Test.test_diff_inv(G::AbstractLieGroup, g, X; expected=missing)

Test  `diff_inv`.

# Keyword arguments
* `expected=missing`: the result of the differential of the inverse, if not provided,
  only consistency between the allocating and the in-place variant is checked.
* `test_aliased::Bool=test_mutating`: test aliased input on the mutating variants.
* `test_mutating::Bool=true`: test the mutating functions
"""
function LieGroups.Test.test_diff_inv(
        G::AbstractLieGroup, g, X;
        expected = missing, test_mutating::Bool = true, test_aliased::Bool = test_mutating
    )
    return @testset "diff_inv" begin
        𝔤 = LieAlgebra(G)
        # Check that at identity it is in the Lie algebra
        Ye = diff_inv(G, identity_element(G, typeof(g)), X)
        @test is_point(𝔤, Ye; error = :error)
        Y1 = diff_inv(G, g, X)
        if test_mutating
            Y2 = zero_vector(𝔤, typeof(X))
            Y2 = diff_inv!(G, Y2, g, X)
            @test isapprox(𝔤, Y1, Y2)
            if test_aliased
                Y3 = copy(𝔤, X)
                diff_inv!(G, Y3, g, Y3)
                @test isapprox(𝔤, Y1, Y3)
            end
        end
        if !ismissing(expected)
            @test isapprox(𝔤, Y1, expected)
        end
    end
end

"""
    LieGroups.Test.test_diff_left_compose(G::AbstractLieGroup, g, h, X; expected=missing)

Test  `diff_left_compose`.

# Keyword arguments
* `expected=missing`: the result of the differential of the compose's left argument,
  if not provided, only consistency between the allocating and the in-place variant is checked.
* `test_aliased::Bool=test_mutating`: test aliased input on the mutating variants.
* `test_mutating::Bool=true`: test the mutating functions
"""
function LieGroups.Test.test_diff_left_compose(
        G::AbstractLieGroup, g, h, X;
        expected = missing, test_mutating::Bool = true, test_aliased::Bool = test_mutating
    )
    return @testset "diff_left_compose" begin
        𝔤 = LieAlgebra(G)
        Ye = diff_left_compose(G, identity_element(G, typeof(g)), h, X)
        @test is_point(𝔤, Ye; error = :error)
        Ye2 = diff_left_compose(G, Identity(G), h, X)
        @test isapprox(𝔤, Ye, Ye2)
        # check that in-place and allocating agree
        Y1 = diff_left_compose(G, g, h, X)
        @test is_point(𝔤, Y1; error = :warn)
        if test_mutating
            Y2 = zero_vector(𝔤, typeof(X))
            diff_left_compose!(G, Y2, g, h, X)
            @test isapprox(LieAlgebra(G), Y1, Y2)
            if test_aliased
                Y3 = copy(LieAlgebra(G), X)
                diff_left_compose!(G, Y3, g, h, Y3)
                @test isapprox(LieAlgebra(G), Y1, Y3)
            end
        end
        if !ismissing(expected)
            @test isapprox(LieAlgebra(G), Y1, expected)
        end
    end
end

"""
    LieGroups.Test.test_diff_right_compose(G::AbstractLieGroup, g, h, X; expected=missing)

Test  [`diff_right_compose`](@ref).

# Keyword arguments
* `expected=missing`: the result of the differential of the compose's right argument,
  if not provided, only consistency between the allocating and the in-place variant is checked.
* `test_aliased::Bool=test_mutating`: test aliased input on the mutating variants.
* `test_mutating::Bool=true`: test the mutating functions
"""
function LieGroups.Test.test_diff_right_compose(
        G::AbstractLieGroup, g, h, X;
        expected = missing, test_mutating::Bool = true, test_aliased::Bool = test_mutating
    )
    return @testset "diff_right_compose" begin
        𝔤 = LieAlgebra(G)
        Ye = diff_right_compose(G, identity_element(G, typeof(g)), h, X)
        @test is_point(𝔤, Ye; error = :error)
        Ye2 = diff_right_compose(G, Identity(G), h, X)
        @test isapprox(𝔤, Ye, Ye2)
        # check that in-place and allocating agree
        Y1 = diff_right_compose(G, g, h, X)
        @test is_point(𝔤, Y1; error = :warn)
        if test_mutating
            Y2 = zero_vector(𝔤, typeof(X))
            diff_right_compose!(G, Y2, g, h, X)
            @test isapprox(𝔤, Y1, Y2)
            if test_aliased
                Y3 = copy(𝔤, X)
                diff_right_compose!(G, Y3, g, h, Y3)
                @test isapprox(𝔤, Y1, Y3)
            end
        end
        if !ismissing(expected)
            @test isapprox(𝔤, Y1, expected)
        end
    end
end
"""
    LieGroups.Test.test_diff_conjugate(G::AbstractLieGroup, g, h, X; kwargs...)

Test  `diff_conjugate`.

# Keyword arguments
* `atol::Real=sqrt(eps(real(number_eltype(X))))`: the absolute tolerance for the tests
* `expected=missing`: the result of `diff_conjugate(G, g, h, X)`,
  if not provided, only consistency between the allocating and the in-place variant is checked.
* `test_mutating::Bool=true`: test the mutating functions
"""
function LieGroups.Test.test_diff_conjugate(
        G::AbstractLieGroup,
        g,
        h,
        X;
        expected = missing,
        test_mutating::Bool = true,
        atol::Real = sqrt(eps(real(number_eltype(X)))),
    )
    𝔤 = LieAlgebra(G)
    @testset "diff_conjugate" begin
        Y1 = diff_conjugate(G, g, h, X)
        @test is_point(𝔤, Y1; error = :error, atol = atol)
        if test_mutating
            Y2 = zero_vector(𝔤, typeof(X))
            diff_conjugate!(G, Y2, g, h, X)
            @test isapprox(𝔤, Y1, Y2; atol = atol)
        end
        if !ismissing(expected)
            @test isapprox(𝔤, Y1, expected; atol = atol)
        end
        return nothing
    end
end
#
#
# --- E
"""
    LieGroups.Test.test_exp_log(G::AbstractLieGroup, g, h, X)

Test  `exp` and `log` for given Lie group elements `g`, `h` and
a vector `X` from the Lie Algebra.

!!! note
    This function requires `is_point(G, g)` and `is_point(LieAlgebra(G), X)` to be implemented

# Keyword arguments

* `atol::Real=0`: the absolute tolerance for the tests of zero-vectors
* `test_aliased::Bool=test_mutating`: test aliased input on the mutating variants.
* `test_exp::Bool=true`: test the exponential map yields a point on `G`
* `test_log::Bool=true`: test the logarithmic map.
* `test_mutating::Bool=true`: test the mutating functions
"""
function LieGroups.Test.test_exp_log(
        G::AbstractLieGroup,
        g,
        h,
        X;
        atol::Real = 0,
        test_exp::Bool = true,
        test_mutating::Bool = true,
        test_aliased::Bool = test_mutating,
        test_log::Bool = true,
    )
    @testset "(Lie group) exp & log" begin
        𝔤 = LieAlgebra(G)
        e = Identity(G)
        if test_exp
            # Lie group exp
            k1 = exp(G, X)
            if test_mutating
                k2 = copy(G, g)
                exp!(G, k2, X)
                @test isapprox(G, k1, k2)
            end
            @test is_point(G, k1; error = :error, atol = atol)
            # exp
            k1 = exp(G, g, X)
            if test_mutating
                k2 = copy(G, g)
                exp!(G, k2, g, X)
                @test isapprox(G, k1, k2, atol = atol)
                if test_aliased
                    @testset "Aliased Input" begin
                        k3 = identity_element(G, typeof(g))
                        exp!(G, k3, k3, X)
                        # compare to two steps with allocations
                        k4 = identity_element(G, typeof(g))
                        k4 = exp(G, k4, X)
                        @test isapprox(G, k4, k3, atol = atol)
                        # and a second time to avoid that this was just due starting at the identity
                        exp!(G, k3, k3, X)
                        k4 = exp(G, k4, X)
                        @test isapprox(G, k4, k3, atol = atol)
                    end
                end
            end
            @test is_point(G, k1; error = :error, atol = atol)
        end
        if test_log
            # Lie group log
            Y1 = log(G, g)
            if test_mutating
                Y2 = zero_vector(𝔤, typeof(X))
                log!(G, Y2, g)
                @test isapprox(𝔤, Y1, Y2; atol = atol)
                log!(G, Y2, e)
                @test isapprox(𝔤, Y2, 0 * Y2; atol = atol)
            end
            @test is_point(𝔤, Y1; error = :error)
            @test norm(𝔤, log(G, Identity(G))) ≈ 0 atol = atol
            @test norm(𝔤, log(G, g, g)) ≈ 0 atol = atol
            @test norm(𝔤, log(G, h, h)) ≈ 0 atol = atol
            # log
            Y1 = log(G, g, h)
            @test is_point(𝔤, Y1; error = :error, atol = atol)
            Y3 = zero_vector(𝔤, typeof(X))
            @test isapprox(𝔤, Y3, log(G, e, typeof(X)); atol = atol)
            if test_mutating
                Y2 = zero_vector(𝔤, typeof(X))
                log!(G, Y2, g, h)
                @test isapprox(𝔤, Y1, Y2)
                log!(G, Y2, e, e)
                @test isapprox(𝔤, Y2, zero_vector(𝔤, typeof(X)))
                log!(G, Y3, e)
                @test isapprox(G, e, Y3, log(G, e, typeof(Y3)); atol = atol)
            end
            @test isapprox(𝔤, log(G, g, g), Y3; atol = atol)
            @test isapprox(𝔤, log(G, h, h), Y3; atol = atol)
        end
        if test_exp && test_log
            # Lie group exp / log, check that they are inverses of each other
            k1 = exp(G, X)
            Y1 = log(G, k1)
            @test isapprox(𝔤, X, Y1; error = :error, atol = atol)
            if test_mutating
                k2 = copy(G, g)
                exp!(G, k2, X)
                Y2 = zero_vector(𝔤, typeof(X))
                log!(G, Y2, k2)
                @test isapprox(𝔤, Y1, Y2)
            end
            # exp / log at g, check that they are inverses of each other
            @test isapprox(G, exp(G, g, log(G, g, h)), h; atol = atol)
        end
    end
    return nothing
end

#
#
# --- H
"""
    LieGroups.Test.test_hat_vee(G::AbstractLieGroup, g, X; kwargs...)

Test `hat` and `vee` for given Lie group element `g` and a Lie Algebra vector `X`.

# Keyword arguments

* `expected_value=missing`: the expected value of `vee(𝔤, X)`
* `test_mutating::Bool=true`: test the mutating functions
* `test_vee::Bool=true`: test the vee function
* `test_hat::Bool=true`: test the hat function
"""
function LieGroups.Test.test_hat_vee(
        G::AbstractLieGroup,
        g,
        X;
        test_mutating::Bool = true,
        test_vee::Bool = true,
        test_hat::Bool = true,
        expected_value = missing,
    )
    @testset "hat & vee" begin
        𝔤 = LieAlgebra(G)
        if test_hat
            c = ismissing(expected_value) ? zeros(manifold_dimension(G)) : expected_value
            Y1 = hat(𝔤, c, typeof(X))
            @test is_vector(G, g, Y1; error = :error)
            !ismissing(expected_value) && @test isapprox(𝔤, X, Y1)
            if test_mutating
                Y2 = zero_vector(𝔤, typeof(Y1))
                hat!(𝔤, Y2, c)
                @test isapprox(𝔤, Y1, Y2)
            end
        end
        if test_vee
            c1 = vee(𝔤, X)
            if test_mutating
                c2 = similar(c1)
                vee!(𝔤, c2, X)
                @test c1 ≈ c2
            end
            if !ismissing(expected_value)
                @test c1 ≈ expected_value
            end
        end
        if test_hat && test_vee
            Y1 = hat(𝔤, vee(𝔤, X), typeof(X))
            @test isapprox(𝔤, X, Y1)
            if test_mutating
                Y2 = zero_vector(𝔤, typeof(Y1))
                c = zeros(manifold_dimension(G))
                vee!(𝔤, c, X)
                hat!(𝔤, Y2, c)
                @test isapprox(𝔤, Y1, Y2)
            end
        end
    end
    return nothing
end

#
#
# --- `I`

"""
    LieGroups.Test.test_identity_element(G::AbstractLieGroup; kwargs...)

Test the function `identity_element(G)` or `identity_element(G, T)`.

# Keyword arguments

* `expected_value=missing`: the expected value of the call to `identity_element`
* `identity_type=missing`: provide a type `T` to test `identity_element(G, T)`;
  the default `missing` calls the one-parameter version
* `test_mutating::Bool=true`: test the mutating functions
"""
function LieGroups.Test.test_identity_element(
        G::AbstractLieGroup;
        expected_value = missing,
        identity_type = missing,
        test_mutating::Bool = true,
    )
    @testset "identity element" begin
        if ismissing(identity_type)
            e = identity_element(G)
        else
            e = identity_element(G, identity_type)
        end
        if !ismissing(expected_value)
            @test e == expected_value
        end
        if test_mutating
            e2 = copy(G, e)
            identity_element!(G, e2)
            @test e == e2
        end
    end
    return nothing
end

"""
    LieGroups.Test.test_injectivity_radius(G::AbstractLieGroup; kwargs...)

Test the function `injectivity_radius`.

# Keyword arguments

* `expected=missing`: expected value for global injectivity radius.
"""
function LieGroups.Test.test_injectivity_radius(G::AbstractLieGroup; expected = missing)
    @testset "injectivity radius" begin
        if ismissing(expected)
            @test injectivity_radius(G) isa Real
            @test injectivity_radius(G) >= 0
        else
            @test injectivity_radius(G) == expected
        end
    end
    return nothing
end

"""
    LieGroups.Test.test_is_flat(G::AbstractLieGroup; kwargs...)

Test the function `is_flat`.

# Keyword arguments

* `expected=missing`: expected value for flatness.
"""
function LieGroups.Test.test_is_flat(G::AbstractLieGroup; expected = missing)
    @testset "is_flat" begin
        if ismissing(expected)
            @test is_flat(G) isa Bool
        else
            @test is_flat(G) == expected
        end
    end
    return nothing
end

"""
    LieGroups.Test.test_inv_compose(G::AbstractLieGroup, g, h; kwargs...)

Test the special functions combining inv and compose, `inv_left_compose` and `inv_right_compose`.
For these tests both `compose` and `inv` are required.

# Keyword arguments

* `expected_left=missing`: the expected value of ``g^{-1}∘h``, if not provided, it is computed with `compose` and `inv`
* `expected_right=missing`: the expected value of ``g∘h^{-1}``, if not provided, it is computed with `compose` and `inv`
* `test_left::Bool=true`: test ``g^{-1}∘h``
* `test_mutating::Bool=true`: test the mutating functions
* `test_right::Bool=true`: test ``g∘h^{-1}``
* `test_aliased::Bool=test_mutating`: test aliased input on the mutating variants.
"""
function LieGroups.Test.test_inv_compose(
        G::AbstractLieGroup,
        g,
        h;
        expected_left = missing,
        expected_right = missing,
        test_left::Bool = true,
        test_mutating::Bool = true,
        test_right::Bool = true,
        test_aliased::Bool = test_mutating,
    )
    @testset "test compose inv combinations" begin
        if test_left
            v = if ismissing(expected_left)
                compose(G, inv(G, g), h)
            else
                expected_left
            end
            @testset "g^{-1}∘h" begin
                k1 = inv_left_compose(G, g, h)
                @test isapprox(G, k1, v)
                if test_mutating
                    k2 = copy(G, g)
                    inv_left_compose!(G, k2, g, h)
                    @test isapprox(G, k1, k2)
                    if test_aliased
                        k3 = copy(G, g)
                        inv_left_compose!(G, k3, k3, h)
                        @test isapprox(G, k1, k3)
                        k4 = copy(G, h)
                        inv_left_compose!(G, k4, g, k4)
                        @test isapprox(G, k1, k4)
                    end
                end
            end
        end
        if test_right
            v = if ismissing(expected_right)
                compose(G, g, inv(G, h))
            else
                expected_right
            end
            @testset "g∘h^{-1}" begin
                k1 = inv_right_compose(G, g, h)
                @test isapprox(G, k1, v)
                if test_mutating
                    k2 = copy(G, g)
                    inv_right_compose!(G, k2, g, h)
                    @test isapprox(G, k1, k2)
                    if test_aliased
                        k3 = copy(G, g)
                        inv_right_compose!(G, k3, k3, h)
                        @test isapprox(G, k1, k3)
                        k4 = copy(G, h)
                        inv_right_compose!(G, k4, g, k4)
                        @test isapprox(G, k1, k4)
                    end
                end
            end
        end
    end
    return nothing
end

"""
    LieGroups.Test.test_inv(G::AbstractLieGroup, g)

Test the inverse function, both the allocating and the in-place variant,
and that the double inverse is the identity.

# Keyword arguments
* `test_aliased::Bool=test_mutating`: test aliased input on the mutating variants.
* `test_mutating::Bool=true`: test the mutating functions
* `test_identity::Bool=true`: test that `inv(e) == e`
* `expected=missing`: the expected value of `inv(G, g)`
* `atol::Real=0`: the absolute tolerance for the tests.
"""
function LieGroups.Test.test_inv(
        G::AbstractLieGroup,
        g;
        test_mutating::Bool = true,
        test_identity::Bool = true,
        test_aliased::Bool = test_mutating,
        expected = missing,
        atol::Real = 0
    )
    @testset "inv" begin
        k1 = inv(G, g)
        if !ismissing(expected)
            @test isapprox(G, k1, expected; atol)
        end
        @test is_point(G, k1; error = :error)
        g1 = inv(G, k1)
        @test isapprox(G, g, g1)
        if test_mutating
            k2 = copy(G, g)
            inv!(G, k2, g)
            @test isapprox(G, k1, k2)
            # continue in-place
            inv!(G, k2, k2)
            @test isapprox(G, k2, g)
            if test_aliased
                k3 = copy(G, k2)
                inv!(G, k3, k3)
                @test isapprox(G, k3, k1)
            end
        end
        if test_identity
            e = Identity(G)
            @test inv(G, e) === e
            if test_mutating
                e2 = copy(G, g)
                inv!(G, e2, identity_element(G, typeof(g)))
                @test is_identity(G, e2)
                e3 = copy(G, g)
                inv!(G, e3, e) # materialize identity
                @test is_identity(G, e3)
            end
        end
    end
    return nothing
end

"""
    LieGroups.Test.test_is_identity(G::AbstractLieGroup)

Test that the `Identity` returns that `is_identity` is true and that it is a point
"""
function LieGroups.Test.test_is_identity(G::AbstractLieGroup)
    @testset "Identity" begin
        e = Identity(G)
        @test is_point(G, e; error = :error)
        @test is_identity(G, e)
        e2 = Identity(LieGroups.Test.DummyOperation)
        @test !is_point(G, e2; error = :none)
        @test_throws DomainError !is_point(G, e2; error = :error)
        @test !is_identity(G, e2; error = :none)
    end
    return nothing
end

"""
    LieGroups.Test.test_inner(G::AbstractLieGroup, g, X, Y; expected=missing)

Test  `inner`.

# Keyword arguments
* `expected=missing`: the result of the inner product of `X` and `Y`.
  In any case, the nonnegativity of inner products of vectors with themselves is tested
  as well as consistency with the inner product called on the Lie group at `g`.
"""
function LieGroups.Test.test_inner(G::AbstractLieGroup, g, X, Y; expected = missing)
    return @testset "inner" begin
        𝔤 = LieAlgebra(G)
        v = inner(𝔤, X, Y)
        # Passthrough
        v2 = inner(G, g, X, Y)
        @test isapprox(v, v2)
        @test real(inner(𝔤, X, X)) ≥ 0
        @test real(inner(𝔤, Y, Y)) ≥ 0
        !ismissing(expected) && (@test isapprox(v, expected))
    end
end

#
#
# --- J
"""
    LieGroups.Test.test_jacobian_conjugate(G::AbstractLieGroup, g, h;
        basis=DefaultLieAlgebraOrthogonalBasis(),
        expected=missing,
        test_mutating=true,
        kwargs...
    )

Test  `jacobian_conjugate`.
The `kwargs...` are passed down to the `isapprox` check for the expected value
"""
function LieGroups.Test.test_jacobian_conjugate(
        G::AbstractLieGroup,
        g,
        h;
        basis = DefaultLieAlgebraOrthogonalBasis(),
        expected = missing,
        test_mutating::Bool = true,
        kwargs...,
    )
    @testset "jacobian_conjugate" begin
        J = jacobian_conjugate(G, g, h, basis)
        n = number_of_coordinates(base_manifold(G), basis)
        @test size(J) == (n, n)
        if test_mutating
            J2 = copy(J)
            jacobian_conjugate!(G, J2, g, h, basis)
            @test isapprox(J, J2; kwargs...)
        end
        !ismissing(expected) && (@test isapprox(J, expected; kwargs...))
        return nothing
    end
end

"""
    LieGroups.Test.test_jacobian_exp(
        G::AbstractLieGroup, X;
        basis = DefaultLieAlgebraOrthogonalBasis(),
        expected = missing,
        test_mutating = true,
        kwargs...
    )

Test `jacobian_exp`.
The `kwargs...` are passed down to the `isapprox` checks.
"""
function LieGroups.Test.test_jacobian_exp(
        G::AbstractLieGroup, X;
        basis = DefaultLieAlgebraOrthogonalBasis(),
        expected = missing,
        test_mutating::Bool = true,
        kwargs...,
    )
    @testset "Jacobian of the exponential map with respect to its argument" begin
        J = jacobian_exp(G, X, basis)
        n = manifold_dimension(base_manifold(G))
        @test size(J) == (n, n)
        if test_mutating
            J2 = copy(J)
            jacobian_exp!(G, J2, X, basis)
            @test isapprox(J, J2; kwargs...)
        end
        !ismissing(expected) && (@test isapprox(J, expected; kwargs...))
    end
    return nothing
end

#
#
# --- L
"""
    LieGroups.Test.test_lie_bracket(G::AbstractLieGroup, X, Y; expected=missing)

Test  `lie_bracket`.

# Keyword arguments
* `expected=missing`: the result of the lie bracket
  if not provided, only consistency between the allocating and the in-place variant is checked.
* `test_mutating::Bool=true`: test the mutating functions
"""
function LieGroups.Test.test_lie_bracket(
        G::AbstractLieGroup, X, Y; expected = missing, test_mutating::Bool = true
    )
    return @testset "lie_bracket" begin
        𝔤 = LieAlgebra(G)
        Z1 = lie_bracket(𝔤, X, Y)
        if test_mutating
            Z2 = copy(𝔤, X)
            lie_bracket!(𝔤, Z2, X, Y)
            @test isapprox(𝔤, Z1, Z2)
        end
        if !ismissing(expected)
            @test isapprox(𝔤, Z1, expected)
        end
    end
end

#
#
# --- N
"""
    LieGroups.Test.test_norm(G::AbstractLieGroup, g, X; expected=missing)

Test  `norm` on the Lie Algebra and the pass-through from the Lie group.

# Keyword arguments

* `expected=missing`: the result of the norm of `X`.
  In any case, the nonnegativity of the norm is tested
  as well as consistency with the norm called on the Lie group at `g`.

"""
function LieGroups.Test.test_norm(G::AbstractLieGroup, g, X; expected = missing)
    return @testset "norm" begin
        𝔤 = LieAlgebra(G)
        v = norm(𝔤, X)
        # Passthrough
        v2 = norm(G, g, X)
        @test isapprox(v, v2)
        @test v ≥ 0
        !ismissing(expected) && (@test isapprox(v, expected))
    end
end

#
#
# --- P
"""
    LieGroups.Test.test_push_pull_tangent(G::AbstractLieGroup, g, X; kwargs...)

Test [`push_forward_tangent`](@ref) and [`pull_back_tangent`](@ref).

# Keyword arguments

* `atol=0`: the absolute tolerance for the tests of zero-vectors
* `test_mutating::Bool=true`: test the mutating functions
* `test_pull_back::Bool=true`: test the pull-back of a tangent vector.
    If only this is set, a zero vector is pulled-back.
* `test_push_forward::Bool=true`: test the push-forward of a tangent vector.
    If only this is set, `X` is pushed forward and has to be a valid tangent vector.
"""
function LieGroups.Test.test_push_pull_tangent(
        G::AbstractLieGroup,
        g,
        X;
        atol::Real = 0,
        test_mutating::Bool = true,
        test_pull_back::Bool = true,
        test_push_forward::Bool = true,
    )
    M = base_manifold(G)
    𝔤 = LieAlgebra(G)
    @testset "push_forward_tangent & pull_back_tangent" begin
        # (a) push forward
        Y1 = zero_vector(M, g)
        if test_push_forward
            Y1 = push_forward_tangent(G, g, X)
            @test is_vector(M, g, Y1; error = :error, atol = atol)
            if test_mutating
                Y2 = zero_vector(M, g)
                push_forward_tangent!(G, Y2, g, X)
                @test isapprox(M, g, Y1, Y2; atol = atol)
            end
        end
        # (b) pull back
        if test_pull_back
            Z1 = pull_back_tangent(G, g, Y1)
            @test is_point(𝔤, Z1; error = :error, atol = atol)
            if test_mutating
                Z2 = zero_vector(𝔤, typeof(Z1))
                pull_back_tangent!(G, Z2, g, Y1)
                @test isapprox(𝔤, Z1, Z2; atol = atol)
            end
        end
        # (c) if we did both (a) _and_ (b), check that we get back `X`.
        if test_push_forward && test_pull_back
            @test isapprox(𝔤, X, Z1; atol = atol)
        end
    end
    return nothing
end

#
#
# --- R
"""
    LieGroups.Test.test_rand(G::AbstractLieGroup, g; kwargs...)

Test the random function, both the allocating and the in-place variant,
as well as the variant with an `rng`, if one is provided.
The point `g` is copied to provide the memory for the in-place variants.

Both the random point and the random tangent vector variants are tested.

# Keyword arguments

* `atol::Real=0`: the absolute tolerance for the checks of the random points and vectors
* `test_mutating::Bool=true`: test the mutating functions
* `rng=missing`: test with a specific random number generator
"""
function LieGroups.Test.test_rand(
        G::AbstractLieGroup,
        g;
        atol::Real = 0,
        rng::Union{Missing, AbstractRNG} = missing,
        test_mutating::Bool = true,
    )
    @testset "rand" begin
        g1 = rand(G)
        @test is_point(G, g1; error = :error, atol = atol)
        if test_mutating
            g2 = copy(G, g)
            rand!(G, g2)
            @test is_point(G, g2; error = :error, atol = atol)
        end
        X1 = rand(G; vector_at = g1)
        @test is_vector(G, g1, X1; error = :error, atol = atol)
        if test_mutating
            X2 = zero_vector(LieAlgebra(G), typeof(g1))
            rand!(G, X2; vector_at = g1)
            @test is_vector(G, g1, X2; error = :error, atol = atol)
        end
        if !ismissing(rng)
            g1 = rand(rng, G)
            @test is_point(G, g1; error = :error, atol = atol)
            if test_mutating
                g2 = copy(G, g)
                rand!(rng, G, g2)
                @test is_point(G, g2; error = :error, atol = atol)
            end
            X1 = rand(rng, G; vector_at = g1)
            @test is_vector(G, g1, X1; error = :error, atol = atol)
            if test_mutating
                X2 = zero_vector(LieAlgebra(G), typeof(X1))
                rand!(rng, G, X2; vector_at = g1)
                @test is_vector(G, g1, X2; error = :error, atol = atol)
            end
        end
    end
    return nothing
end

#
#
# --- S
"""
    LieGroups.Test.test_show(G, repr_string::AbstractString)

Test that show methods work as expected.
For now this (only) checks that `repr(G)` yields the `repr_string`.

Requires `show` (or `repr`) to be implemented.
"""
function LieGroups.Test.test_show(G::Union{GroupAction, AbstractLieGroup}, repr_string::AbstractString)
    @testset "repr(G)" begin
        @test repr(G) == repr_string
    end
    return nothing
end

# The global test function for a Lie group
#
#
"""
    LieGroups.Test.test_lie_group(G::AbstractLieGroup, properties::Dict, expectations::Dict)

Test the [`AbstractLieGroup`](@ref) ``G`` based on a `Dict` of properties and a `Dict` of `expectations`.

All `:Points` are checked with `is_point` on `G` and all `:Vectors` with `is_point` on its Lie algebra,
also those that no other test uses.

Possible properties are

* `:Aliased` is a boolean (same as `:Mutating` by default) whether to test the mutating variants with aliased input
* `:Functions` is a vector of all defined functions for `G`
  Note that if `f` is in `:Functions`, and `f!` makes sense, for example for `compose`,
  it is assumed that both are defined.
* `:Points` is a vector of at least 2 points on `G`, the first is not allowed to be the identity numerically
* `:Vectors` is a vector of at least 2 elements from the Lie algebra `𝔤` of `G`
* `:Mutating` is a boolean (`true` by default) whether to test the mutating variants of functions or not.
* `:Name` is a name of the test. If not provided, defaults to `"\$G"`
* `:Rng` is a random number generator, if provided, the random functions are tested with this generator as well

Possible `expectations` are

* `:adjoint` for the result of `adjoint` in the case where `diff_conjugate` is not implemented
* `:atol => 0.0` a global absolute tolerance
* `:atols => Dict()` a dictionary `function => atol` for specific function tested.
* `:conjugate` for the result of `conjugate`
* `:conjugate_default => false` to activate the test of the default implementation of `conjugate`
* `:diff_conjugate` for the result of `diff_conjugate` with respect to the first two points and the first vector.
* `:diff_inv` for the result of `diff_inv` with respect to the first point and the first vector.
* `:diff_left_compose` for the result of `diff_left_compose` with respect to the first two points and the first vector.
* `:diff_right_compose` for the result of `diff_right_compose` with respect to the first two points and the first vector.
* `:identity_element` for the result of `identity_element` for the type of the first point
* `:injectivity_radius` for the result of `injectivity_radius(G)`
* `:inner` for the result of `inner` of the first two vectors
* `:inv` for the result of `inv` of the first point
* `:inv_left_compose` for the result of `inv_left_compose` with respect to the first two points
* `:inv_right_compose` for the result of `inv_right_compose` with respect to the first two points
* `:is_flat` for the result of `is_flat(G)`
* `:jacobian_conjugate` for the result of `jacobian_conjugate` with respect to the first two points
* `:jacobian_exp` for the result of `jacobian_exp` at the first vector
* `:lie_bracket` for the result of `lie_bracket` of the first two vectors
* `:norm` for the result of `norm` of the first vector
* `:repr` is a string one gets from `repr(G)`
* `:vee` for the result of `vee(𝔤, X)` where `X` is the first of the vectors
"""
function LieGroups.Test.test_lie_group(G::AbstractLieGroup, properties::Dict, expectations::Dict = Dict())
    atol = get(expectations, :atol, 0.0)
    mutating = get(properties, :Mutating, true)
    aliased = get(properties, :Aliased, mutating)
    functions = get(properties, :Functions, Function[])
    points = get(properties, :Points, [])
    vectors = get(properties, :Vectors, [])
    test_name = get(properties, :Name, "$G")
    function_atols = get(expectations, :atols, Dict())
    return @testset "$(test_name)" begin
        # all given points and vectors are valid
        @testset "is_point" begin
            for g in points
                @test is_point(G, g; error = :error, atol = atol)
            end
            𝔤 = LieAlgebra(G)
            for X in vectors
                @test is_point(𝔤, X; error = :error, atol = atol)
            end
        end
        # Call function tests based on their presence in alphabetical order
        #
        #
        # --- A
        if (adjoint in functions)
            v = get(expectations, :adjoint, missing)
            LieGroups.Test.test_adjoint(G, points[1], vectors[1]; expected = v, test_mutating = mutating, test_aliased = aliased)
        end
        #
        #
        # --- C
        if (compose in functions)
            ti = all(in.([inv, is_identity], Ref(functions)))
            compose_atol = get(function_atols, compose, atol)
            identity_atol = get(function_atols, is_identity, atol)
            local_atol = max(compose_atol, identity_atol, atol)
            LieGroups.Test.test_compose(
                G,
                points[1],
                points[2];
                test_inverse = ti,
                test_mutating = mutating,
                test_aliased = aliased,
                atol = local_atol,
            )
        end
        # since there is a default, also providing compose&inv suffices
        if (conjugate in functions) || (all(in.([compose, inv], Ref(functions))))
            v = get(expectations, :conjugate, missing)
            td = get(expectations, :conjugate_default, false)
            LieGroups.Test.test_conjugate(
                G, points[1], points[2];
                expected = v, test_mutating = mutating, test_aliased = aliased, test_default = td
            )
        end
        # Either `copyto` or the default with `identity_element` available
        if any(in.([copyto!, identity_element], Ref(functions))) && (mutating)
            LieGroups.Test.test_copyto(G, points[1])
        end
        #
        #
        # --- D
        if (diff_conjugate in functions)
            v = get(expectations, :diff_conjugate, missing)
            LieGroups.Test.test_diff_conjugate(
                G,
                points[1],
                points[2],
                vectors[1];
                expected = v,
                test_mutating = mutating,
                atol = atol,
            )
        end

        if (diff_inv in functions)
            v = get(expectations, :diff_inv, missing)
            LieGroups.Test.test_diff_inv(
                G, points[1], vectors[1];
                expected = v, test_mutating = mutating, test_aliased = aliased
            )
        end

        if (diff_left_compose in functions)
            v = get(expectations, :diff_left_compose, missing)
            LieGroups.Test.test_diff_left_compose(
                G, points[1], points[2], vectors[1];
                expected = v, test_mutating = mutating, test_aliased = aliased
            )
        end

        if (diff_right_compose in functions)
            v = get(expectations, :diff_right_compose, missing)
            LieGroups.Test.test_diff_right_compose(
                G, points[1], points[2], vectors[1];
                expected = v, test_mutating = mutating, test_aliased = aliased
            )
        end

        #
        #
        # --- E
        if any(in.([exp, log], Ref(functions)))
            exp_atol = get(function_atols, exp, atol)
            log_atol = get(function_atols, log, atol)
            local_atol = max(exp_atol, log_atol, atol)
            LieGroups.Test.test_exp_log(
                G,
                points[1],
                points[2],
                vectors[1];
                atol = local_atol,
                test_exp = (exp in functions),
                test_log = (log in functions),
                test_mutating = mutating,
                test_aliased = aliased,
            )
        end

        #
        #
        # --- H
        if any(in.([hat, vee], Ref(functions)))
            v = get(expectations, :vee, missing)
            LieGroups.Test.test_hat_vee(
                G,
                points[1],
                vectors[1];
                expected_value = v,
                test_hat = (hat in functions),
                test_mutating = mutating,
                test_vee = (vee in functions),
            )
        end

        #
        #
        # --- `I`
        if (identity_element in functions)
            # test default / empty
            LieGroups.Test.test_identity_element(G; test_mutating = mutating)
            # check this points type
            if length(points) > 0
                expected_e = get(expectations, :identity_element, missing)
                LieGroups.Test.test_identity_element(
                    G;
                    expected_value = expected_e,
                    identity_type = typeof(points[1]),
                    test_mutating = mutating,
                )
            end
        end
        if any(in.([inv_left_compose, inv_right_compose], Ref(functions)))
            vl = get(expectations, :inv_left_compose, missing)
            vr = get(expectations, :inv_right_compose, missing)
            LieGroups.Test.test_inv_compose(
                G,
                points[1],
                points[2];
                expected_left = vl,
                expected_right = vr,
                test_left = (inv_left_compose in functions),
                test_mutating = mutating,
                test_right = (inv_right_compose in functions),
                test_aliased = aliased,
            )
        end
        if (injectivity_radius in functions)
            ir = get(expectations, :injectivity_radius, missing)
            LieGroups.Test.test_injectivity_radius(G; expected = ir)
        end
        if (inner in functions)
            v = get(expectations, :inner, missing)
            LieGroups.Test.test_inner(G, points[1], vectors[1], vectors[2]; expected = v)
        end
        if (inv in functions)
            inv_atol = get(function_atols, inv, atol)
            inv_g = get(expectations, :inv, missing)
            LieGroups.Test.test_inv(
                G,
                points[1];
                test_mutating = mutating,
                test_aliased = aliased,
                expected = inv_g,
                atol = inv_atol,
            )
        end
        if (is_flat in functions)
            isf = get(expectations, :is_flat, missing)
            LieGroups.Test.test_is_flat(G; expected = isf)
        end
        if (is_identity in functions)
            LieGroups.Test.test_is_identity(G)
        end
        #
        #
        # --- J
        if (jacobian_conjugate in functions)
            v = get(expectations, :jacobian_conjugate, missing)
            LieGroups.Test.test_jacobian_conjugate(
                G, points[1], points[2]; expected = v, test_mutating = mutating
            )
        end
        if (jacobian_exp in functions)
            expected = get(expectations, :jacobian_exp, missing)
            LieGroups.Test.test_jacobian_exp(G, vectors[1]; expected = expected, test_mutating = mutating)
        end
        #
        #
        # --- L
        if (lie_bracket in functions)
            v = get(expectations, :lie_bracket, missing)
            LieGroups.Test.test_lie_bracket(G, vectors[1], vectors[2]; expected = v, test_mutating = mutating)
        end

        #
        #
        # --- N
        if (norm in functions)
            v = get(expectations, :norm, missing)
            LieGroups.Test.test_norm(G, points[1], vectors[1]; expected = v)
        end

        #
        #
        # --- P
        if (push_forward_tangent in functions) || (pull_back_tangent in functions)
            push_atol = get(function_atols, push_forward_tangent, atol)
            pull_atol = get(function_atols, pull_back_tangent, atol)
            local_atol = max(push_atol, pull_atol, atol)
            LieGroups.Test.test_push_pull_tangent(
                G,
                points[1],
                vectors[1];
                atol = local_atol,
                test_push_forward = (push_forward_tangent in functions),
                test_pull_back = (pull_back_tangent in functions),
                test_mutating = mutating,
            )
        end
        #
        #
        # --- R
        if (rand in functions)
            v = get(properties, :Rng, missing)
            rand_atol = get(function_atols, rand, atol)
            LieGroups.Test.test_rand(G, points[1]; rng = v, test_mutating = mutating, atol = rand_atol)
        end

        #
        #
        # --- S
        if (any(in.([show, repr], Ref(functions)))) && haskey(expectations, :repr)
            LieGroups.Test.test_show(G, expectations[:repr])
        end
    end
end

"""
    LieGroups.Test.test_group_action(A::GroupAction, properties::Dict, expectations::Dict)

Test the [`GroupAction`](@ref) ``A`` based on a `Dict` of `properties` and a `Dict` of `expectations`.

Possible properties are

* `:Aliased` is a boolean (same as `:Mutating` by default) whether to test the mutating variants with aliased input
* `:AlgebraVectors` is a vector of at least 3 elements from the Lie algebra `𝔤` of `G`
* `:Functions` is a vector of all defined functions for `A`
  Note that if `f` is in `:Functions`, and `f!` makes sense, for example for `apply`,
  it is assumed that both are defined.
* `:GroupPoints` is a vector of at least three points on `G`, the first is not allowed to be the identity numerically
* `:ManifoldPoints` is a vector of at least three points on `M`
* `:TangentVectors` is a vector of at least three tangent vectors on `M`, each in the tangent space of the corresponding `:ManifoldPoint`
* `:Mutating` is a boolean (`true` by default) whether to test the mutating variants of functions or not.
* `:Name` is a name of the test. If not provided, defaults to `"\$A"`

Possible `expectations` are

* `:apply` for the result of `apply` on the first group and manifold point
* `:diff_apply` for the result of `diff_apply` on the first group and manifold point together with the first tangent vector
* `:diff_group_apply` for the result of `diff_group_apply` on the first group and manifold point together with the first Lie algebra vector
* `:atol` a global absolute tolerance, defaults to `1e-8`
* `:group` is the `AbstractLieGroup` describing the action
* `:manifold` is the `AbstractManifold` the action acts upon
* `:repr` is a string one gets from `repr(A)`
"""
function LieGroups.Test.test_group_action(A::GroupAction, properties::Dict, expectations::Dict = Dict())
    atol = get(expectations, :atol, 1.0e-8)
    mutating = get(properties, :Mutating, true)
    aliased = get(properties, :Aliased, mutating)
    functions = get(properties, :Functions, Function[])
    group_points = get(properties, :GroupPoints, [])
    @assert length(group_points) > 2
    algebra_vectors = get(properties, :AlgebraVectors, [])
    @assert length(algebra_vectors) > 2
    manifold_points = get(properties, :ManifoldPoints, [])
    @assert length(manifold_points) > 2
    tangent_vectors = get(properties, :TangentVectors, [])
    @assert length(tangent_vectors) > 2
    test_name = get(properties, :Name, "$A")
    return @testset "$(test_name)" begin
        # Call function tests based on their presence in alphabetical order
        #
        #
        # --- A
        if (apply in functions)
            v = get(expectations, :apply, missing)
            LieGroups.Test.test_apply(
                A, group_points[1], manifold_points[1];
                atol = atol, expected = v, test_mutating = mutating, test_aliased = aliased
            )
        end
        if (diff_apply in functions)
            v = get(expectations, :diff_apply, missing)
            LieGroups.Test.test_diff_apply(
                A,
                group_points[1],
                manifold_points[1],
                tangent_vectors[1];
                atol = atol,
                expected = v,
                test_mutating = mutating,
                test_aliased = aliased,
            )
        end
        if (diff_group_apply in functions)
            v = get(expectations, :diff_group_apply, missing)
            LieGroups.Test.test_diff_group_apply(
                A,
                group_points[1],
                manifold_points[1],
                algebra_vectors[1];
                atol = atol,
                expected = v,
                test_mutating = mutating,
                test_aliased = aliased,
            )
        end
        if (base_lie_group in functions)
            v = get(expectations, :group, missing)
            !ismissing(v) && @testset "base_lie_group" begin
                @test base_lie_group(A) == v
            end
        end
        if (base_manifold in functions)
            v = get(expectations, :manifold, missing)
            !ismissing(v) && @testset "base_manifold" begin
                @test base_manifold(A) == v
            end
        end
        if (any(in.([show, repr], Ref(functions)))) && haskey(expectations, :repr)
            LieGroups.Test.test_show(A, expectations[:repr])
        end
    end
end
end # module LieGroupsTestExt

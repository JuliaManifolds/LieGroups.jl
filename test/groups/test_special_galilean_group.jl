using LieGroups, ManifoldsBase, Random, Test, RecursiveArrayTools
using LieGroups: SpecialGalileanGroup

using StaticArrays
using LinearAlgebra

# --- independent ground truths built from LieGroups primitives (no magic numbers) ---

# small adjoint matrix ad_X and the right-Jacobian series ground truth for `jacobian_exp`
include("jacobian_exp_series_reference.jl")

# reference Lie bracket via the matrix commutator of the 5×5 screw representation
# (see the `hat` docstring), an independent check for the closed-form `lie_bracket`
_sgal3_skew(a) = [0.0 -a[3] a[2]; a[3] 0.0 -a[1]; -a[2] a[1] 0.0]
_sgal3_screw(c) = [_sgal3_skew(c[7:9]) c[4:6] c[1:3]; zeros(1, 3) 0.0 c[10]; zeros(1, 5)]
_sgal3_coords(Z) = [Z[1:3, 5]; Z[1:3, 4]; Z[3, 2]; Z[1, 3]; Z[2, 1]; Z[4, 5]]
function _lie_bracket_ref(G, X, Y)
    𝔤 = LieAlgebra(G)
    Xm, Ym = _sgal3_screw(vee(𝔤, X)), _sgal3_screw(vee(𝔤, Y))
    return hat(𝔤, _sgal3_coords(Xm * Ym - Ym * Xm))
end

# reference adjoint gXg⁻¹ via the 5×5 affine and screw matrices (see the docstrings of
# `SpecialGalileanGroup` and `hat`), an independent check for `adjoint` and `diff_conjugate`
_sgal3_affine(g) = [g.x[1].x[1] g.x[1].x[2] g.x[2].x[1]; zeros(1, 3) 1.0 g.x[2].x[2][1]; zeros(1, 4) 1.0]
function _adjoint_ref(G, g, X)
    𝔤 = LieAlgebra(G)
    gm = _sgal3_affine(g)
    return hat(𝔤, _sgal3_coords(gm * _sgal3_screw(vee(𝔤, X)) / gm))
end
# the same map as a matrix in the coordinates of `vee`, the reference for `jacobian_conjugate`
function _jacobian_conjugate_ref(G, g)
    𝔤 = LieAlgebra(G)
    return reduce(hcat, [vee(𝔤, _adjoint_ref(G, g, hat(𝔤, e))) for e in eachcol(Matrix(1.0I, 10, 10))])
end

@testset "Special Galilean" begin
    𝔰 = sqrt(2)
    fcts = [
        adjoint,
        compose,
        diff_conjugate,
        exp,
        get_vector,
        hat,
        identity_element,
        inner,
        inv,
        # is_flat,
        is_identity,
        jacobian_conjugate,
        jacobian_exp,
        lie_bracket,
        log,
        norm,
        rand,
        show,
        vee,
        apply,
    ]

    @testset "SGal(3)" begin
        G3p = SpecialGalileanGroup(3)
        hL1 = ArrayPartition(
            ArrayPartition(
                1 / 𝔰 * [1.0 1.0 0.0; -1.0 1.0 0.0; 0.0 0.0 𝔰], [1 / 𝔰, 0.0, 0.0]
            ),
            ArrayPartition([0.0, 0.0, 0.0], [0.0]),
        )
        hL2 = ArrayPartition(
            ArrayPartition([0.0 -1.0 0.0; 1.0 0.0 0.0; 0.0 0.0 1.0], [0.0, 1.0, 0.0]),
            ArrayPartition([0.0, 0.1, 0.0], [0.1]),
        )
        hL3 = ArrayPartition(
            ArrayPartition([1.0 0.0 0.0; 0.0 1.0 0.0; 0.0 0.0 1.0], [1.0, 1.0, 0.0]),
            ArrayPartition([0.0, 0.0, 1.0], [1.0]),
        )
        hL4 = identity_element(G3p, StaticArray)

        YL1 = ArrayPartition(
            ArrayPartition([0.0 -0.23 0.0; 0.23 0.0 0.0; 0.0 0.0 0.0], [0.0, 1.0, 0.0]),
            ArrayPartition([0.0, 0.0, 0.0], [1.0]),
        )
        YL2 = ArrayPartition(
            ArrayPartition([0.0 0.3 0.0; -0.3 0.0 0.0; 0.0 0.0 0.0], [1.0, 1.0, 0.0]),
            ArrayPartition([1.0, 0.3, 0.0], [0.1]),
        )
        YL3 = ArrayPartition(
            ArrayPartition([0.0 0.1 0.0; -0.1 0.0 0.0; 0.0 0.0 0.0], [1.0, 0.0, 0.0]),
            ArrayPartition([0.0, 0.0, 0.3], [0.1]),
        )
        YL4 = zero(hL4)
        hP = [hL1, hL2, hL3, hL4]
        YP = [YL1, YL2, YL3, YL4]
        for G in [G3p], (pts, vec) in zip([hP], [YP])
            properties = Dict(
                :Name => "Special Galilean Group SGal(3)",
                :Points => pts,
                :Vectors => vec,
                :Rng => Random.MersenneTwister(),
                :Functions => fcts,
            )
            expectations = Dict(
                :atol => 1.0e-14,
                :repr => "SpecialGalileanGroup(3)",
                # :is_flat => false
                # jacobian_exp (on vec[1]) and lie_bracket (on vec[1], vec[2]) are validated
                # against independent ground truths built from LieGroups primitives (see the
                # helpers at the top of this file) rather than hard-coded magic numbers
                :jacobian_exp => _jacobian_exp_series(G, vec[1]),
                :lie_bracket => _lie_bracket_ref(G, vec[1], vec[2]),
                # adjoint, diff_conjugate and jacobian_conjugate (on pts[1], vec[1]) against gXg⁻¹
                :adjoint => _adjoint_ref(G, pts[1], vec[1]),
                :diff_conjugate => _adjoint_ref(G, pts[1], vec[1]),
                :jacobian_conjugate => _jacobian_conjugate_ref(G, pts[1]),
            )
            LieGroups.Test.test_lie_group(G, properties, expectations)
        end
    end

    # jacobian_exp: exercise BOTH the truncated-series branch (φ < 0.15) and the
    # closed-form branch, each validated against the series ground truth
    @testset "jacobian_exp series and closed-form branches" begin
        G = SpecialGalileanGroup(3)
        mkX = φ -> ArrayPartition(
            ArrayPartition([0.0 -φ 0.0; φ 0.0 0.0; 0.0 0.0 0.0], [1.0, 0.5, 0.0]),
            ArrayPartition([0.3, 0.0, 0.2], [0.4]),
        )
        for φ in (1.0e-3, 0.23)  # 1e-3 → series branch (φ<0.15), 0.23 → closed form
            X = mkX(φ)
            @test isapprox(jacobian_exp(G, X), _jacobian_exp_series(G, X); atol = 1.0e-12)
        end
    end

    @testset "RotationBoostAction on matrix elements" begin
        SE3 = SpecialOrthogonalGroup(3) ⋉ TranslationGroup(3)
        A = GroupAction(LieGroups.RotationBoostAction(), SE3, TranslationGroup(3) × TranslationGroup(1))
        q = ArrayPartition([1.0, 2.0, 3.0], [0.5])
        @test apply(A, identity_element(SE3), q) == q
        # k = (Rp + vt, t) for the rotation R by π/2 about the z-axis and the boost v
        R = [0.0 -1.0 0.0; 1.0 0.0 0.0; 0.0 0.0 1.0]
        v = [1.0, 0.0, 2.0]
        k = ArrayPartition([-1.5, 1.0, 4.0], [0.5])
        @test apply(A, [R v; 0.0 0.0 0.0 1.0], q) == k
        @test apply(A, ArrayPartition(R, v), q) == k
    end

    @testset "Test SGal(3) SArray" begin
        G = SpecialGalileanGroup(3)
        ε = identity_element(G, StaticArray)
        c = SA[1.0, 2.0, 3.0, 0.1, 0.2, 0.3, 0.01, 0.02, 0.03, 0.5]
        X = hat(LieAlgebra(G), c, typeof(ε))
        @test typeof(X) == typeof(ε)
        # the static identity follows the dimension of the group
        G2 = SpecialGalileanGroup(2)
        @test is_point(G2, identity_element(G2, StaticArray))
        @test identity_element(G2, StaticArray) == identity_element(G2)
        c1 = vee(LieAlgebra(G), X)
        @test c1 ≈ c
        @test typeof(c1) == typeof(c)
        g = exp(G, X)
        @test typeof(g) == typeof(ε)
        # the requested type decides the representation, not the type of c
        @test typeof(hat(LieAlgebra(G), collect(c), typeof(ε))) == typeof(ε)
        @test typeof(hat(LieAlgebra(G), collect(1:10), typeof(ε))) == typeof(ε)
        e = identity_element(G)
        @test typeof(hat(LieAlgebra(G), c, typeof(e))) == typeof(e)
        # pack c manually into a matrix to test against the matrix exponential
        Xmat = [
            0.0  -0.03 0.02 0.1 1.0;
            0.03  0.0 -0.01 0.2 2.0;
            -0.02  0.01 0.0  0.3 3.0;
            0.0   0.0  0.0  0.0 0.5;
            0.0   0.0  0.0  0.0 0.0
        ]
        gmat = exp(Xmat)
        @test g.x[1].x[1] ≈ gmat[1:3, 1:3]
        @test g.x[1].x[2] ≈ gmat[1:3, 4]
        @test g.x[2].x[1] ≈ gmat[1:3, 5]
        @test g.x[2].x[2][1] ≈ gmat[4, 5]
    end

    @testset "SGal(3) exp and log at small rotation angles" begin
        G = SpecialGalileanGroup(3)
        # a rotation by 1e-8 about the z-axis; reference: the 5×5 matrix exponential
        X = ArrayPartition(
            ArrayPartition([0.0 -1.0e-8 0.0; 1.0e-8 0.0 0.0; 0.0 0.0 0.0], [1.0, 0.0, 0.0]),
            ArrayPartition([0.0, 0.0, 0.0], [1.0]),
        )
        Xmat = [X.x[1].x[1] X.x[1].x[2] X.x[2].x[1]; zeros(1, 4) 1.0; zeros(1, 5)]
        gmat = exp(Xmat)
        @test isapprox(exp(G, X).x[2].x[1], gmat[1:3, 5]; atol = 1.0e-15)
        g = ArrayPartition(
            ArrayPartition(gmat[1:3, 1:3], gmat[1:3, 4]),
            ArrayPartition(gmat[1:3, 5], [gmat[4, 5]]),
        )
        @test isapprox(log(G, g).x[2].x[1], X.x[2].x[1]; atol = 1.0e-15)
    end

    @testset "Test SGal(3) extras" begin
        G = SpecialGalileanGroup(3)
        ε = identity_element(G, StaticArray)
        c = SA[1.0, 2.0, 3.0, 0.1, 0.2, 0.3, 0.01, 0.02, 0.03, 0.5]
        X1 = hat(LieAlgebra(G), c, typeof(ε))
        g1 = exp(G, X1)
        inv_g1 = inv(G, g1)
        ε1 = compose(G, inv_g1, g1)

        ε = identity_element(G)
        c = [1.0, 2.0, 3.0, 0.1, 0.2, 0.3, 0.01, 0.02, 0.03, 0.5]
        X2 = hat(LieAlgebra(G), c, typeof(ε))
        # the plain type ArrayPartition selects the same nested representation
        @test identity_element(G, ArrayPartition) == ε
        @test hat(LieAlgebra(G), c, ArrayPartition) == X2
        g2 = identity_element(G)
        exp!(G, g2, X2)
        inv_g2 = identity_element(G)
        inv!(G, inv_g2, g2)
        ε2 = identity_element(G)
        compose!(G, ε2, inv_g2, g2)
        # the in-place exponential may overwrite its argument, compare with the 5×5 matrices
        c3 = [1.0, 2.0, 3.0, 0.5, -1.0, 2.0, 0.4, -0.8, 0.6, 0.7] # ν not parallel to the axis
        gm = exp(_sgal3_screw(c3))
        X3 = hat(LieAlgebra(G), c3, typeof(ε))
        @test exp!(G, X3, X3) === X3
        @test X3.x[1].x[1] ≈ gm[1:3, 1:3]
        @test X3.x[1].x[2] ≈ gm[1:3, 4]
        @test X3.x[2].x[1] ≈ gm[1:3, 5]
        @test X3.x[2].x[2][1] ≈ gm[4, 5]

        @test isapprox(G, X1, X2)
        # the in-place Lie bracket may overwrite its first argument
        Y2 = hat(LieAlgebra(G), [0.3, -0.1, 0.2, 0.0, 1.0, -0.5, 0.2, -0.3, 0.1, 0.4], typeof(ε))
        Z2 = copy(X2)
        lie_bracket!(LieAlgebra(G), Z2, Z2, Y2)
        @test Z2 ≈ lie_bracket(LieAlgebra(G), X2, Y2)
        @test isapprox(G, g1, g2)
        @test isapprox(G, inv_g1, inv_g2)
        # the in-place logarithm may overwrite its argument
        h2 = exp!(G, identity_element(G), hat(LieAlgebra(G), [0.3, -0.1, 0.2, 0.0, 1.0, -0.5, 0.2, -0.3, 0.1, 0.4], typeof(ε)))
        h3 = copy(h2)
        log!(G, h3, h3)
        @test h3 ≈ log(G, h2)
        @test isapprox(G, ε1, ε, atol = 1.0e-14)
        @test isapprox(G, ε2, ε, atol = 1.0e-14)
        # the allocating variants return the array types of their argument
        @test typeof(exp(G, X2)) == typeof(X2)
        @test typeof(log(G, g2)) == typeof(g2)
        @test typeof(inv(G, g2)) == typeof(g2)
        @test typeof(log(G, g1)) == typeof(g1)

    end

    @testset "RotationBoostAction" begin
        SE3 = SpecialOrthogonalGroup(3) ⋉ TranslationGroup(3)
        A = GroupAction(LieGroups.RotationBoostAction(), SE3, TranslationGroup(3) × TranslationGroup(1))
        q = ArrayPartition([1.0, 2.0, 3.0], [0.5])
        # the identity leaves every event unchanged
        @test apply(A, Identity(SE3), q) == q
        # type stability: with static arrays any dynamic dispatch would show up as
        # allocations, and the allocating variant must infer its return type
        if VERSION >= v"1.13"
            gs = ArrayPartition(SA[0.0 -1.0 0.0; 1.0 0.0 0.0; 0.0 0.0 1.0], SA[1.0, 0.0, 2.0])
            qs = ArrayPartition(SA[1.0, 2.0, 3.0], SA[0.5])
            ks = ArrayPartition(MVector(0.0, 0.0, 0.0), MVector(0.0))
            @test (@allocated LieGroups.apply!(A, ks, gs, qs)) == 0
        end
    end
end

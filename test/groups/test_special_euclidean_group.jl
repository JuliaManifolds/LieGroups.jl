using LieGroups, ManifoldsBase, Random, Test, RecursiveArrayTools
using Manifolds: Euclidean
using StaticArrays

# independent series ground truth for `jacobian_exp` (see the file for details)
include("jacobian_exp_series_reference.jl")

@testset "Special Euclidean" begin
    fcts = [
        compose,
        exp,
        get_vector,
        hat,
        identity_element,
        inner,
        inv,
        is_flat,
        is_identity,
        jacobian_exp,
        lie_bracket,
        log,
        norm,
        rand,
        show,
        vee,
    ]
    #
    # ===
    # SE(2) in 4 variants, left semidirect
    @testset "SE(2)" begin
        G2f = SpecialEuclideanGroup(2)
        G2l = SpecialEuclideanGroup(2; parameter = :type)
        g1 = 1 / sqrt(2) .* [1.0 1.0 sqrt(2); -1.0 1.0 0.0; 0.0 0.0 sqrt(2)]
        g2 = [0.0 -1.0 0.0; 1.0 0.0 1.0; 0.0 0.0 1.0]
        g3 = [1.0 0.0 1.0; 0.0 1.0 1.0; 0.0 0.0 1.0]
        gL1 = ArrayPartition(1 / sqrt(2) * [1.0 1.0; -1.0 1.0], [1.0, 0.0])
        gL2 = ArrayPartition([0.0 -1.0; 1.0 0.0], [0.0, 1.0])
        gL3 = ArrayPartition([1.0 0.0; 0.0 1.0], [1.0, 1.0])
        X1 = [0.0 -0.23 0.0; 0.23 0.0 1.0; 0.0 0.0 0.0]
        X2 = [0.0 0.3 1.0; -0.3 0.0 1.0; 0.0 0.0 0.0]
        X3 = [0.0 0.1 1.0; -0.1 0.0 0.0; 0.0 0.0 0.0]
        XL1 = ArrayPartition([0.0 -0.23; 0.23 0.0], [0.0, 1.0])
        XL2 = ArrayPartition([0.0 0.3; -0.3 0.0], [1.0, 1.0])
        XL3 = ArrayPartition([0.0 0.1; -0.1 0.0], [1.0, 0.0])
        gA = [g1, g2, g3]
        gM = SpecialEuclideanMatrixPoint.(gA)
        gP = [gL1, gL2, gL3]
        gQ = SpecialEuclideanProductPoint.(gP)
        XA = [X1, X2, X3]
        XM = SpecialEuclideanMatrixTangentVector.(XA)
        XP = [XL1, XL2, XL3]
        XQ = SpecialEuclideanProductTangentVector.(XP)
        for G in [G2f, G2l], (pts, vec) in zip([gA, gM, gP, gQ], [XA, XM, XP, XQ])
            properties = Dict(
                :Name => "The special Euclidean group ($G, $(eltype(pts)))",
                :Points => pts,
                :Vectors => vec,
                :Rng => Random.MersenneTwister(),
                :Functions => fcts,
            )
            expectations = Dict(
                :repr => "SpecialEuclideanGroup(2)", :atol => 1.0e-14, :is_flat => true,
                # jacobian_exp (on vec[1]) is validated against an independent series
                # ground truth built from LieGroups primitives (see the helper at the top
                # of this file).
                :jacobian_exp => _jacobian_exp_series(G, vec[1]),
            )
            LieGroups.Test.test_lie_group(G, properties, expectations)
            @test ManifoldsBase.tangent_vector_type(G, typeof(pts[1])) == typeof(vec[1])
            @test ManifoldsBase.tangent_vector_type(G, SpecialEuclideanMatrixPoint) ==
                SpecialEuclideanMatrixTangentVector
            @test ManifoldsBase.tangent_vector_type(G, SpecialEuclideanProductPoint) ==
                SpecialEuclideanProductTangentVector

            # convenience access
            @test (pts[1])[G, :Translation] isa AbstractVector
            @test (pts[1])[G, :] isa Tuple
            @test (pts[1])[G, :Rotation] isa AbstractMatrix

            𝔤 = LieAlgebra(G)

            @test (vec[1])[𝔤, :Translation] isa AbstractVector
            @test (vec[1])[𝔤, :] isa Tuple
            @test (vec[1])[𝔤, :Rotation] isa AbstractMatrix
        end

        @testset "init_constants" begin
            g = SpecialEuclideanMatrixPoint(NaN .* g1)
            LieGroups.init_constants!(G2f, g)
            @test g.value[3, :] == [0, 0, 1]
            # hat! also sets the last row of a matrix that held other values
            𝔤 = LieAlgebra(G2f)
            @test hat!(𝔤, ones(3, 3), [0.1, 1.0, 2.0]) == hat(𝔤, [0.1, 1.0, 2.0])
        end
        #
        # Right variant – exchange product cases
        G2r = TranslationGroup(2) ⋊ SpecialOrthogonalGroup(2)
        G2rt =
            TranslationGroup(2; parameter = :type) ⋊
            SpecialOrthogonalGroup(2; parameter = :type)
        gR1 = ArrayPartition([1.0, 0.0], 1 / sqrt(2) * [1.0 1.0; -1.0 1.0])
        gR2 = ArrayPartition([0.0, 1.0], [0.0 -1.0; 1.0 0.0])
        gR3 = ArrayPartition([1.0, 1.0], [1.0 0.0; 0.0 1.0])
        XR1 = ArrayPartition([0.0, 1.0], [0.0 -0.23; 0.23 0.0])
        XR2 = ArrayPartition([1.0, 1.0], [0.0 0.3; -0.3 0.0])
        XR3 = ArrayPartition([1.0, 0.0], [0.0 0.1; -0.1 0.0])
        gS = [gR1, gR2, gR3]
        gT = SpecialEuclideanProductPoint.(gS)
        XS = [XR1, XR2, XR3]
        XT = SpecialEuclideanProductTangentVector.(XS)

        for G in [G2r, G2rt], (pts, vec) in zip([gA, gM, gS, gT], [XA, XM, XS, XT])
            properties = Dict(
                :Name => "The special Euclidean group ($G, $(eltype(pts)))",
                :Points => pts,
                :Vectors => vec,
                :Rng => Random.MersenneTwister(),
                :Functions => fcts,
            )
            expectations = Dict(
                :repr => "SpecialEuclideanGroup(2; variant=:right)", :atol => 1.0e-14,
                # same Lie algebra element as the left variant test above, but in the
                # right variant coordinate order; validated against the series ground truth
                :jacobian_exp => _jacobian_exp_series(G, vec[1]),
            )
            LieGroups.Test.test_lie_group(G, properties, expectations)
        end
    end
    #
    #
    # SE(3)
    @testset "SE(3)" begin
        G3f = SpecialEuclideanGroup(3)
        G3p = SpecialEuclideanGroup(3; parameter = :type)
        h1 = 1 / sqrt(2) .* [1.0 1.0 0.0 1.0; -1.0 1.0 0.0 0.0; 0.0 0.0 sqrt(2) 0.0; 0.0 0.0 0.0 sqrt(2)]
        h2 = [0.0 -1.0 0.0 0.0; 1.0 0.0 0.0 1.0; 0.0 0.0 1.0 0.0; 0.0 0.0 0.0 1.0]
        h3 = [1.0 0.0 0.0 1.0; 0.0 1.0 0.0 1.0; 0.0 0.0 1.0 0.0; 0.0 0.0 0.0 1.0]
        hL1 = ArrayPartition(
            1 / sqrt(2) * [1.0 1.0 0.0; -1.0 1.0 0.0; 0.0 0.0 sqrt(2)], [1 / sqrt(2), 0.0, 0.0]
        )
        hL2 = ArrayPartition([0.0 -1.0 0.0; 1.0 0.0 0.0; 0.0 0.0 1.0], [0.0, 1.0, 0.0])
        hL3 = ArrayPartition([1.0 0.0 0.0; 0.0 1.0 0.0; 0.0 0.0 1.0], [1.0, 1.0, 0.0])
        Y1 = [0.0 -0.23 0.0 0.0; 0.23 0.0 0.0 1.0; 0.0 0.0 0.0 0.0; 0.0 0.0 0.0 0.0]
        Y2 = [0.0 0.3 0.0 1.0; -0.3 0.0 0.0 1.0; 0.0 0.0 0.0 0.0; 0.0 0.0 0.0 0.0]
        Y3 = [0.0 0.1 0.0 1.0; -0.1 0.0 0.0 0.0; 0.0 0.0 0.0 0.0; 0.0 0.0 0.0 0.0]
        YL1 = ArrayPartition([0.0 -0.23 0.0; 0.23 0.0 0.0; 0.0 0.0 0.0], [0.0, 1.0, 0.0])
        YL2 = ArrayPartition([0.0 0.3 0.0; -0.3 0.0 0.0; 0.0 0.0 0.0], [1.0, 1.0, 0.0])
        YL3 = ArrayPartition([0.0 0.1 0.0; -0.1 0.0 0.0; 0.0 0.0 0.0], [1.0, 0.0, 0.0])
        hA = [h1, h2, h3]
        hM = SpecialEuclideanMatrixPoint.(hA)
        hP = [hL1, hL2, hL3]
        hQ = SpecialEuclideanProductPoint.(hP)
        YA = [Y1, Y2, Y3]
        YM = SpecialEuclideanMatrixTangentVector.(YA)
        YP = [YL1, YL2, YL3]
        YQ = SpecialEuclideanProductTangentVector.(YP)

        GL4 = GeneralLinearGroup(4)
        expected_diff_left_compose_id = [diff_left_compose(GL4, Identity(GL4), hi, Yi) for (hi, Yi) in zip(hA, YA)]
        expected_diff_right_compose_id = [diff_right_compose(GL4, Identity(GL4), hi, Yi) for (hi, Yi) in zip(hA, YA)]

        expected_diff_left_compose_h1 = [diff_left_compose(GL4, h1, hi, Yi) for (hi, Yi) in zip(hA, YA)]
        expected_diff_right_compose_h1 = [diff_right_compose(GL4, h1, hi, Yi) for (hi, Yi) in zip(hA, YA)]

        for G in [G3f, G3p], (pts, vec) in zip([hA, hM, hP, hQ], [YA, YM, YP, YQ])
            properties = Dict(
                :Name => "The special Euclidean group ($G, $(eltype(pts)))",
                :Points => pts,
                :Vectors => vec,
                :Rng => Random.MersenneTwister(),
                :Functions => fcts,
            )
            expectations = Dict(
                :repr => "SpecialEuclideanGroup(3)", :atol => 1.0e-14, :is_flat => false,
                # jacobian_exp (on vec[1]) is validated against an independent series
                # ground truth built from LieGroups primitives (see the helper at the top
                # of this file)
                :jacobian_exp => _jacobian_exp_series(G, vec[1]),
            )
            LieGroups.Test.test_lie_group(G, properties, expectations)

            @testset "diff_left_compose and diff_right_compose" begin
                for i in eachindex(vec)
                    Y = convert(SpecialEuclideanMatrixTangentVector, diff_left_compose(G, Identity(G), pts[i], vec[i]))
                    @test Y.value ≈ expected_diff_left_compose_id[i]

                    Y = convert(SpecialEuclideanMatrixTangentVector, diff_right_compose(G, Identity(G), pts[i], vec[i]))
                    @test Y.value ≈ expected_diff_right_compose_id[i]

                    Y = convert(SpecialEuclideanMatrixTangentVector, diff_left_compose(G, pts[1], pts[i], vec[i]))
                    @test Y.value ≈ expected_diff_left_compose_h1[i]

                    Y = convert(SpecialEuclideanMatrixTangentVector, diff_right_compose(G, pts[1], pts[i], vec[i]))
                    @test Y.value ≈ expected_diff_right_compose_h1[i]
                end
            end
        end
    end
    #
    # jacobian_exp: exercise BOTH the small-angle Taylor branch (rotation θ < 1e-4) and the
    # closed-form branch, each validated against the series ground truth. Both semidirect
    # variants are covered so both coordinate orders of the block assembly are hit: the left
    # variant SO(n)⋉T(n) (order (ω, v)) and the right variant T(n)⋊SO(n) (translation first,
    # order (v, ω)).
    @testset "jacobian_exp small- and large-angle branches" begin
        for variant in (:left, :right)
            for (n, mkX) in (
                    (2, θ -> [0.0 -θ 1.0; θ 0.0 0.5; 0.0 0.0 0.0]),
                    (3, θ -> [0.0 -θ 0.0 1.0; θ 0.0 0.0 0.5; 0.0 0.0 0.0 0.3; 0.0 0.0 0.0 0.0]),
                )
                G = SpecialEuclideanGroup(n; variant)
                for θ in (1.0e-6, 0.23)  # 1e-6 → Taylor branch, 0.23 → closed form
                    X = mkX(θ)
                    @test isapprox(
                        jacobian_exp(G, X), _jacobian_exp_series(G, X); atol = 1.0e-12
                    )
                end
            end
        end
    end

    # TODO deprecated in v0.1.12, remove in v0.2.0
    # the old jacobian_exp(G, g, X, b)/jacobian_exp!(G, J, g, X, b) signatures (with the
    # unused base point g) are deprecated in favor of jacobian_exp(G, X, b); check both the
    # default-basis and explicit-basis deprecated methods still forward to the same result
    @testset "jacobian_exp deprecated g argument" begin
        G = SpecialEuclideanGroup(2)
        g = identity_element(G)
        X = [0.0 -0.23 1.0; 0.23 0.0 0.5; 0.0 0.0 0.0]
        basis = DefaultLieAlgebraOrthogonalBasis()
        J = jacobian_exp(G, X)

        J_old = Test.@test_deprecated jacobian_exp(G, g, X)
        @test isapprox(J, J_old)
        J_old_basis = Test.@test_deprecated jacobian_exp(G, g, X, basis)
        @test isapprox(J, J_old_basis)

        J2 = similar(J)
        Test.@test_deprecated jacobian_exp!(G, J2, g, X)
        @test isapprox(J, J2)
        J3 = similar(J)
        Test.@test_deprecated jacobian_exp!(G, J3, g, X, basis)
        @test isapprox(J, J3)
    end
    #
    #
    # SE(4)
    @testset "SE(4)" begin
        G4 = SpecialEuclideanGroup(4)
        g = identity_element(G4)

        @test identity_element(G4, ArrayPartition) isa ArrayPartition
        h = copy(g)
        h[1:2, 1:2] .= 1 / sqrt(2) .* [1.0 1.0; -1.0 1.0]
        h[1, 5] = 1.0

        X = log(G4, g)
        @test norm(X) == 0
        @test isapprox(G4, exp(G4, X), g)

        YL = log(G4, h)
        @test is_point(LieAlgebra(G4), YL; error = :error)
        @test isapprox(G4, exp(G4, YL), h)
    end
    #
    #
    # Conversions
    @testset "Conversions between representations and indexing" begin
        G2l = SpecialEuclideanGroup(2)
        g1 = 1 / sqrt(2) .* [1.0 1.0 sqrt(2); -1.0 1.0 0.0; 0.0 0.0 sqrt(2)]
        g2 = ArrayPartition(1 / sqrt(2) * [1.0 1.0; -1.0 1.0], [1.0, 0.0])
        g3 = SpecialEuclideanMatrixPoint(g1)
        g4 = SpecialEuclideanProductPoint(g2)
        X1 = [0.0 -0.23 0.0; 0.23 0.0 1.0; 0.0 0.0 0.0]
        X2 = ArrayPartition([0.0 -0.23; 0.23 0.0], [0.0, 1.0])
        X3 = SpecialEuclideanMatrixTangentVector(X1)
        X4 = SpecialEuclideanProductTangentVector(X2)

        # Test also right semi to array
        G2r = SpecialEuclideanGroup(2; variant = :right)
        g2r = ArrayPartition([1.0, 0.0], 1 / sqrt(2) * [1.0 1.0; -1.0 1.0])
        g4r = SpecialEuclideanProductPoint(g2r)
        X2r = ArrayPartition([0.0, 1.0], [0.0 -0.23; 0.23 0.0])
        X4r = SpecialEuclideanProductTangentVector(X2r)
        @testset "Conversions" begin
            # Convert everyone to everyone! (besides 1->3 since that would have been type piracy)
            @test convert(AbstractMatrix, g3) == g1
            @test convert(AbstractMatrix, g4) == g1
            @test convert(ArrayPartition, g3) == g2
            @test convert(ArrayPartition, g4) == g2

            @test convert(SpecialEuclideanMatrixPoint, g1) == g3
            @test convert(SpecialEuclideanMatrixPoint, g2) == g3
            @test convert(SpecialEuclideanMatrixPoint, g4) == g3
            @test LieGroups.internal_value(g3) == g1
            @test convert(SpecialEuclideanProductPoint, g1) == g4
            @test convert(SpecialEuclideanProductPoint, g2) == g4
            @test convert(SpecialEuclideanProductPoint, g3) == g4
            @test LieGroups.internal_value(g4) == g2

            @test convert(AbstractMatrix, X3) == X1
            @test convert(AbstractMatrix, X4) == X1
            @test convert(ArrayPartition, X3) == X2
            @test convert(ArrayPartition, X4) == X2

            @test convert(SpecialEuclideanMatrixTangentVector, X1) == X3
            @test convert(SpecialEuclideanMatrixTangentVector, X2) == X3
            @test convert(SpecialEuclideanMatrixTangentVector, X4) == X3
            @test convert(SpecialEuclideanProductTangentVector, X1) == X4
            @test convert(SpecialEuclideanProductTangentVector, X2) == X4
            @test convert(SpecialEuclideanProductTangentVector, X3) == X4

            @test convert(AbstractMatrix, g4r) == g1
            @test convert(AbstractMatrix, X4r) == X1
        end
        @testset "Element Access & norm" begin
            for i in [:Rotation, :Translation]
                @test g3[G2l, i] == g4[G2l, i]
                @test g3[G2l, i] == g4r[G2r, i]
                @test X3[LieAlgebra(G2l), i] == X4[LieAlgebra(G2l), i]
                @test X4r[LieAlgebra(G2r), i] == X3[LieAlgebra(G2l), i]
            end
            @test g3[G2l, :] == g4[G2l, :]
            @test g3[G2l, :] == g4r[G2r, :][[2, 1]]
            @test X3[LieAlgebra(G2l), :] == X4[LieAlgebra(G2l), :]
            @test X4r[LieAlgebra(G2r), :] == X3[LieAlgebra(G2l), :][[2, 1]]

            @test norm(LieAlgebra(G2l), X4) == norm(X1)
            # the in-place Lie bracket may overwrite its first argument
            Z2 = copy(X2)
            Y1 = [0.0 -0.5 2.0; 0.5 0.0 -1.0; 0.0 0.0 0.0]
            lie_bracket!(LieAlgebra(G2l), Z2, Z2, ArrayPartition(Y1[1:2, 1:2], Y1[1:2, 3]))
            @test convert(AbstractMatrix, SpecialEuclideanProductTangentVector(Z2)) ≈ lie_bracket(LieAlgebra(G2l), X1, Y1)
        end
        @testset "Identity element special cases" begin
            @test identity_element(G2l) == one(zeros(3, 3))
            g = identity_element(G2l, SpecialEuclideanMatrixPoint)
            @test g == SpecialEuclideanMatrixPoint(one(zeros(3, 3)))
        end
    end
    @testset "Zero vector special types" begin
        G2l = SpecialEuclideanGroup(2)
        𝔤l = LieAlgebra(G2l)
        X1 = zero_vector(𝔤l, ArrayPartition{Float64})
        @test X1.x[1] == zeros(2, 2)
        @test X1.x[2] == zeros(2)
        G2r = SpecialEuclideanGroup(2; variant = :right)
        𝔤r = LieAlgebra(G2r)
        X2 = zero_vector(𝔤r, ArrayPartition{Float64})
        @test X2.x[1] == zeros(2)
        @test X2.x[2] == zeros(2, 2)
    end
    @testset "Test allocation special case" begin
        G = SpecialEuclideanGroup(2)
        g = [1.0 0.0 0.0; 0.0 1.0 0.0; 0.0 0.0 1.0]
        X = zeros(3, 3)
        g1 = SpecialEuclideanMatrixPoint(g)
        X1 = SpecialEuclideanMatrixTangentVector(X)
        Xa = LieGroups.allocate_result(G, adjoint, g1, X1)
        @test Xa isa SpecialEuclideanMatrixTangentVector
        e = Identity(G)
        Y1 = SpecialEuclideanMatrixTangentVector([0.0 -0.2 0.3; 0.2 0.0 0.1; 0.0 0.0 0.0])
        h1 = SpecialEuclideanMatrixPoint([0.0 -1.0 1.0; 1.0 0.0 2.0; 0.0 0.0 1.0])
        @test isapprox(G, exp(G, e, Y1), exp(G, Y1))
        @test isapprox(LieAlgebra(G), log(G, e, h1), log(G, h1))
        @test isapprox(LieAlgebra(G), log(G, h1, e), log(G, inv(G, h1)))
    end
    @testset "Inverse compositions with a wrapped point as result and input" begin
        G = SpecialEuclideanGroup(2)
        w1 = SpecialEuclideanMatrixPoint([0.0 -1.0 1.0; 1.0 0.0 2.0; 0.0 0.0 1.0])
        w2 = SpecialEuclideanMatrixPoint([1.0 0.0 3.0; 0.0 1.0 -1.0; 0.0 0.0 1.0])
        k = SpecialEuclideanMatrixPoint([1.0 0.0 3.0; 0.0 1.0 -1.0; 0.0 0.0 1.0])
        @test isapprox(G, inv_left_compose!(G, k, w1, k), inv_left_compose(G, w1, w2))
        k = SpecialEuclideanMatrixPoint([1.0 0.0 3.0; 0.0 1.0 -1.0; 0.0 0.0 1.0])
        @test isapprox(G, inv_right_compose!(G, k, k, w1), inv_right_compose(G, w2, w1))
    end
    @testset "Test special cases in expected failing checks and internals" begin
        G = SpecialEuclideanGroup(2)
        𝔤 = LieAlgebra(G)
        Gr = SpecialEuclideanGroup(2; variant = :right)
        g1f = [1.0 0.0 0.0; 0.0 1.0 0.0; 0.0 0.0 2.0]
        eG = Identity(G)
        eGm = identity_element(G)
        @test_throws DomainError is_point(G, g1f; error = :error)
        @test is_point(G, eG; error = :error)
        @test_throws DomainError is_point(G, Identity(Gr); error = :error)

        @test is_point(Gr, Identity(Gr); error = :error)
        @test_throws DomainError is_point(Gr, eG; error = :error)
        @test_throws DomainError is_point(G, g1f; error = :error)
        # non rot
        g2f = [2.0 0.0 0.0; 0.0 1.0 0.0; 0.0 0.0 1.0]
        @test_throws DomainError is_point(G, g2f; error = :error)
        # 2 errors
        g3f = [2.0 0.0 0.0; 0.0 1.0 0.0; 0.0 0.0 2.0]
        @test_throws CompositeManifoldError is_point(G, g3f; error = :error)
        g4f = zeros(2, 2)
        @test_throws DomainError is_point(G, g4f; error = :error)

        X1 = [0.0 -0.23 0.0; 0.23 0.0 1.0; 0.0 0.0 0.0]
        @test is_vector(G, eG, X1; error = :error)
        @test is_vector(G, eGm, X1; error = :error)
        @test is_point(𝔤, X1; error = :error)
        # not affine
        X1f = [0.0 -0.23 0.0; 0.23 0.0 1.0; 0.0 0.0 1.0]
        @test_throws DomainError is_vector(G, eG, X1f; error = :error)
        @test_throws DomainError is_vector(G, eGm, X1f; error = :error)
        @test_throws DomainError is_point(𝔤, X1f; error = :error)
        # test internal fallback as well
        X1ft = SpecialEuclideanMatrixTangentVector(X1f)
        @test ManifoldsBase.check_size(𝔤, X1ft) isa DomainError
        # not skew
        X2f = [0.0 -0.63 0.0; 0.23 0.0 1.0; 0.0 0.0 0.0]
        @test_throws DomainError is_vector(G, eG, X2f; error = :error)
        @test_throws DomainError is_vector(G, eGm, X2f; error = :error)
        @test_throws DomainError is_point(𝔤, X2f; error = :error)
        # neither
        X3f = [0.0 -0.63 0.0; 0.23 0.0 1.0; 0.0 0.0 1.0]
        @test_throws CompositeManifoldError is_vector(G, eG, X3f; error = :error)
        @test_throws CompositeManifoldError is_vector(G, eGm, X3f; error = :error)
        @test_throws CompositeManifoldError is_point(𝔤, X3f; error = :error)
        # wrong size
        X4f = zeros(2, 2)
        @test_throws DomainError is_vector(G, eG, X4f; error = :error)
        @test_throws DomainError is_vector(G, eGm, X4f; error = :error)
        @test_throws DomainError is_point(𝔤, X4f; error = :error)

        # SE2 exp with zero vector
        @test is_identity(G, exp(G, zero_vector(𝔤)))
        G3 = SpecialEuclideanGroup(3)
        @test is_identity(G3, exp(G3, zero_vector(LieAlgebra(G3))))
        # SE3 log at the rotation angle π, where the rotation part must not vanish
        gπ = [1.0 0.0 0.0 1.0; 0.0 -1.0 0.0 2.0; 0.0 0.0 -1.0 3.0; 0.0 0.0 0.0 1.0]
        @test isapprox(G3, exp(G3, log(G3, gπ)), gπ)
        gπP = ArrayPartition([1.0 0.0 0.0; 0.0 -1.0 0.0; 0.0 0.0 -1.0], [1.0, 2.0, 3.0])
        @test isapprox(G3, exp(G3, log(G3, gπP)), gπP)
        # just below π
        θ = π - 1.0e-7
        gθ = [1.0 0.0 0.0 1.0; 0.0 cos(θ) -sin(θ) 2.0; 0.0 sin(θ) cos(θ) 3.0; 0.0 0.0 0.0 1.0]
        @test isapprox(G3, exp(G3, log(G3, gθ)), gθ; atol = 1.0e-13)
    end
    @testset "Identity Subcomponents and rand special case" begin
        G = SpecialEuclideanGroup(2)
        X = zeros(3, 3)
        e = Identity(G)
        𝔤 = LieAlgebra(G)
        @test is_point(𝔤, rand!(G, X; vector_at = e))
        @test all(is_point.(Ref(𝔤), rand(𝔤, 2)))
        eO = Identity(SpecialOrthogonalGroup(2))
        eT = Identity(TranslationGroup(2))
        @test e[G, :Rotation] == eO
        @test e[G, :Translation] == eT
        @test e[G, :] == (eO, eT)
        Gr = SpecialEuclideanGroup(2; variant = :right)
        er = Identity(Gr)
        @test er[Gr, :Rotation] == eO
        @test er[Gr, :Translation] == eT
        @test er[G, :] == (eO, eT)
    end
    @testset "Small angle cases" begin
        G = SpecialEuclideanGroup(2)
        X = hat(LieAlgebra(G), [1.0e-8, 1, 0])
        p = exp(G, X)
        @test X ≈ log(G, p)

        G = SpecialEuclideanGroup(3)
        X = hat(LieAlgebra(G), [1.0e-8, 0, 0, 1, 0, 0])
        p = exp(G, X)
        @test X ≈ log(G, p)
    end
    @testset "exp! and log! with the output sharing memory with the input" begin
        for (n, c) in ((2, [0.3, 1.0, -2.0]), (3, [0.3, -0.2, 0.5, 1.0, -2.0, 0.5]))
            G = SpecialEuclideanGroup(n)
            X = hat(LieAlgebra(G), c)
            g = exp(X) # the matrix exponential
            Y = copy(X)
            @test exp!(G, Y, Y) ≈ g
            h = copy(g)
            @test log!(G, h, h) ≈ X
            XP = ArrayPartition(X[1:n, 1:n], X[1:n, n + 1]) # the product form
            gP = ArrayPartition(g[1:n, 1:n], g[1:n, n + 1])
            YP = copy(XP)
            @test exp!(G, YP, YP) ≈ gP
            hP = copy(gP)
            @test log!(G, hP, hP) ≈ XP
            # output and input share one block only
            YP = copy(XP)
            @test exp!(G, ArrayPartition(YP.x[1], zeros(n)), YP) ≈ gP
            hP = copy(gP)
            @test log!(G, ArrayPartition(zeros(n, n), hP.x[2]), hP) ≈ XP
        end
    end
    @testset "StaticArrays.jl specializations on SE(2)" begin
        G = SpecialEuclideanGroup(2)
        T = ArrayPartition{Float64, Tuple{SMatrix{2, 2, Float64}, SVector{2, Float64}}}
        X = hat(LieAlgebra(G), SA[1, 0, 0.01], T)
        @test X isa ArrayPartition{Float64, Tuple{SMatrix{2, 2, Float64, 4}, SVector{2, Float64}}}

        X = hat(LieAlgebra(G), SA[1, 0, 0.01], ArrayPartition)
        @test X isa ArrayPartition{Float64, Tuple{Matrix{Float64}, Vector{Float64}}}
    end
    @testset "The Group Action of SE(2) on ℝ²" begin
        G = SpecialEuclideanGroup(2)
        Gr = SpecialEuclideanGroup(2; variant = :right)
        M = Euclidean(2)
        A = GroupAction(LeftMultiplicationGroupAction(), G, M)
        Ar = GroupAction(LeftMultiplicationGroupAction(), Gr, M)
        # Default form: Matrix multiplication
        g = (1 / sqrt(2)) .* [1.0 1.0 sqrt(2); -1.0 1.0 0.0; 0.0 0.0 sqrt(2)]
        p = [1.0, 0.0]
        X = [0.23, 0.1]
        q = zero(p)
        Y = zero(X)
        gp = apply(A, g, p)
        apply!(A, q, g, p)
        @test gp == q
        Xp = diff_apply(A, g, X, p)
        diff_apply!(A, Y, g, X, p)
        @test Xp == Y
        # Left variant: Rotation part first
        gL = ArrayPartition((1 / sqrt(2)) * [1.0 1.0; -1.0 1.0], [1.0, 0.0])
        gpL = apply(A, gL, p)
        apply!(A, q, gL, p)
        @test gpL == q
        @test gpL ≈ gp
        XpL = diff_apply(A, gL, X, p)
        diff_apply!(A, Y, gL, X, p)
        @test XpL == Y
        @test XpL ≈ Xp
        # Right variant: Translation part first
        gR = ArrayPartition([1.0, 0.0], (1 / sqrt(2)) * [1.0 1.0; -1.0 1.0])
        gpR = apply(Ar, gR, p)
        apply!(Ar, q, gR, p)
        @test gpR == q
        @test gpR ≈ gp
        XpR = diff_apply(Ar, gR, X, p)
        diff_apply!(Ar, Y, gR, X, p)
        @test XpR == Y
        @test XpR ≈ Xp
    end
end

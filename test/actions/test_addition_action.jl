using LieGroups, Test
using Manifolds: Euclidean

@testset "Addition Action" begin
    G = TranslationGroup(3)
    M = Euclidean(3)
    a = AdditionGroupAction()
    A = GroupAction(a, G, M)
    g = [1.0, 2.0, 3.0]
    p = [4.0, 5.0, 6.0]
    gp = g + p
    @test apply(A, g, p) ≈ gp
    q = similar(p)
    apply!(A, q, g, p)
    @test q ≈ gp
    @test apply(A, Identity(G), p) == p

    X = [1.0, 0.0, 0.0]
    Y = similar(X)
    diff_apply!(A, Y, g, p, X)
    @test Y ≈ X

    Z = similar(X)
    diff_group_apply!(A, Z, g, p, X)
    @test Z ≈ X
    @test eltype(diff_group_apply(A, Identity(G), Float32.(p), Float32.(X))) == Float32
    Xb = big.(X) ./ 3
    @test diff_group_apply(A, Identity(G), big.(p), Xb) == Xb
end

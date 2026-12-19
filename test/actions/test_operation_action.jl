using LieGroups, Test

@testset "Group Operation as a Group Action" begin
    a1 = RightGroupOperationAction()
    a2 = LeftGroupOperationAction()
    @test switch(a1) == a2
    @test switch(a2) == a1
    a3 = inv(a1)
    @test inv(a3) == a1
    a4 = inv(a2)
    @test inv(a4) == a2
    @test switch(a3) == a4
    @test switch(a4) == a3

    M = LieGroups.Test.DummyManifold()
    op = LieGroups.Test.DummyOperation()
    G = LieGroup(M, op)
    A1 = GroupOperationAction(G, a1)
    A2 = GroupOperationAction(G, a2)
    A3 = GroupOperationAction(G, a3)
    A4 = GroupOperationAction(G, a4)
    @test inv(A1) == A3
    @test inv(A2) == A4
    @test inv(A3) == A1
    @test inv(A4) == A2
    As = [A1, A2, A3, A4]
    for A in As
        @test base_lie_group(A) == G
        @test base_manifold(A) == G
    end

    G2 = GeneralLinearGroup(2)
    g = [2.0 1.0; 0.0 1.0]
    h = [1.0 0.0; 3.0 1.0]
    A5 = GroupOperationAction(G2, a3)
    @test apply(A5, g, h) ≈ h * inv(g)
    @test apply(A5, Identity(G2), h) == h
end

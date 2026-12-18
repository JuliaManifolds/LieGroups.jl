using LieGroups, Test
using StaticArrays
using ManifoldsBase

@testset "Addition Operation" begin
    @testset "Base.:+ and Base.:- with the Identity" begin
        e = Identity(AdditionGroupOperation())
        @test (+e) === e
        @test (e + e) === e
        g = 2
        @test (g + e) == g
        @test (e + g) == g
        @test (g - e) == g
        @test (e - g) == -g
        @test (e - e) === e
        @test (-e) === e
        G = LieGroup(LieGroups.Test.DummyManifold(), AdditionGroupOperation())
        @test identity_element(G, Float64) == 0.0
        @test identity_element(G, Array{Float64, 0}) == fill(0.0)
        @test identity_element(G, SArray{Tuple{}, Float64}) == @SArray fill(0.0)
        @test identity_element(G, SArray{Tuple{}, Float64}) isa SArray{Tuple{}, Float64}
        z = ManifoldsBase.ZeroVector()
        @test (e + z) === e
        @test (z + e) === e
        @test (e - z) === e
        @test (z - e) === e
    end
end

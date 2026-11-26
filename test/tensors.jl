@testset "Paper tensor definitions" begin
    M = @SMatrix [3. 0.7;0.7 1.]
    L = @SMatrix [0.2 -0.8;0.5 -0.1] # conventional ∂v_i/∂x_j
    C = M*transpose(L)
    T = @SMatrix [1. 2.;2. -0.5]
    rates = @inferred relative_deformations(M,C,T)
    @test rates.W ≈ transpose(L)
    @test rates.V ≈ (L+transpose(L))/2
    @test rates.Omega ≈ (transpose(L)-L)/2
    @test rates.P ≈ -(M\T+T/M)/4
    @test rates.V == strain_rate(M,C)
    @test rates.Omega == rotation_rate(M,C)
    @test rates.P == rearrangement_rate(M,T)
    @test geometrical_rate(C) == C+transpose(C)
    @test issymmetric(rates.P)
    @test tr(rates.Omega) == 0
    rigid = @SMatrix [0. -2.;2. 0.]
    @test strain_rate(M,M*transpose(rigid)) ≈ zero(M) atol=1e-14
    @test rotation_rate(M,M*transpose(rigid))[1,2] ≈ 2
    Msingular = @SMatrix [4. 0.;0. 0.]
    @test velocity_gradient(Msingular,Msingular) ≈ @SMatrix [1. 0.;0. 0.]
    @test velocity_gradient(zero(M),C) == zero(M)
    @test_throws SingularException velocity_gradient(Msingular,C;singular=:error)
    @test_throws ArgumentError velocity_gradient(M,C;singular=:identity)
    @test_throws DomainError velocity_gradient(-M,C)
    @test_throws ArgumentError velocity_gradient(M,C;rtol=-1)
    @test_throws DimensionMismatch velocity_gradient(zeros(2,3),C)
    @test_throws ArgumentError velocity_gradient(C,C)
    @test_throws ArgumentError rearrangement_rate(M,C)
    @test velocity_gradient(Matrix(M),Matrix(C)) ≈ transpose(L)
    @test velocity_gradient([M,M],[C,C]) ≈ [transpose(L),transpose(L)]
    @test relative_deformations([M],[C],[T]).P ≈ [rates.P]
    @test_throws DimensionMismatch strain_rate([M,M],[C])
    @test internal_strain(4M,M) ≈ log(2)*one(M)
    @test internal_strain(@SMatrix([4. 0.;0. 0.25])) ≈ @SMatrix [log(2.) 0.;0. -log(2.)]
    reference = @SMatrix [2. -0.3;-0.3 1.]
    @test internal_strain(M,reference) ≈ (log(Matrix(M))-log(Matrix(reference)))/2
    @test internal_strain(M,2) ≈ internal_strain(M,2I)
    @test internal_strain([M],[reference]) ≈ [internal_strain(M,reference)]
    @test_throws DomainError internal_strain(Msingular)
    @test all(isnan,internal_strain(Msingular;invalid=:nan))
    @test_throws DomainError internal_strain(M,0)
    for D in 1:4
        A = SMatrix{D,D}(reshape(Float64.(1:D*D),D,D))
        S = A+transpose(A)
        @test unpack_symmetric(pack_symmetric(S)) == S
        @test unpack_symmetric(collect(pack_symmetric(S))) == S
        @test pack_symmetric(Matrix(S)) == pack_symmetric(S)
    end
    @test_throws DimensionMismatch unpack_symmetric([1.,2.])
end

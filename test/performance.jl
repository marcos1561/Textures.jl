function buffer_allocations(n)
    g = RegularGrid((8,8);extent=(2.,2.))
    p = [SVector(sin(k),cos(k)) for k in 1:n+1]
    l = [(k,k+1) for k in 1:n]
    s = texture_sum(g,p,l)
    geo = geometrical_sum(g,p,p,l;dt=1.)
    texture_sum!(s.sum,s.count,g,p,l)
    geometrical_sum!(geo.C,geo.count,g,p,p,l;dt=1.,transport_buffer=geo.transport)
    return (@allocated(texture_sum!(s.sum,s.count,g,p,l)),
            @allocated(geometrical_sum!(geo.C,geo.count,g,p,p,l;dt=1.,transport_buffer=geo.transport)))
end
@testset "Reusable kernels have bounded allocations" begin
    buffer_allocations(10)
    small,big = buffer_allocations(10),buffer_allocations(10_000)
    @test big[1] <= small[1]+1024
    @test big[2] <= small[2]+1024
end

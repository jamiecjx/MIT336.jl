export create_point_cloud

function create_point_cloud(N, μ, σ)
    x = randn(ComplexF64, N)
    x .*= σ
    x .+= μ
end




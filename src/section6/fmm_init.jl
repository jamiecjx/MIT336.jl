export refine_multipole_moments!
export build_lists!, well_separated

function refine_multipole_moments!(Q::QuadNode{T}, k::Int, depth::Int) where T
    stack = QuadNode{T}[Q]
    depth_stack = Int[depth]

    @inbounds while !isempty(stack)
        q = pop!(stack)
        d = pop!(depth_stack)
        compute_multipole_moments_and_mass_2d!(q, k)
        d == 0 && continue
        subdivide!(q)
        d -= 1
        push!(stack, q.tl); push!(depth_stack, d)
        push!(stack, q.tr); push!(depth_stack, d)
        push!(stack, q.bl); push!(depth_stack, d)
        push!(stack, q.br); push!(depth_stack, d)
    end
end


function build_lists!(Q::QuadNode{T}, θ=0.25) where T
    function traverse(A::QuadNode{T})
        if A.divided
            traverse(A.tl)
            traverse(A.tr)
            traverse(A.bl)
            traverse(A.br)
        else
            A.interaction_list = QuadNode{T}[]
            A.near_neighbours = QuadNode{T}[]
            build_lists!(A, Q, θ)
        end
    end
    traverse(Q)
end

function build_lists!(A::QuadNode{T}, B::QuadNode{T}, θ) where T

    # CASE 1: well separated → multipole
    if well_separated(A, B, θ)
        push!(A.interaction_list, B)
        return
    end

    # CASE 2: B is leaf → direct interaction
    if A === B || !B.divided
        push!(A.near_neighbours, B)
        return
    end

    # CASE 3: not separated and B is internal → recurse
    build_lists!(A, B.tl, θ)
    build_lists!(A, B.tr, θ)
    build_lists!(A, B.bl, θ)
    build_lists!(A, B.br, θ)
end

@inline function well_separated(A, B, θ)
    ax, ay = real(A.center), imag(A.center)
    bx, by = real(B.center), imag(B.center)
    dx = abs(ax - bx)
    dy = abs(ay - by)
    return B.size ≤ θ * max(dx, dy)
end
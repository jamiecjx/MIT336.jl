export eval_potential, eval_potential!, eval_potential_all

@inline function process_box!(near_neighbours, q, xp, yp, y, t::T, k) where T<:Complex
    if xp-1 ≤ q.x ≤ xp+1 && yp-1 ≤ q.y ≤ yp+1
        push!(near_neighbours, q)
    else
        t += potential_2d(q.moments, y, q.center, q.mass, k)
    end

    return t
end


@inline function process_box!(near_neighbours, q, xp, yp, y, t, k)
    if xp-1 ≤ q.x ≤ xp+1 && yp-1 ≤ q.y ≤ yp+1
        push!(near_neighbours, q)
    else
        t .+= potential_2d(q.moments, y, q.center, q.mass, k)
    end

    return t
end


function eval_potential(Q::QuadNode{T}, y::Vector{Complex{T}}, depth, k) where T
    t = zero(y)
    if length(y) == 0
        return t
    end
    xp = 0
    yp = 0
    for l=1:depth
        mx, my = Q.center.re, Q.center.im
        xp = 2xp + (y[1].re ≥ mx)
        yp = 2yp + (y[1].im ≥ my)
        if y[1].re ≥ mx
            if y[1].im ≥ my
                Q = Q.tr
            else
                Q = Q.br
            end
        else
            if y[1].im ≥ my
                Q = Q.tl
            else
                Q = Q.bl
            end
        end
    end
    for q in Q.interaction_list
        potential_2d!(t, q.moments, y, q.center, q.mass, k)
    end
    for q in Q.near_neighbours
        potential_2d_direct!(t, q.points, y, q.masses)
    end
    t
end


function eval_potential!(ϕ, Q::QuadNode{T}, y::Union{Complex{T}, Vector{Complex{T}}}, depth, k) where T
    @assert length(ϕ) == length(y) "input and destination must be same size"
    if length(y) == 0
        return ϕ
    end
    xp = 0
    yp = 0
    for l=1:depth
        mx, my = Q.center.re, Q.center.im
        xp = 2xp + (y[1].re ≥ mx)
        yp = 2yp + (y[1].im ≥ my)
        if y[1].re ≥ mx
            if y[1].im ≥ my
                Q = Q.tr
            else
                Q = Q.br
            end
        else
            if y[1].im ≥ my
                Q = Q.tl
            else
                Q = Q.bl
            end
        end
    end
    for q in Q.interaction_list
        potential_2d!(ϕ, q.moments, y, q.center, q.mass, k)
    end
    for q in Q.near_neighbours
        potential_2d_direct!(ϕ, q.points, y, q.masses)
    end
    ϕ
end

function eval_potential_all(Q::QuadNode{T}, depth, k) where T
    stack = QuadNode{T}[Q]
    N = length(Q.points)
    ϕ = zeros(T, N)
    while !isempty(stack)
        q = pop!(stack)
        if q.divided
            push!(stack, q.tr)
            push!(stack, q.tl)
            push!(stack, q.br)
            push!(stack, q.bl)
        else
            eval_potential!(@view(ϕ[q.indices]), Q, q.points,  depth, k)
        end
    end
    ϕ
end
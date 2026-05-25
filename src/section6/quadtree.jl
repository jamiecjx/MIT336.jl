export QuadNode
export subdivide!, refine!

mutable struct QuadNode{T}
    center::Complex{T}
    size::T

    points::Vector{Complex{T}}
    masses::Vector{T}
    indices::Vector{Int}
    mass::T

    tl::Union{Nothing, QuadNode{T}}
    tr::Union{Nothing, QuadNode{T}}
    bl::Union{Nothing, QuadNode{T}}
    br::Union{Nothing, QuadNode{T}}

    level::Int
    x::Int
    y::Int

    interaction_list::Union{Nothing, Vector{QuadNode{T}}}
    near_neighbours::Union{Nothing, Vector{QuadNode{T}}}

    moments::Union{Nothing, Vector{Complex{T}}}

    divided::Bool
end

function QuadNode(center::Complex{T}, size::T) where T
    QuadNode(center, size,
        Complex{T}[], T[], Int[], zero(T),
        nothing, nothing, nothing, nothing,
        0,0,0,
        nothing, nothing, 
        nothing,
        false
    )
end

@inline function quadrant(p, mx, my)
    (real(p) >= mx) + 2*(imag(p) >= my)
end


function subdivide!(Q::QuadNode{T}) where T
    mx, my = Q.center.re, Q.center.im

    tlpoints = Complex{T}[]
    trpoints = Complex{T}[]
    blpoints = Complex{T}[]
    brpoints = Complex{T}[]
    tlmasses = T[]
    trmasses = T[]
    blmasses = T[]
    brmasses = T[]
    tlindices = Int[]
    trindices = Int[]
    blindices = Int[]
    brindices = Int[]

    pts = Q.points
    ms = Q.masses
    inds = Q.indices

    @inbounds for i in eachindex(pts)
        p = pts[i]
        m = ms[i]
        j = inds[i]
        if p.re < mx
            if p.im < my
                push!(blpoints, p)
                push!(blmasses, m)
                push!(blindices, j)
            else
                push!(tlpoints, p)
                push!(tlmasses, m)
                push!(tlindices, j)
            end
        else
            if p.im < my
                push!(brpoints, p)
                push!(brmasses, m)
                push!(brindices, j)
            else
                push!(trpoints, p)
                push!(trmasses, m)
                push!(trindices, j)
            end
        end
    end
    size = Q.size
    center = Q.center
    Q.tl = QuadNode(
        center+size/2*(-1+1im), size/2,
        tlpoints,tlmasses,tlindices,Q.mass,
        nothing, nothing, nothing, nothing,
        Q.level+1,2Q.x,2Q.y+1,
        nothing, nothing, 
        nothing,
        false
    )

    Q.tr = QuadNode(
        center+size/2*(1+1im), size/2,
        trpoints,trmasses,trindices,Q.mass,
        nothing, nothing, nothing, nothing,
        Q.level+1,2Q.x+1,2Q.y+1,
        nothing, nothing, 
        nothing,
        false
    )

    Q.bl = QuadNode(
        center+size/2*(-1-1im), size/2,
        blpoints,blmasses,blindices,Q.mass,
        nothing, nothing, nothing, nothing,
        Q.level+1,2Q.x,2Q.y,
        nothing, nothing, 
        nothing,
        false
    )

    Q.br = QuadNode(
        center+size/2*(1-1im), size/2,
        brpoints,brmasses,brindices,Q.mass,
        nothing, nothing, nothing, nothing,
        Q.level+1,2Q.x+1,2Q.y,
        nothing, nothing, 
        nothing,
        false
    )

    Q.divided = true
end

function refine!(Q::QuadNode, depth::Int)
    depth == 0 && return
    subdivide!(Q)
    refine!(Q.tl, depth - 1)
    refine!(Q.tr, depth - 1)
    refine!(Q.bl, depth - 1)
    refine!(Q.br, depth - 1)
end

function Base.show(io::IO, Q::QuadNode{T}) where T
    print(io, "QuadNode(center=$(Q.center), size=$(Q.size))")
end
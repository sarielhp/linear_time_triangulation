module Validation
# Independent output validator: no triangulator geometry predicates, maps,
# ray indexes, or boundary-word surgery are used here.
cross(a,b,c) = (b[1]-a[1])*(c[2]-a[2])-(b[2]-a[2])*(c[1]-a[1])
area2(p) = sum(p[i][1]*p[mod1(i+1,length(p))][2]-
    p[i][2]*p[mod1(i+1,length(p))][1] for i in eachindex(p))
key(a,b) = minmax(a,b)
boundary_edge(a,b,n) = abs(a-b) == 1 || abs(a-b) == n-1
crosses(a,b,c,d) = sign(cross(a,b,c))*sign(cross(a,b,d)) < 0 &&
    sign(cross(c,d,a))*sign(cross(c,d,b)) < 0

function inside(p,q)
    flag = false
    for i in eachindex(p)
        a,b = p[i],p[mod1(i+1,length(p))]
        if (a[2]>q[2]) != (b[2]>q[2])
            x = a[1]+(q[2]-a[2])*(b[1]-a[1])/(b[2]-a[2])
            x > q[1] && (flag = !flag)
        end
    end
    flag
end

function check(p, triangles, diagonals)
    n = length(p)
    @assert length(triangles) == n-2
    @assert length(diagonals) == n-3
    @assert length(Set(key(a,b) for (a,b) in diagonals)) == n-3
    multiplicity = Dict{Tuple{Int,Int},Int}()
    direction = Dict{Tuple{Int,Int},Int}()
    total = zero(p[1][1])
    for t in triangles
        @assert all(i -> 1 <= i <= n,t) && length(Set(t)) == 3
        a,b,c = p[t[1]],p[t[2]],p[t[3]]
        signed = cross(a,b,c)
        @assert signed > 0
        total += signed
        for j in 1:3
            u,v = t[j],t[mod1(j+1,3)]
            e = key(u,v)
            multiplicity[e] = get(multiplicity,e,0)+1
            direction[e] = get(direction,e,0)+(u<v ? 1 : -1)
        end
    end
    @assert total == abs(area2(p))
    for i in 1:n
        @assert get(multiplicity,key(i,mod1(i+1,n)),0) == 1
    end
    internal = Set(key(a,b) for (a,b) in diagonals)
    @assert internal == Set(e for e in keys(multiplicity) if !boundary_edge(e...,n))
    for e in internal
        @assert multiplicity[e] == 2 && direction[e] == 0
        a,b = p[e[1]],p[e[2]]
        @assert inside(p,((a[1]+b[1])/2,(a[2]+b[2])/2))
    end
    edges = collect(keys(multiplicity))
    for i in eachindex(edges), j in i+1:length(edges)
        a,b = edges[i]; c,d = edges[j]
        @assert !crosses(p[a],p[b],p[c],p[d])
    end
    true
end
end

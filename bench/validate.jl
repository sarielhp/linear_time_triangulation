module LinearValidation
# Linear-time triangulation check. Triangles must be n-2 counterclockwise
# index triples; each polygon edge i->i+1 must occur once in that direction,
# and every other directed edge must be matched by its reverse. The triangles
# then form a positive 2-chain with boundary the polygon, so they cover each
# interior point exactly once (degree argument): a triangulation of P.

cross(p, a, b, c) = widemul(p[b][1]-p[a][1], p[c][2]-p[a][2]) -
                    widemul(p[b][2]-p[a][2], p[c][1]-p[a][1])

function check(p, triangles)
    n = length(p)
    length(triangles) == n-2 || error("expected $(n-2) triangles, got $(length(triangles))")
    count = Dict{Tuple{Int,Int},Int}()
    sizehint!(count, 3length(triangles))
    for t in triangles
        all(i -> 1 <= i <= n, t) && length(unique(t)) == 3 || error("bad triangle $t")
        cross(p, t...) > 0 || error("triangle $t is not counterclockwise")
        for j in 1:3
            e = (t[j], t[mod1(j+1,3)])
            count[e] = get(count, e, 0) + 1
            count[e] == 1 || error("directed edge $e used twice")
        end
    end
    for (a, b) in keys(count)
        boundary = b == mod1(a+1, n)
        reverse = haskey(count, (b, a))
        boundary && reverse && error("boundary edge ($a,$b) used in reverse")
        !boundary && !reverse && error("unmatched edge ($a,$b)")
    end
    for i in 1:n
        haskey(count, (i, mod1(i+1,n))) || error("boundary edge $i missing")
    end
    true
end
end

module MonotoneTriangulation

import BasicCompGeometry
export triangulate_monotone

"""
    triangulate_monotone(vertices)

Triangulate a simple CCW x-monotone polygon of exact rational coordinate pairs.
Preconditions: at least three vertices, distinct x coordinates, no collinear
triples, no repeated closing vertex. Return the library's one-based triangle
and diagonal indices without sorting or renumbering. O(k) exact operations and
space, including tuple-to-library-point conversion; input is not mutated.
"""
function triangulate_monotone(vertices)
    points=[BasicCompGeometry.Point{2,Rational{BigInt}}(p) for p in vertices]
    BasicCompGeometry.triangulate_monotone(points;kernel=BasicCompGeometry.ExactKernel())
end

# Each CCW perimeter edge lists, in traversal order, the original vertices
# whose inward vertical rays terminate on it.
function triangulate_reports(vertices,contacts,order)
    n = length(order)
    triangles = NTuple{3,Int}[]
    diagonals = Tuple{Int,Int}[]
    pieces = Vector{Int}[]
    for (i,report) in pairs(contacts)
        isempty(report) && continue
        # The perimeter edge runs from i to j with the piece on its left.
        j = mod1(i+1,n)
        ids = [j;reverse(report);i]
        result = triangulate_monotone(vertices[ids])
        append!(triangles,(ntuple(k->order[ids[t[k]]],3) for t in result.triangles))
        append!(diagonals,(minmax(order[ids[a]],order[ids[b]]) for (a,b) in result.diagonals))
        push!(pieces,order[ids])
        for k in 1:length(ids)-1
            a,b = ids[k],ids[k+1]
            a < b && b-a != 1 && !(a == 1 && b == n) &&
                push!(diagonals,minmax(order[a],order[b]))
        end
    end
    length(triangles) == n-2 && length(diagonals) == n-3 ||
        error("monotone pieces do not cover the polygon")
    (;triangles,diagonals,pieces)
end

end

using QuickEnv # silent
include("../src/LinearTimeTriangulations.jl")
using .LinearTimeTriangulations
include("lens.jl")

columns = circshift(lens_abscissas(20), 3)
polygon = [(x,paper_height(x,20)) for x in columns]
function root_trace(event, info)
    event === :centroid || return
    # The closed root has one boundary run and counts all 20 original edges.
    info.face.marks == 20 && length(info.face.entries) == 1 || return
    walls = sort([Int(w.a.point[1]) for w in info.subdivision.gaps])
    weights = [cell.marks for cell in info.subdivision.cells]
    x = Int(info.choice.gap.a.point[1])
    @assert walls == [6,11] && sort(weights) == [4,7,9] && x == 11
    println("Root trial columns: ", join(walls,", "), ". Chosen cut: x = ", x, ".")
end

# Lower the direct-base and leaf cutoffs on this 20-vertex toy example so the
# 16-edge supplier block builds a non-base sample (default defaults use 64/48).
centroid_mesh = Centroid.triangulate(polygon; audit=root_trace,
    base_limit=12, fine_floor=10, sample_divisor=8, root_stop=10)
di_mesh = DI.triangulate(polygon; K=16)
chazelle_mesh = Chazelle.triangulate(polygon; beta=1//5, base_size=8)
@assert length(centroid_mesh.triangles) == length(di_mesh.triangles) ==
        length(chazelle_mesh.triangles) == 18
println("All three algorithms (Centroid, DI, Chazelle) returned 18 triangles on the 20 original vertices.")

frame = (-2,-110,21,110)
chain = Centroid.decompose_chain(polygon; frame)
di_chain = DI.decompose_chain(polygon; frame, K=16)
ch_chain = Chazelle.decompose_chain(polygon; frame, beta=1//5, base_size=8)
@assert all(
    (a.point,a.carrier) == (b.point,b.carrier) == (c.point,c.carrier)
    for (a,b,c) in zip(chain.hits,di_chain.hits,ch_chain.hits))
println("The open chain has ", length(chain.faces), " interior face walks (identical across all three).")

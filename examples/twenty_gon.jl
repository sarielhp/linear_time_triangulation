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

centroid_mesh = Centroid.triangulate(polygon; audit=root_trace)
di_mesh = DI.triangulate(polygon; K=16)
@assert length(centroid_mesh.triangles) == length(di_mesh.triangles) == 18
println("Both algorithms returned 18 triangles on the 20 original vertices.")

frame = (-2,-110,21,110)
chain = Centroid.decompose_chain(polygon; frame)
di_chain = DI.decompose_chain(polygon; frame, K=16)
@assert all(
    (a.point,a.carrier) == (b.point,b.carrier) for (a,b) in zip(chain.hits,di_chain.hits))
println("The open chain has ", length(chain.faces), " interior face walks.")

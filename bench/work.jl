using QuickEnv # silent
include("compare_centroid_di.jl")

# A separate untimed pass relates the wall-clock table to the two cut searches.
println("family,vertices,centroid_cuts,projected_ends,finishing_sweeps,di_searches,di_multiround,di_max_rounds")
for family in ("comb","spiral","star")
    points = instance(family,1024)
    hp = HP.triangulate(points;strategy=:centroid)
    di = DI.triangulate(points;K=16)
    for out in (hp,di)
        LinearValidation.check(points,out.triangles)
    end
    a,b = hp.stats,di.stats
    println(join((family,length(points),a.cuts,a.endpoint_trials,a.local_searches,
        b.searches,b.multiround_searches,b.max_rounds),','))
end

using QuickEnv # silent
include("compare_linear.jl")

# A separate untimed pass relates the wall-clock table to operation counts.
println("family,vertices,centroid_cuts,projected_ends,finishing_sweeps,di_searches,di_multiround,di_max_rounds,chazelle_merges,chazelle_oracle_queries,chazelle_fusion_steps,chazelle_conf_splits,chazelle_shielding_steps")
for family in ("comb","spiral","star")
    points = instance(family,1024)
    hp = HP.triangulate(points;strategy=:centroid)
    di = DI.triangulate(points;K=16)
    ch = CT.triangulate(points;beta=1//5,base_size=8)
    for out in (hp,di,ch)
        LinearValidation.check(points,out.triangles)
    end
    a,b,c = hp.stats,di.stats,ch.stats
    println(join((family,length(points),a.cuts,a.endpoint_trials,a.local_searches,
        b.searches,b.multiround_searches,b.max_rounds,
        c.merges,c.oracle_queries,c.fusion_steps,c.conformality_splits,c.shielding_steps),','))
end

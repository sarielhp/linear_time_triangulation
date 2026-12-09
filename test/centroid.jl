@testset "Centroid subdivision at the twenty-gon root" begin
    g = lens_geometry()
    # Exercise a non-base 16-edge supplier on the 20-gon lens fixture.
    run = S.build!(S.layout(g;strategy=:centroid);base_limit=12,fine_floor=10,sample_divisor=8)
    root = S.polygon_root(g)
    trees = []
    audit(event,payload) = event == :centroid && push!(trees,payload)
    gap = S.find_cut(g,root,run.blocks[1],run.padded,run.suppliers,run.stats;audit)
    trial = only(trees).subdivision
    @test sort([w.a.point[1] for w in trial.gaps]) == [6,11]
    @test sort([f.marks for f in trial.cells]) == [4,7,9]
    @test gap.a.point[1] == 11
    @test S.centroid_choice(S.TrialSubdivision(root),false) == (;gap=nothing,cell=1)

    # Reinstalling a complete gap, even from its other endpoint, changes nothing.
    w = first(trial.gaps)
    S.install_trial!(g,trial,S.Gap(w.b,w.a))
    @test length(trial.gaps) == 2 && length(trial.cells) == 3
end

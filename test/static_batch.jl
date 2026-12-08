# Project all inward rays on a small fixed disk by direct scan. Independently
# retain the heavy side of each surviving suggestion using successive splits.
function check_batch_boundary(g,f,stats)
    segments = S.expand(g,f)
    arcs = S.LightArc[]
    for (p,d) in S.inward_rays(segments)
        gap = S.Gap(p,S.direct_hit(g,segments,p.point,d))
        a,b = S.locate(g,f,p,d),S.locate(g,f,gap.b,-d)
        counts = S.selected_counts(f,S.split_face(f,gap,a,b,0))
        5min(counts...) >= sum(counts) && continue
        push!(arcs,S.light_arc(f,gap,a,b,counts,-length(arcs)-1))
    end

    current = f
    for arc in arcs
        gap = S.Gap(arc.wall.a,arc.wall.b)
        d = S.direction(gap)
        a = S.locate(g,current,gap.a,d)
        isnothing(a) && continue
        b = S.locate(g,current,gap.b,-d)
        @test !isnothing(b)
        current = first(S.split_face(current,gap,a,b,arc.wall.id))
    end
    expected = walk_signature([(s.a.point,s.b.point,s.carrier) for s in S.expand(g,current)])
    for ordered in (arcs,reverse(arcs))
        mixed = isempty(ordered) ? ordered : [ordered;first(ordered)]
        disk = S.splice_batch(f,mixed,stats)
        @test walk_signature([(s.a.point,s.b.point,s.carrier) for s in S.expand(g,disk)]) == expected
        @test (disk.marks,disk.sides) == (current.marks,current.sides)
    end
end

@testset "Static batch on nested, duplicated and adjoining fixed-face arcs" begin
    stats = S.Statistics()
    for (n,seed) in ((29,5),(43,2),(67,7))
        pts = production_point.(ExactOracle.radial(n,seed))
        out = S.triangulate(pts;strategy=:batch)
        g = out.run.geometry
        check_batch_boundary(g,S.polygon_root(g),stats)
        for b in out.run.blocks[2:3]
            check_batch_boundary(g,S.open_root(g,b.lo,b.hi,b.extreme),stats)
        end
    end
    @test stats.nested_arcs > 0
    @test stats.duplicate_arcs > 0
    @test stats.adjacent_arcs > 0
end

@testset "Open-chain static search against exact face and contact oracle" begin
    xs = circshift(lens_abscissas(64),3)
    chain = [(x,paper_height(x,64)) for x in xs]
    for p in (chain,reverse(chain))
        check_chain(p,(-2,-1200,70,1200);strategy=:batch)
    end
end

function compact_cut(n)
    pts = [S.point((i,i^2)) for i in 0:n]
    g = S.Geometry(pts,S.rectangle(-1,-1,n+1,n^2+1),false)
    f = S.open_root(g,0,n,n)
    t = S.Scalar(n÷2+1//2)
    p = S.chain_contact(g,t)
    up,down = S.locate(g,f,p,1),S.locate(g,f,p,-1)
    @test up.interior && down.interior
    @test up.slot != down.slot
    @test f.entries[up.slot].id == 1 && f.entries[down.slot].id == -1
    tip = S.chain_contact(g,0)
    up_tip,down_tip = S.locate(g,f,tip,1),S.locate(g,f,tip,-1)
    @test up_tip.slot == down_tip.slot
    @test !up_tip.interior && !down_tip.interior
    gap = S.Gap(p,S.frame_exit(g,p.point,1))
    return (;g,f,gap)
end

@testset "Compact bank splits, slit visits, and polygon seam" begin
    small,large = compact_cut(32),compact_cut(32768)
    entry_counts = Int[]
    for case in (small,large)
        (;g,f,gap) = case
        a,b = S.split_face(g,f,gap,1)
        @test a.marks+b.marks == f.marks
        @test a.sides == b.sides == 1
        @test a.entries[end].a == gap.a && b.entries[end].a == gap.b
        @test any(e->e.kind == S.BANK && e.id == -1,a.entries) ||
            any(e->e.kind == S.BANK && e.id == -1,b.entries)
        @test sum(S.edge_mass,Iterators.flatten((a.entries,b.entries))) == f.marks
        push!(entry_counts,length(a.entries)+length(b.entries))
    end
    @test entry_counts[1] == entry_counts[2]
    small_alloc = @allocated S.split_face(small.g,small.f,small.gap,1)
    large_alloc = @allocated S.split_face(large.g,large.f,large.gap,1)
    @test large_alloc <= 2small_alloc
    g = lens_geometry()
    p = S.chain_contact(g,0)
    duplicate = S.chain_contact(g,S.edge_count(g))
    f = S.polygon_root(g)
    q = S.chain_at_x(g,8,p.point[1])
    visit = S.locate(g,f,duplicate,-1)
    @test visit.slot == 1 && visit.contact.parameter == 0
    @test q.parameter != p.parameter
    a,b = S.split_face(g,f,S.Gap(duplicate,q),1)
    @test a.marks+b.marks == 20
    @test a.sides+b.sides == 2
end

@testset "Prior wall endpoint and all incident probe groups" begin
    pts = S.point.([(0,0),(2,0),(1,3),(4,4)])
    g = S.Geometry(pts,S.rectangle(-1,-1,5,5),false)
    b = S.Block(0,3,4,3)
    initial = S.open_root(g,0,3,b.extreme)
    faces,walls = [initial],S.Gap[]
    p = S.chain_contact(g,1)
    q = S.chain_at_x(g,3,p.point[1])
    add_known_gap!(g,faces,walls,S.Gap(p,q))
    add_known_gap!(g,faces,walls,S.Gap(p,S.frame_exit(g,p.point,-1)))
    @test sum(f.marks for f in faces) == initial.marks
    @test sum(f.sides for f in faces) == 4
    explicit_only = only(findall(faces) do f
        !any(e->e.kind == S.BANK && S.touches(e,p),f.entries) &&
            any(e->e.kind == S.WALL && S.touches(e,p),f.entries)
    end)
    groups = [[i] for i in eachindex(faces)]
    labels = collect(eachindex(faces))
    map = S.probe_map(g,b,faces,groups,labels,labels)
    # Make the first exact tie a chain segment, rather than the explicit wall.
    first_bank = first(s for s in map.probe if s.carrier > 0 && (s.a.point == p.point || s.b.point == p.point))
    pushfirst!(map.probe,first_bank)
    stats = S.Statistics()
    winner = S.direct_hit(g,map.probe,p.point,1;inclusive=true)
    @test S.on_chain(winner) && winner.point == p.point
    @test explicit_only in S.incident_groups(map,winner,stats)
    @test length(S.incident_groups(map,winner,stats)) == 3
    # A wall-end candidate can also expose an opposite unsplit bank run.
    @test any(e->e.kind == S.BANK && S.interior_contact(e,q),Iterators.flatten(f.entries for f in faces))
    @test S.incident_groups(map,S.Contact(q.point,0,S.Scalar(0)),stats) ==
        S.incident_groups(map,q,stats)
    hit = S.physical_query(g,S.Supplier(b,walls,map),p.point,1,stats)
    @test hit.point == q.point && hit.carrier == 3
end

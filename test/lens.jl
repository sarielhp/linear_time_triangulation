include("../examples/lens.jl")

function lens_geometry()
    xs = circshift(lens_abscissas(20),3)
    vertices = [S.point((x,paper_height(x,20))) for x in xs]
    frame = Tuple(S.point(p) for p in ((-2,-110),(21,-110),(21,110),(-2,110)))
    S.Geometry(vcat(vertices,vertices[1:1]),frame,true)
end

function lens_contact(g,x)
    position = findfirst(v->v[1]==x,g.vertices)-1
    S.chain_contact(g,position)
end

function add_known_gap!(g,faces,walls,gap)
    d = S.direction(gap)
    i = only(findall(f->!isnothing(S.locate(g,f,gap.a,d)) &&
        !isnothing(S.locate(g,f,gap.b,-d)),faces))
    push!(walls,gap)
    a,b = S.split_face(g,faces[i],gap,length(walls))
    faces[i] = a
    push!(faces,b)
end

function specified_lens_supplier(g,b)
    faces,walls = [S.open_root(g,b.lo,b.hi,b.extreme)],S.Gap[]
    p4,p5,p6,p11 = [lens_contact(g,x) for x in (4,5,6,11)]
    lower6 = S.chain_at_x(g,findfirst(v->v[1]==5,g.vertices),S.Scalar(6))
    for gap in (S.Gap(p4,S.frame_exit(g,p4.point,1)),
                S.Gap(p5,S.frame_exit(g,p5.point,-1)),
                S.Gap(p6,lower6),
                S.Gap(p11,S.frame_exit(g,p11.point,1)))
        add_known_gap!(g,faces,walls,gap)
    end
    separator = findall(f->f.sides == 1 && any(e->e.kind == S.WALL && e.id in (2,3),f.entries),faces)
    @test length(separator) == 2
    ordinary = setdiff(collect(eachindex(faces)),separator)
    groups = [ordinary,[separator[1]],[separator[2]]]
    labels = [only(findall(group->i in group,groups)) for i in eachindex(faces)]
    S.Supplier(b,[walls[end]],S.probe_map(g,b,faces,groups,labels,separator))
end

@testset "Eleven marks and two-stage physical query" begin
    g = lens_geometry()
    run = S.build!(S.layout(g))
    root = S.polygon_root(g)
    p9 = lens_contact(g,9)
    # The edge crossing the column of 9 is the edge from 10 to 8.
    q9 = S.chain_at_x(g,findfirst(v->v[1]==10,g.vertices),S.Scalar(9))
    a,b = S.split_face(g,root,S.Gap(p9,q9),1)
    @test sort([a.marks,b.marks]) == [9,11]
    c = a.marks == 11 ? a : b
    @test c.sides == 1
    supplier = specified_lens_supplier(g,run.blocks[2])
    run.suppliers[2] = supplier
    logs = []
    S.physical_query(g,supplier,S.point((15,0)),1,run.stats;
        audit=(event,payload)->push!(logs,(event,payload)))
    (_,log) = only(logs)
    @test log.probe.point == (15,110)
    @test log.hit.point == (15,11797//200)
    @test g.vertices[log.hit.carrier][1] == 16
    empty!(logs)
    gap = S.find_cut(g,c,run.blocks[1],run.padded,run.suppliers,run.stats;
        audit=(event,payload)->push!(logs,(event,payload)))
    _,trial = only(filter(t->first(t)==:trial,logs))
    @test trial.gap.a.point[1] == 11
    @test trial.gap.b.point == (11,86989//1000)
    @test sort(collect(trial.counts)) == [2,9]
    @test trial.current.marks == 9
    _,finish = only(filter(t->first(t)==:finish,logs))
    @test finish.segments == 10
    @test sort(collect(finish.counts)) == [4,7]
    @test gap.a.point[1] == 13
end

include("fixtures/oracle.jl")

reference_point(p) = ExactOracle.xy(-p[2],p[1])
production_point(p) = S.point((p[2],-p[1]))

function reference_geometry(g)
    (;points=reference_point.(g.vertices),
      box=collect(reference_point.((g.frame[4],g.frame[1],g.frame[2],g.frame[3]))))
end

function reference_hit(r,b,p,d)
    production_point(ExactOracle.shoot(r,b.lo+1,b.hi+1,reference_point(p),-d))
end

function assert_carrier(g,hit,expected,lo,hi)
    @test hit.point == expected
    if hit.carrier > 0
        @test lo < hit.carrier <= hi
        a,b = g.vertices[hit.carrier],g.vertices[hit.carrier+1]
    else
        i = -hit.carrier
        a,b = g.frame[i],g.frame[mod1(i+1,4)]
    end
    @test ExactOracle.between(reference_point(hit.point),reference_point(a),reference_point(b))
end

function walk_signature(walk)
    i = argmin(walk)
    Tuple([walk[i:end];walk[1:i-1]])
end

function check_chain(input,frame;strategy=:online)
    out = S.decompose_chain(input;frame,strategy)
    g,b = out.run.geometry,out.run.blocks[1]
    r = reference_geometry(g)
    walls = Tuple{ExactOracle.XY,ExactOracle.XY}[]
    for (i,p) in pairs(g.vertices), d in (-1,1)
        hit = out.hits[i,S.hit_column(d)]
        expected = reference_hit(r,b,p,d)
        assert_carrier(g,hit,expected,0,b.hi)
        push!(walls,(reference_point(p),reference_point(expected)))
    end
    native = vcat(ExactOracle.chain_edges(r.points),ExactOracle.polygon_edges(r.box))
    expected = ExactOracle.embedding(vcat(native,walls)).cycles
    @test length(out.faces) == length(expected)
    @test Set(walk_signature([reference_point(out.points[e.from]) for e in face]) for face in out.faces) ==
        Set(walk_signature(cycle) for cycle in expected)
    for face in out.faces, (j,e) in pairs(face)
        @test e.to == face[mod1(j+1,length(face))].from
        p,q = reference_point(out.points[e.from]),reference_point(out.points[e.to])
        if e.carrier == 0
            @test minmax(p,q) in (minmax(w...) for w in walls[2e.source-1:2e.source])
        else
            if e.carrier > 0
                a,b = r.points[e.carrier],r.points[e.carrier+1]
            else
                k = -e.carrier
                a,b = reference_point(g.frame[k]),reference_point(g.frame[mod1(k+1,4)])
            end
            @test ExactOracle.between(p,a,b) && ExactOracle.between(q,a,b)
        end
    end
    out
end

@testset "Open chains, independent exact face walks and carriers" begin
    check_chain([(1,2),(3,-1)],(-1,-3,5,6))
    chain = [(0,0),(2,0),(1,3),(4,4)]
    check_chain(chain,(-1,-1,5,5))
    check_chain(reverse(chain),(-1,-1,5,5))
    lens = lens_geometry()
    check_chain(lens.vertices[1:17],(-2,-110,21,110))
    xs = circshift(lens_abscissas(64),3)
    chain64 = [(x,paper_height(x,64)) for x in xs]
    for strategy in (:online,:centroid)
        check_chain(chain64,(-2,-1200,70,1200);strategy)
    end
    @test_throws ArgumentError S.decompose_chain(chain;frame=(0,-1,5,5))
end

@testset "Block query differential at the 256-edge fixture" begin
    n = 256
    offset = (0,2,1,3)
    epsilon = 1//big(8n)^4
    pts = [S.point((4(i÷4)+offset[1+mod(i,4)]+i^2*epsilon,-i-1)) for i in 0:n]
    frame = S.rectangle(-1,-n-2,n+2,0)
    g = S.Geometry(pts,frame,false)
    run = S.build!(S.layout(g))
    b = run.blocks[1]
    fine,coarse = S.thresholds(b.width)
    tree = S.refine(run,b,S.open_root(g,b.lo,b.hi,b.extreme),fine,coarse)
    map = S.query_map(g,b,tree.leaves,length(tree.walls),run.stats)
    s = S.Supplier(b,tree.sample,map)
    @test 0 < length(tree.sample) < length(tree.walls)
    @test maximum(f.marks for f in tree.leaves) <= fine
    @test maximum(length,map.groups) <= S.partition_limit(length(tree.leaves))
    origins = Set(pts[1:7:end])
    for gap in tree.walls
        push!(origins,gap.a.point,gap.b.point,S.ExactGeometry.midpoint(gap.a.point,gap.b.point))
    end
    push!(origins,S.point((137,-1//3)),S.point((pts[b.extreme+1][1],-133)),
        S.point((n+1,-30)),S.point((-1,-17)))
    r = reference_geometry(g)
    for p in origins, d in (-1,1)
        hit = S.physical_query(g,s,p,d,run.stats)
        assert_carrier(g,hit,reference_hit(r,b,p,d),b.lo,b.hi)
    end
    @info "256-edge ray fixture" rays=2length(origins) cells=length(tree.leaves) sampled=length(tree.sample)
end

@testset "Ten inherited sides and genuinely sparse supplier" begin
    k = 10
    remaining = 2k+4
    requested = zeros(Int,k)
    for j in k:-1:1
        requested[j] = cld(remaining,3)
        remaining += requested[j]
    end
    pts = S.Point[]
    function add(x,y)
        t = length(pts)+1
        x += t^2//(1000remaining^3) + y^2//big(10)^40
        push!(pts,S.point((x,y+x//1000)))
    end
    add(-3,0)
    add(0,1//10)
    anchors = Int[]
    for (j,e) in pairs(requested)
        h = 4j
        add(0,h)
        add(2,h+1//10)
        push!(anchors,length(pts))
        for i in 1:e-1
            add(4,h+1//5+2i//e)
        end
        add(0,h+3)
    end
    add(0,4k+4)
    add(-3,4k+5)
    push!(pts,pts[1])
    g = S.Geometry(pts,S.rectangle(-100,-100,100,100),true)
    f = S.polygon_root(g)
    r = reference_geometry(g)
    run = S.build!(S.layout(g))
    b = run.blocks[1]
    for (i,anchor) in pairs(anchors)
        p = S.chain_contact(g,anchor-1)
        expected = reference_hit(r,b,p.point,1)
        carrier = only(j for j in 1:b.hi if ExactOracle.between(
            reference_point(expected),r.points[j],r.points[j+1]))
        gap = S.Gap(p,S.chain_at_x(g,carrier,p.point[1]))
        children = S.split_face(g,f,gap,i)
        @test 5maximum(c.marks for c in children) <= 4f.marks
        @test sum(c.sides-1 for c in children) == f.sides
        f = argmax(c->c.marks,children)
        @test f.sides == i
    end
    gap = S.find_cut(g,f,b,run.padded,run.suppliers,run.stats)
    parts = S.split_face(g,f,gap,11)
    @test f.sides == 10
    @test minimum(S.selected_counts(f,parts)) >= 2
    @test maximum(c.sides for c in parts) <= 9
    @test S.selected_counts(f,parts) != Tuple(c.marks for c in parts)
    batch_gap = S.find_cut(g,f,b,run.padded,run.suppliers,S.Statistics(strategy=:batch))
    @test minimum(S.selected_counts(f,S.split_face(g,f,batch_gap,11))) >= 2
    centroid_gap = S.find_cut(g,f,b,run.padded,run.suppliers,S.Statistics(strategy=:centroid))
    @test minimum(S.selected_counts(f,S.split_face(g,f,centroid_gap,11))) >= 2
    segments = S.expand(g,f)
    rules_differ = false
    for (p,d) in S.inward_rays(segments)
        candidate = S.Gap(p,S.direct_hit(g,segments,p.point,d))
        kids = S.split_face(g,f,candidate,11)
        counts = S.score_gap(g,f,candidate,run.stats)
        @test counts == (kids[1].sides-1,kids[2].sides-1)
        rules_differ |= (minimum(counts) >= 2) != (5minimum(c.marks for c in kids) >= f.marks)
    end
    @test rules_differ
    radial = production_point.(ExactOracle.radial(287,7))
    out = S.triangulate(radial)
    @test out.stats.sparse_suggestions > 0
    @test out.stats.sparse_trials > 0
    @test Validation.check(radial,out.triangles,out.diagonals)
end

@testset "Clockwise polygon block queries keep original edge carriers" begin
    lens = lens_geometry()
    original = reverse(lens.vertices[1:end-1])
    result = S.triangulate(original)
    run = result.run
    @test run.reversed
    r = reference_geometry(run.geometry)
    checked_edges = 0
    for id in (2,3), x in (1,5,10,15), d in (-1,1)
        p = S.point((x,0))
        hit = S.query(run,id,p,d)
        @test hit.point == reference_hit(r,run.blocks[id],p,d)
        hit.carrier > 0 || continue
        a,b = original[hit.carrier],original[mod1(hit.carrier+1,length(original))]
        @test hit.carrier-1 <= hit.parameter <= hit.carrier
        @test hit.point == S.ExactGeometry.affine_interpolate(a,b,hit.parameter-(hit.carrier-1))
        checked_edges += 1
    end
    @test checked_edges > 0
end

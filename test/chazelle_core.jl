
using .ChazelleTriangulations
using .ChazelleTriangulations: CentroidNode, Submap, Statistics, Oracle,
    Hierarchy, canonical_gamma, arc_weight, region_weight, rebuild_wall_adj,
    coalesce_entries, merge_two_faces, coarsen_submap!, build_centroid_tree,
    direct_submap, layout_hierarchy, build_oracle, shoot_subchain, ArcCut,
    arc_cut, shoot_arc, local_shoot_face

using Test

const S = ChazelleTriangulations.S

# ---------------------------------------------------------------------------
# Synthetic general-position geometry (distinct vertex abscissas, no
# vertical edges).  Coordinates are exact rationals.
# ---------------------------------------------------------------------------

pt(x, y) = (S.Scalar(x), S.Scalar(y))

function make_geometry(points; closed::Bool=false)
    verts = S.Point[pt(p[1], p[2]) for p in points]
    xs = [v[1] for v in verts]
    ys = [v[2] for v in verts]
    frame = (pt(minimum(xs) - 1, minimum(ys) - 1),
             pt(maximum(xs) + 1, minimum(ys) - 1),
             pt(maximum(xs) + 1, maximum(ys) + 1),
             pt(minimum(xs) - 1, maximum(ys) + 1))
    return S.Geometry(verts, frame, closed)
end

"""x-monotone comb/zigzag chain with `n` edges."""
function comb_geometry(n::Int)
    pts = Tuple{Int,Int}[]
    for i in 0:n
        y = iseven(i) ? ((i ÷ 2) % 3) : (9 + ((i ÷ 2) % 2))
        push!(pts, (i, y))
    end
    return make_geometry(pts)
end

"""Square-spiral open chain with `n` edges and perturbed abscissas."""
function spiral_geometry(n::Int)
    raw = [(0, 0)]
    x, y = 0, 0
    dirs = [(1, 0), (0, 1), (-1, 0), (0, -1)]
    seg = 0
    while length(raw) <= n
        dx, dy = dirs[mod1(seg + 1, 4)]
        len = seg ÷ 2 + 1
        for _ in 1:len
            length(raw) > n && break
            x += dx
            y += dy
            push!(raw, (x, y))
        end
        seg += 1
    end
    pts = [(Rational{Int}(px) + Rational{Int}(i, 10_000), py)
           for (i, (px, py)) in pairs(raw)]
    return make_geometry(pts)
end

"""Star-shaped closed polygon with `m` vertices/edges."""
function star_geometry(m::Int)
    ts = [Rational{Int}(6j, m - 1) - 3 for j in 0:(m - 1)]
    circle = [((1 - t^2) / (1 + t^2), (2t) / (1 + t^2)) for t in ts]
    order = sortperm(1:m; by=i -> atan(Float64(circle[i][2]), Float64(circle[i][1])))
    pts = Tuple{Rational{Int},Rational{Int}}[]
    for (rank, idx) in pairs(order)
        scale = iseven(rank - 1) ? 10 : 5
        cx, cy = circle[idx]
        push!(pts, (20 + scale * cx + Rational{Int}(rank, 100_000),
                    20 + scale * cy))
    end
    push!(pts, pts[1])
    return make_geometry(pts; closed=true)
end

function argmax_x(g, lo::Int, hi::Int)
    best = lo
    for t in (lo + 1):hi
        if S.vertex(g, t)[1] > S.vertex(g, best)[1]
            best = t
        end
    end
    return best
end

# ---------------------------------------------------------------------------
# Submap validation helpers
# ---------------------------------------------------------------------------

function wall_entry(cell, wall_id::Int, forward::Bool)
    for e in cell.entries
        e.kind == S.WALL && e.id == wall_id || continue
        return forward ? e : e
    end
    return nothing
end

function check_submap(sub, g=nothing)
    @test sub.lo <= sub.extreme <= sub.hi
    @test length(sub.wall_adj) == length(sub.walls)
    @test sub.wall_adj == rebuild_wall_adj(sub.cells, sub.walls)

    for f in sub.cells
        @test f.sides <= 4
        @test f.sides == count(e -> e.kind == S.WALL, f.entries)
        if sub.gamma == 1
            # γ = 1 is the full visibility map (no coarsening step in the
            # contract for γ = 1): every face must have no inward ray.
            # (A raw face can still carry a bank fragment whose
            # ceil-endpoint edge_mass is 2, so region_weight <= γ is
            # asserted only for the coarsened cases γ >= 2 below.)
            if g !== nothing
                @test isempty(S.inward_rays(S.expand(g, f)))
            end
        else
            @test region_weight(f) <= sub.gamma
        end
        entries = f.entries
        @test all(i -> entries[i].b.point == entries[mod1(i + 1, length(entries))].a.point,
                  1:length(entries))
    end

    for (k, (c1, c2)) in pairs(sub.wall_adj)
        @test c1 != c2
        wall = sub.walls[k]
        fwd = wall_entry(sub.cells[c1], k, true)
        rev = wall_entry(sub.cells[c2], k, false)
        @test fwd !== nothing && rev !== nothing
        if fwd !== nothing && rev !== nothing
            @test fwd.a.point == wall.a.point && fwd.b.point == wall.b.point
            @test rev.a.point == wall.b.point && rev.b.point == wall.a.point
        end
    end

    # γ-granularity (coarsened cases γ >= 2): no wall with min-degree
    # < 3 may be contractible within the granularity any more.
    if sub.gamma > 1
        for (k, (c1, c2)) in pairs(sub.wall_adj)
            min(sub.cells[c1].sides, sub.cells[c2].sides) < 3 || continue
            merged = merge_two_faces(sub.cells[c1], sub.cells[c2], k)
            @test region_weight(merged) > sub.gamma
        end
    end

    check_centroid_tree(sub)
end

function component_cells(sub, within::Set{Int}, banned_wall::Int, start::Int)
    adj = Dict{Int,Vector{Int}}(u => Int[] for u in within)
    for (wid, (c1, c2)) in pairs(sub.wall_adj)
        wid == banned_wall && continue
        if c1 in within && c2 in within
            push!(adj[c1], c2)
            push!(adj[c2], c1)
        end
    end
    seen = Set{Int}([start])
    stack = [start]
    while !isempty(stack)
        u = pop!(stack)
        for v in adj[u]
            if !(v in seen)
                push!(seen, v)
                push!(stack, v)
            end
        end
    end
    return seen
end

function check_centroid(node, sub, expected::Set{Int}, leaves, walls)
    if node.is_leaf
        @test node.wall_id == 0
        @test node.cell_id > 0
        @test length(expected) == 1
        @test node.cell_id in expected
        push!(leaves, node.cell_id)
        return Set{Int}([node.cell_id])
    end
    @test node.cell_id == 0
    @test node.wall_id > 0
    @test !isnothing(node.left) && !isnothing(node.right)
    push!(walls, node.wall_id)
    fwd_root, rev_root = sub.wall_adj[node.wall_id]
    fwd = component_cells(sub, expected, node.wall_id, fwd_root)
    rev = setdiff(expected, fwd)
    @test rev_root in rev
    left_set = check_centroid(node.left, sub, fwd, leaves, walls)
    right_set = check_centroid(node.right, sub, rev, leaves, walls)
    @test left_set == fwd
    @test right_set == rev
    k = length(expected)
    # Each side has at most ceil(3k/4) cells (with maximum degree <= 4 the
    # heaviest centroid branch has >= ceil((k-1)/4) cells; the floor form
    # is unattainable already for a 5-cell star dual, whose splits are 1/4).
    @test max(length(left_set), length(right_set)) <= ceil(Int, 3k / 4)
    return union(left_set, right_set)
end

function check_centroid_tree(sub)
    @test sub.tree !== nothing
    sub.tree === nothing && return
    leaves = Int[]
    walls = Int[]
    seen = check_centroid(sub.tree, sub, Set(1:length(sub.cells)), leaves, walls)
    @test seen == Set(1:length(sub.cells))
    @test sort(leaves) == collect(1:length(sub.cells))
    @test sort(walls) == collect(1:length(sub.walls))
end

# ---------------------------------------------------------------------------
# Exact brute-force shooting helpers
# ---------------------------------------------------------------------------

function same_hit(a, b)
    (a === nothing || b === nothing) && return a === b
    a.point == b.point || return false
    a.parameter == b.parameter || return false
    a.carrier == b.carrier && return true
    # At an interior vertex the carrier edge is a matter of convention:
    # either incident original edge may legitimately be reported.
    if S.on_chain(a) && S.on_chain(b) && isinteger(a.parameter) && isinteger(b.parameter)
        kk = Int(a.parameter)
        return (a.carrier == kk || a.carrier == kk + 1) &&
               (b.carrier == kk || b.carrier == kk + 1)
    end
    return false
end

function brute_block(g, b, p, d)
    best = S.frame_exit(g, p, d)
    for i in (b.lo + 1):b.hi
        best = S.take_nearer(best, S.original_edge_hit(g, i, p, d), d)
    end
    ev = S.vertex(g, b.extreme)
    if p[1] == ev[1] && d * (ev[2] - p[2]) > 0
        hit = S.chain_contact(g, b.extreme, clamp(b.extreme + 1, b.lo + 1, b.hi))
        best = S.take_nearer(best, hit, d)
    end
    return best
end

function edge_midpoint(g, i::Int)
    a = S.vertex(g, i - 1)
    b = S.vertex(g, i)
    return pt((a[1] + b[1]) / 2, (a[2] + b[2]) / 2)
end

function ray_origins(g, lo::Int, hi::Int)
    origins = S.Point[]
    for t in lo:hi
        push!(origins, S.vertex(g, t))
    end
    for i in (lo + 1):hi
        push!(origins, edge_midpoint(g, i))
    end
    ymin = minimum(v[2] for v in g.vertices)
    ymax = maximum(v[2] for v in g.vertices)
    for t in lo:hi
        x = S.vertex(g, t)[1]
        push!(origins, pt(x, ymin - 1 // 2), pt(x, ymax + 1 // 2))
        if t > lo
            xm = x + (S.vertex(g, t - 1)[1] - x) / 3
            push!(origins, pt(xm, ymin - 1), pt(xm, ymax + 1),
                  pt(xm, (ymin + ymax) / 2))
        end
    end
    return origins
end

function brute_arc(g, e, p, d)
    lo, hi = minmax(e.a.parameter, e.b.parameter)
    best = nothing
    for i in (floor(Int, lo) + 1):ceil(Int, hi)
        a = max(lo, S.Scalar(i - 1))
        b = min(hi, S.Scalar(i))
        a < b || continue
        seg = S.Portion(S.chain_contact(g, a, i), S.chain_contact(g, b, i), i)
        best = S.take_nearer(best, S.portion_hit(g, seg, p, d; inclusive=false), d)
    end
    return best
end

function brute_face(g, f, p, d)
    portions = S.Portion[]
    for e in f.entries
        if e.kind == S.WALL
            continue
        elseif e.kind == S.FRAME
            push!(portions, S.Portion(e.a, e.b, -e.id))
        else
            lo, hi = minmax(e.a.parameter, e.b.parameter)
            for i in S.edge_span(e)
                a = max(lo, S.Scalar(i - 1))
                b = min(hi, S.Scalar(i))
                a < b || continue
                push!(portions,
                      S.Portion(S.chain_contact(g, a, i), S.chain_contact(g, b, i), i))
            end
        end
    end
    return S.direct_hit(g, portions, p, d; inclusive=false)
end

function face_origins(g, f)
    origins = S.Point[]
    ymin = minimum(v[2] for v in g.vertices)
    ymax = maximum(v[2] for v in g.vertices)
    for e in f.entries
        push!(origins, e.a.point, e.b.point,
              pt(e.a.point[1], ymin - 1 // 2), pt(e.a.point[1], ymax + 1 // 2))
        if e.kind == S.BANK
            for i in S.edge_span(e)
                push!(origins, edge_midpoint(g, i))
            end
        elseif e.kind == S.FRAME && e.a.point[1] != e.b.point[1]
            push!(origins,
                  pt((e.a.point[1] + e.b.point[1]) / 2,
                     (e.a.point[2] + e.b.point[2]) / 2))
        end
    end
    return origins
end

function populate_oracles!(h, g, gamma::Int)
    for bid in 1:length(h.blocks)
        blk = h.blocks[bid]
        blk === nothing && continue
        blk.hi <= S.edge_count(g) || continue
        sub = direct_submap(g, blk.lo, blk.hi, gamma, Statistics())
        h.submaps[bid] = sub
        h.oracles[bid] = build_oracle(g, blk, sub, h.stats)
    end
    return h
end

function check_arc_cut(h, e; max_width::Int)
    cut = arc_cut(h, e; max_width=max_width)
    g = h.geometry
    lo, hi = minmax(e.a.parameter, e.b.parameter)
    intervals = Tuple{S.Scalar,S.Scalar}[]
    for seg in cut.partial_edges
        a, b = minmax(seg.a.parameter, seg.b.parameter)
        @test 1 <= seg.carrier <= S.edge_count(g)
        @test S.Scalar(seg.carrier - 1) <= a <= b <= S.Scalar(seg.carrier)
        push!(intervals, (a, b))
    end
    for bid in cut.block_ids
        blk = h.blocks[bid]
        @test blk !== nothing
        blk === nothing && continue
        @test blk.hi - blk.lo <= max_width
        @test blk.lo % (blk.hi - blk.lo) == 0
        push!(intervals, (S.Scalar(blk.lo), S.Scalar(blk.hi)))
    end
    sort!(intervals)
    if lo == hi
        @test isempty(intervals)
    else
        @test !isempty(intervals)
        if !isempty(intervals)
            @test intervals[1][1] == lo
            @test intervals[end][2] == hi
            for j in 1:(length(intervals) - 1)
                @test intervals[j][2] == intervals[j + 1][1]
            end
        end
    end
    return cut
end

# ---------------------------------------------------------------------------
# Tests
# ---------------------------------------------------------------------------

@testset "canonical_gamma and weights" begin
    @test canonical_gamma(0) == 1
    @test canonical_gamma(-3) == 1
    @test canonical_gamma(1) == 2
    @test canonical_gamma(2) == 2
    @test canonical_gamma(5) == 2
    @test canonical_gamma(6) == 4
    @test canonical_gamma(10) == 4
    @test canonical_gamma(11) == 8
    @test canonical_gamma(6, 1//3) == 4

    g = comb_geometry(8)
    e = S.bank(g, 0, 5)
    @test arc_weight(e) == S.edge_mass(e) == 5
    f = S.Face(S.Entry[e, S.reverse_entry(e)])
    @test region_weight(f) == 5
    @test region_weight(S.Face(S.Entry[])) == 0
end

@testset "direct_submap: conformality, granularity, centroid tree" begin
    cases = Tuple{Any,Int,Int}[]
    for n in (2, 4, 8, 16, 32)
        push!(cases, (comb_geometry(n), 0, n))
    end
    for n in (8, 16, 32)
        push!(cases, (spiral_geometry(n), 0, n))
    end
    let g16 = star_geometry(16), g32 = star_geometry(32)
        push!(cases, (g16, 2, 10))    # 8-edge subchain of the star
        push!(cases, (g32, 3, 19))    # 16-edge subchain of the star
    end

    for (g, lo, hi) in cases
        for gamma in (1, 2, 4, 8)
            stats = Statistics()
            sub = direct_submap(g, lo, hi, gamma, stats)
            @test stats.direct_submaps == 1
            @test sub.lo == lo && sub.hi == hi
            @test sub.extreme == argmax_x(g, lo, hi)
            @test sub.gamma == gamma
            check_submap(sub, g)
        end
    end
end

@testset "coalesce_entries and merge_two_faces" begin
    g = comb_geometry(16)
    e1 = S.bank(g, 0, 2)
    e2 = S.bank(g, 2, 5)
    e3 = S.bank(g, 5, 8)
    # Consecutive same-direction bank fragments, including the wrap pair.
    merged = coalesce_entries(S.Entry[e2, e3, e1])
    @test length(merged) == 1
    @test merged[1].a.parameter == 0 && merged[1].b.parameter == 8
    @test min(merged[1].a.parameter, merged[1].b.parameter) == 0
    @test max(merged[1].a.parameter, merged[1].b.parameter) == 8
    # Opposite-direction banks and corners must not merge.
    r = coalesce_entries(S.Entry[S.bank(g, 0, 3), S.bank(g, 6, 3)])
    @test length(r) == 2

    # Merging two faces that share a wall preserves cyclic continuity.
    sub = direct_submap(g, 0, 16, 1)
    @test !isempty(sub.walls)
    let k = 1
        (c1, c2) = sub.wall_adj[k]
        merged_face = merge_two_faces(sub.cells[c1], sub.cells[c2], k)
        @test merged_face.sides ==
              sub.cells[c1].sides + sub.cells[c2].sides - 2
        entries = merged_face.entries
        @test all(i -> entries[i].b.point ==
                       entries[mod1(i + 1, length(entries))].a.point,
                  1:length(entries))
    end

    # coarsen_submap! in place, then a further pass is a no-op in cells.
    stats = Statistics()
    sub2 = direct_submap(g, 0, 16, 1, stats)
    n_raw = length(sub2.cells)
    coarsen_submap!(sub2, 4, stats)
    @test length(sub2.cells) <= n_raw
    @test sub2.gamma == 4 && sub2.tree === nothing
    sub2.tree = build_centroid_tree(sub2)
    check_submap(sub2)
end

@testset "layout_hierarchy" begin
    g = comb_geometry(5)
    h = layout_hierarchy(g)
    @test h.padded == 8
    @test h.beta == 1 // 5 && h.base_size == 8
    @test h.blocks[h.padded + 0].lo == 0 && h.blocks[h.padded + 0].hi == 1
    @test h.blocks[h.padded + 4].lo == 4 && h.blocks[h.padded + 4].hi == 5
    @test h.blocks[1].lo == 0 && h.blocks[1].hi == 5
    @test h.blocks[2].lo == 0 && h.blocks[2].hi == 4
    @test h.blocks[3].lo == 4 && h.blocks[3].hi == 5

    g8 = comb_geometry(8)
    h8 = layout_hierarchy(g8; base_size=4)
    @test h8.base_size == 4
    @test all(b -> b !== nothing, h8.blocks)
    for b in h8.blocks
        @test b.hi - b.lo == b.width
        @test b.extreme == argmax_x(g8, b.lo, b.hi)
    end
end

@testset "build_oracle and shoot_subchain exactness" begin
    for n in (16, 32, 64)
        g = comb_geometry(n)
        h = layout_hierarchy(g)
        blk = h.blocks[1]
        @test blk.lo == 0 && blk.hi == n
        origins = ray_origins(g, 0, n)
        for gamma in (1, 2, 4)
            sub = direct_submap(g, 0, n, gamma, Statistics())
            check_submap(sub, g)
            oracle = build_oracle(g, blk, sub, h.stats)
            h.oracles[1] = oracle
            before_o = h.stats.oracle_queries
            before_d = h.stats.direct_queries
            count = 0
            for p in origins, d in (-1, 1)
                expected = brute_block(g, blk, p, d)
                hit = shoot_subchain(h, 1, p, d)
                @test same_hit(hit, expected)
                count += 1
            end
            @test count >= 200
            delta_o = h.stats.oracle_queries - before_o
            delta_d = h.stats.direct_queries - before_d
            @test delta_o + delta_d == count
            if oracle.map !== nothing
                @test delta_o == count
            else
                @test delta_d == count
            end
        end
    end

    # A mid-level dyadic block inside a 64-edge chain.
    g = comb_geometry(64)
    h = layout_hierarchy(g)
    bid = (h.padded ÷ 16) + (16 ÷ 16)
    blk = h.blocks[bid]
    @test blk.lo == 16 && blk.hi == 32 && blk.width == 16
    sub = direct_submap(g, 16, 32, 2, Statistics())
    h.oracles[bid] = build_oracle(g, blk, sub, h.stats)
    count = 0
    for p in ray_origins(g, 16, 32), d in (-1, 1)
        @test same_hit(shoot_subchain(h, bid, p, d), brute_block(g, blk, p, d))
        count += 1
    end
    @test count >= 200

    # Rays starting outside the frame resolve to the frame exit (and to
    # no hit on an arc) rather than failing inside the oracle probe.
    above = pt(S.vertex(g, 32)[1], maximum(v[2] for v in g.vertices) + 2)
    @test same_hit(shoot_subchain(h, bid, above, 1), S.frame_exit(g, above, 1))
    @test same_hit(shoot_subchain(h, bid, above, -1), brute_block(g, blk, above, -1))
    @test shoot_arc(h, S.bank(g, 0, 32), above, 1) === nothing
end

@testset "arc_cut coverage" begin
    g = comb_geometry(32)
    h = layout_hierarchy(g)
    populate_oracles!(h, g, 2)

    crafted = S.Entry[
        S.Entry(S.BANK, 1, S.chain_contact(g, S.Scalar(1 // 3), 1),
                S.chain_contact(g, S.Scalar(35 // 3), 12)),
        S.Entry(S.BANK, -1, S.chain_contact(g, S.Scalar(35 // 3), 12),
                S.chain_contact(g, S.Scalar(1 // 3), 1)),
        S.Entry(S.BANK, 1, S.chain_contact(g, S.Scalar(2 // 3), 2),
                S.chain_contact(g, S.Scalar(5 // 3), 2)),
        S.Entry(S.BANK, 1, S.chain_contact(g, S.Scalar(3 // 2), 2),
                S.chain_contact(g, S.Scalar(3 // 2), 2)),
        S.bank(g, 0, 32),
        S.bank(g, 32, 0),
    ]
    for e in crafted, mw in (1, 2, 3, 5, 8, 32)
        check_arc_cut(h, e; max_width=mw)
    end

    sub = direct_submap(g, 0, 32, 2, Statistics())
    seen = Set{Any}()
    entries = S.Entry[]
    for f in sub.cells, e in f.entries
        e.kind == S.BANK || continue
        key = (e.id, e.a.parameter, e.b.parameter, e.a.carrier, e.b.carrier)
        if !(key in seen)
            push!(seen, key)
            push!(entries, e)
        end
    end
    @test !isempty(entries)
    for e in entries, mw in (1, 2, 5, 8, 32)
        check_arc_cut(h, e; max_width=mw)
    end
end

@testset "shoot_arc and local_shoot_face exactness" begin
    g = comb_geometry(32)
    h = layout_hierarchy(g)
    populate_oracles!(h, g, 2)

    sub = direct_submap(g, 0, 32, 2, Statistics())
    seen = Set{Any}()
    entries = S.Entry[]
    for f in sub.cells, e in f.entries
        e.kind == S.BANK || continue
        key = (e.id, e.a.parameter, e.b.parameter, e.a.carrier, e.b.carrier)
        if !(key in seen)
            push!(seen, key)
            push!(entries, e)
        end
    end
    sample = entries[1:max(1, length(entries) ÷ 4)]
    origins = ray_origins(g, 0, 32)
    origins = origins[1:2:end]
    count = 0
    for e in sample, p in origins, d in (-1, 1)
        @test same_hit(shoot_arc(h, e, p, d), brute_arc(g, e, p, d))
        count += 1
    end
    @test count >= 200

    # Force several dyadic blocks per arc.
    count = 0
    long_e = S.bank(g, 1, 30)
    for p in origins[1:3:end], d in (-1, 1)
        @test same_hit(shoot_arc(h, long_e, p, d; max_width=4),
                       brute_arc(g, long_e, p, d))
        count += 1
    end
    @test count >= 50

    # Local face shooting on comb and spiral submaps.
    for gg in (comb_geometry(32), spiral_geometry(32))
        hh = layout_hierarchy(gg)
        populate_oracles!(hh, gg, 2)
        for gamma in (2, 8)
            fsub = direct_submap(gg, 0, 32, gamma, Statistics())
            before = hh.stats.local_shoots
            count = 0
            for f in fsub.cells, p in face_origins(gg, f), d in (-1, 1)
                @test same_hit(local_shoot_face(hh, f, p, d; max_width=8),
                               brute_face(gg, f, p, d))
                count += 1
            end
            @test count >= 100
            @test hh.stats.local_shoots - before == count
        end
    end
end

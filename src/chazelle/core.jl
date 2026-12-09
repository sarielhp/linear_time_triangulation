# ---------------------------------------------------------------------------
# Core records (Slice 1 of Chazelle 1991)
#
# A `Submap` is a normal-form visibility submap of one contiguous
# vertex-to-vertex subchain `[lo, hi]` inside `S.open_root(g, lo, hi,
# extreme)`.  Its cells are `S.Face`s, its internal chords are `S.Gap`s
# called walls, and `wall_adj[k] == (forward_cell, reverse_cell)` records
# which cell owns the forward wall dart `walls[k].a -> walls[k].b` and
# which owns the reverse dart.  Conformality means every cell has
# `sides <= 4` (at most four wall entries).  The weight of a bank entry is
# its `S.edge_mass`; the weight of a region is the maximum such mass over
# its entries.
# ---------------------------------------------------------------------------

struct CentroidNode
    is_leaf::Bool
    cell_id::Int                      # >0 if leaf, 0 if internal
    wall_id::Int                      # >0 if internal, 0 if leaf
    left::Union{Nothing,CentroidNode}  # wall_adj[wall_id][1] side (forward wall dart)
    right::Union{Nothing,CentroidNode} # wall_adj[wall_id][2] side (reverse wall dart)
end

mutable struct Submap
    lo::Int
    hi::Int
    extreme::Int
    gamma::Int
    cells::Vector{S.Face}
    walls::Vector{S.Gap}
    wall_adj::Vector{Tuple{Int,Int}}   # (forward_cell, reverse_cell) for each wall id
    tree::Union{Nothing,CentroidNode}
end

Base.@kwdef mutable struct Statistics
    direct_submaps::Int = 0
    coarsen_contractions::Int = 0
    oracle_builds::Int = 0
    oracle_queries::Int = 0
    direct_queries::Int = 0
    arc_cuts::Int = 0
    local_shoots::Int = 0
    merges::Int = 0
    fusion_steps::Int = 0
    conformality_splits::Int = 0
    shielding_steps::Int = 0
    down_refinements::Int = 0
    qstats::S.Statistics = S.Statistics()
end

struct Oracle
    block::S.Block
    map::Union{Nothing,S.QueryMap}
end

mutable struct Hierarchy
    geometry::S.Geometry
    beta::Rational{Int}
    base_size::Int
    padded::Int
    blocks::Vector{Union{Nothing,S.Block}}
    submaps::Vector{Union{Nothing,Submap}}
    oracles::Vector{Union{Nothing,Oracle}}
    stats::Statistics
end

# ---------------------------------------------------------------------------
# Weights and canonical granularity
# ---------------------------------------------------------------------------

"""
    canonical_gamma(λ, β=1//5) -> Int

Canonical granularity `2^ceil(βλ)` for a chain of `2^λ` edges, with
`canonical_gamma(λ) == 1` for `λ <= 0`.
"""
canonical_gamma(λ::Int, β::Rational{Int}=1//5)::Int =
    λ <= 0 ? 1 : (1 << ceil(Int, β * λ))

"""Weight of one entry: its bank mass, or zero for frame/wall entries."""
arc_weight(e::S.Entry)::Int = e.kind == S.BANK ? S.edge_mass(e) : 0

"""Weight of a region: the largest bank-arc mass among its entries."""
region_weight(f::S.Face)::Int = maximum(arc_weight, f.entries; init=0)

# ---------------------------------------------------------------------------
# Wall adjacency
# ---------------------------------------------------------------------------

"""
    rebuild_wall_adj(cells, walls) -> Vector{Tuple{Int,Int}}

Rebuild `(forward_cell, reverse_cell)` for every wall.  The forward cell
is the unique cell whose wall entry runs from `walls[id].a.point` to
`walls[id].b.point`; the reverse cell carries the opposite dart.  Every
wall must occur in exactly two distinct cells.
"""
function rebuild_wall_adj(cells::Vector{S.Face}, walls::Vector{S.Gap})::Vector{Tuple{Int,Int}}
    forward = zeros(Int, length(walls))
    reverse = zeros(Int, length(walls))
    for (i, cell) in pairs(cells), e in cell.entries
        e.kind == S.WALL || continue
        id = e.id
        (1 <= id <= length(walls)) ||
            error("wall_adj: entry references wall $id outside 1:$(length(walls))")
        gap = walls[id]
        if e.a.point == gap.a.point && e.b.point == gap.b.point
            forward[id] == 0 || error("wall_adj: wall $id has two forward darts")
            forward[id] = i
        elseif e.a.point == gap.b.point && e.b.point == gap.a.point
            reverse[id] == 0 || error("wall_adj: wall $id has two reverse darts")
            reverse[id] = i
        else
            error("wall_adj: wall $id entry endpoints do not match the gap")
        end
    end
    result = Tuple{Int,Int}[]
    for id in 1:length(walls)
        (forward[id] != 0 && reverse[id] != 0) ||
            error("wall_adj: wall $id does not appear in exactly two cells")
        forward[id] != reverse[id] ||
            error("wall_adj: wall $id appears twice in cell $(forward[id])")
        push!(result, (forward[id], reverse[id]))
    end
    return result
end

# ---------------------------------------------------------------------------
# Entry coalescing and face merging
# ---------------------------------------------------------------------------

_can_coalesce(e1::S.Entry, e2::S.Entry)::Bool =
    if e1.kind == S.BANK && e2.kind == S.BANK
        e1.id == e2.id && e1.b.parameter == e2.a.parameter
    elseif e1.kind == S.FRAME && e2.kind == S.FRAME
        e1.id == e2.id && e1.b.point == e2.a.point
    else
        false
    end

_coalesce_pair(e1::S.Entry, e2::S.Entry)::S.Entry =
    S.Entry(e1.kind, e1.id, e1.a, e2.b)

_is_degenerate(e::S.Entry)::Bool = e.a.point == e.b.point &&
    (e.kind != S.BANK || e.a.parameter == e.b.parameter)

"""
    coalesce_entries(entries) -> Vector{S.Entry}

Given the cyclic entries of a face, repeatedly merge adjacent entries
(including the wrap-around pair last-to-first) that continue the same
bank arc (`BANK`, same id, meeting parameter) or the same frame side
(`FRAME`, same id, meeting point).  Entries meeting at a genuine corner,
and wall entries, are never merged.
"""
function coalesce_entries(entries::Vector{S.Entry})::Vector{S.Entry}
    result = copy(entries)
    while length(result) > 1
        changed = false
        out = S.Entry[]
        i = 1
        while i <= length(result)
            if i < length(result) && _can_coalesce(result[i], result[i + 1])
                merged = _coalesce_pair(result[i], result[i + 1])
                if !_is_degenerate(merged)
                    push!(out, merged)
                    i += 2
                    changed = true
                    continue
                end
            end
            push!(out, result[i])
            i += 1
        end
        result = out
        if length(result) > 1 && _can_coalesce(result[end], result[1])
            merged = _coalesce_pair(result[end], result[1])
            if !_is_degenerate(merged)
                result = vcat(S.Entry[merged],
                              length(result) > 2 ? result[2:end-1] : S.Entry[])
                changed = true
            end
        end
        changed || break
    end
    return result
end

function _unique_wall_slot(f::S.Face, wall_id::Int, who::AbstractString)::Int
    found = 0
    for (i, e) in pairs(f.entries)
        if e.kind == S.WALL && e.id == wall_id
            found == 0 || error("merge_two_faces: wall $wall_id occurs twice in $who")
            found = i
        end
    end
    found == 0 && error("merge_two_faces: wall $wall_id does not occur in $who")
    return found
end

_segment_after(entries::Vector{S.Entry}, slot::Int)::Vector{S.Entry} = begin
    n = length(entries)
    n <= 1 && return S.Entry[]
    [entries[mod1(slot + t, n)] for t in 1:(n - 1)]
end

"""
    merge_two_faces(f1, f2, wall_id) -> S.Face

Remove the shared wall dart from `f1` and `f2` and splice the two
remaining boundary arcs into one cyclic face (in CCW interior order),
coalescing any bank/frame entries that become contiguous.
"""
function merge_two_faces(f1::S.Face, f2::S.Face, wall_id::Int)::S.Face
    i1 = _unique_wall_slot(f1, wall_id, "the first face")
    i2 = _unique_wall_slot(f2, wall_id, "the second face")
    spliced = vcat(_segment_after(f1.entries, i1), _segment_after(f2.entries, i2))
    return S.Face(coalesce_entries(spliced))
end

# ---------------------------------------------------------------------------
# Coarsening to a prescribed granularity (Chazelle §3.3)
# ---------------------------------------------------------------------------

"""
    coarsen_submap!(sub, γ, stats=nothing) -> Submap

Contract walls (in passes over the walls, until no further contraction
is possible) whenever the two incident cells `c1, c2` satisfy
`min(cells[c1].sides, cells[c2].sides) < 3` and the merged face has
`region_weight <= γ`.  Such a contraction preserves conformality
(`deg1 + deg2 - 2 <= max(deg1, deg2) <= 4`).  The region weight of a
candidate merge never decreases when either side is later enlarged by
other contractions, so a wall rejected for weight stays rejected; the
extra passes only catch walls whose degree condition becomes true after
a neighbouring contraction reduces a degree to 2.  Afterwards active
cells and walls are compacted, wall ids renumbered `1..nwalls`, and
`wall_adj` rebuilt.  Sets `sub.γ = γ` and clears `sub.tree`.
"""
function _uf_find!(parent::Vector{Int}, x::Int)::Int
    r = x
    while parent[r] != r
        r = parent[r]
    end
    while parent[x] != r
        nxt = parent[x]
        parent[x] = r
        x = nxt
    end
    return r
end

function coarsen_submap!(sub::Submap, gamma::Int,
                         stats::Union{Nothing,Statistics}=nothing)::Submap
    ncells = length(sub.cells)
    nwalls = length(sub.walls)
    cells = copy(sub.cells)
    walls = copy(sub.walls)
    adj = copy(sub.wall_adj)
    parent = collect(1:ncells)
    active_cells = trues(ncells)
    active_walls = trues(nwalls)

    # Queue-driven linear-time coarsening (Chazelle §3.3): each contraction
    # decreases the cell count by 1 and re-enqueues only the <= 4 remaining
    # walls of the merged face, giving O(nwalls) total work.
    in_queue = trues(nwalls)
    queue = collect(1:nwalls)
    head = 1
    while head <= length(queue)
        k = queue[head]
        head += 1
        in_queue[k] = false
        active_walls[k] || continue
        c1 = _uf_find!(parent, adj[k][1])
        c2 = _uf_find!(parent, adj[k][2])
        (c1 == c2 || !active_cells[c1] || !active_cells[c2]) && continue
        min(cells[c1].sides, cells[c2].sides) >= 3 && continue
        merged = merge_two_faces(cells[c1], cells[c2], k)
        region_weight(merged) <= gamma || continue
        cells[c1] = merged
        active_cells[c2] = false
        active_walls[k] = false
        parent[c2] = c1
        if stats !== nothing
            stats.coarsen_contractions += 1
        end
        for e in merged.entries
            if e.kind == S.WALL && active_walls[e.id] && !in_queue[e.id]
                in_queue[e.id] = true
                push!(queue, e.id)
            end
        end
    end

    new_cell_id = zeros(Int, length(cells))
    new_walls = S.Gap[]
    new_wall_id = zeros(Int, length(walls))
    for k in 1:length(walls)
        if active_walls[k]
            push!(new_walls, walls[k])
            new_wall_id[k] = length(new_walls)
        end
    end
    new_cells = S.Face[]
    for i in 1:length(cells)
        active_cells[i] || continue
        new_cell_id[i] = length(new_cells) + 1
        entries = S.Entry[]
        for e in cells[i].entries
            if e.kind == S.WALL
                nid = new_wall_id[e.id]
                nid == 0 && error("coarsen_submap!: dead wall $(e.id) in active cell $i")
                push!(entries, S.Entry(e.kind, nid, e.a, e.b))
            else
                push!(entries, e)
            end
        end
        push!(new_cells, S.Face(entries))
    end

    sub.cells = new_cells
    sub.walls = new_walls
    sub.wall_adj = rebuild_wall_adj(new_cells, new_walls)
    sub.gamma = gamma
    sub.tree = nothing
    return sub
end

# ---------------------------------------------------------------------------
# Centroid-edge decomposition of the dual tree (Chazelle §2.3)
# ---------------------------------------------------------------------------

function _build_full_dual_adj(sub::Submap)::Vector{Vector{Tuple{Int,Int}}}
    adj = [Tuple{Int,Int}[] for _ in 1:length(sub.cells)]
    for (wid, (c1, c2)) in pairs(sub.wall_adj)
        push!(adj[c1], (c2, wid))
        push!(adj[c2], (c1, wid))
    end
    return adj
end

function _centroid_tree(sub::Submap, full_adj::Vector{Vector{Tuple{Int,Int}}},
                        nodes::Vector{Int}, member::Vector{Int},
                        parent::Vector{Int}, sizes::Vector{Int},
                        epoch::Base.RefValue{Int})::CentroidNode
    k = length(nodes)
    k >= 1 || error("build_centroid_tree: empty node set")
    k == 1 && return CentroidNode(true, nodes[1], 0, nothing, nothing)

    epoch[] += 1
    mark = epoch[]
    for u in nodes
        member[u] = mark
        parent[u] = -1
        sizes[u] = 1
    end

    root = nodes[1]
    parent[root] = 0
    order = Int[]
    sizehint!(order, k)
    stack = Int[root]
    while !isempty(stack)
        u = pop!(stack)
        push!(order, u)
        for (v, _wid) in full_adj[u]
            if member[v] == mark && parent[v] == -1
                parent[v] = u
                push!(stack, v)
            end
        end
    end
    length(order) == k || error("build_centroid_tree: dual graph is disconnected")

    for i in k:-1:1
        u = order[i]
        p = parent[u]
        p != 0 && (sizes[p] += sizes[u])
    end

    centroid = 0
    for u in order
        worst = parent[u] == 0 ? 0 : k - sizes[u]
        for (v, _wid) in full_adj[u]
            if member[v] == mark && parent[v] == u
                worst = max(worst, sizes[v])
            end
        end
        if worst <= k ÷ 2
            centroid = u
            break
        end
    end
    centroid == 0 && error("build_centroid_tree: no centroid found")

    best_wall = 0
    best_branch = -1
    for (v, wid) in full_adj[centroid]
        member[v] == mark || continue
        branch = parent[v] == centroid ? sizes[v] :
                 parent[centroid] == v ? k - sizes[centroid] :
                 error("build_centroid_tree: neighbour is neither parent nor child")
        if branch > best_branch
            best_branch = branch
            best_wall = wid
        end
    end
    best_wall == 0 && error("build_centroid_tree: centroid has no incident wall")

    forward_root, _reverse_root = sub.wall_adj[best_wall]
    epoch[] += 1
    lmark = epoch[]
    left_nodes = Int[]
    lstack = Int[forward_root]
    member[forward_root] = lmark
    while !isempty(lstack)
        u = pop!(lstack)
        push!(left_nodes, u)
        for (v, wid) in full_adj[u]
            (wid == best_wall || member[v] != mark) && continue
            member[v] = lmark
            push!(lstack, v)
        end
    end
    right_nodes = Int[u for u in order if member[u] == mark]
    (isempty(left_nodes) || isempty(right_nodes)) &&
        error("build_centroid_tree: wall $best_wall does not split the component")
    left = _centroid_tree(sub, full_adj, left_nodes, member, parent, sizes, epoch)
    right = _centroid_tree(sub, full_adj, right_nodes, member, parent, sizes, epoch)
    return CentroidNode(false, 0, best_wall, left, right)
end

"""
    build_centroid_tree(sub) -> CentroidNode

Binary centroid-edge decomposition of the dual tree of `sub` in `O(μ log μ)`
time.  For a component of `k >= 2` cells, a centroid cell `u` (every branch
at most `k ÷ 2` cells) is found in `O(k)`, and the wall towards its heaviest
branch is chosen as the split; both sides are then recursed on.  With
maximum degree at most four the heaviest branch has at least
`ceil((k-1)/4)` cells, so each side has at most `ceil(3k/4)` cells and
the decomposition has depth `O(log k)`.
"""
function build_centroid_tree(sub::Submap)::CentroidNode
    n = length(sub.cells)
    n >= 1 || error("build_centroid_tree: submap has no cells")
    full_adj = _build_full_dual_adj(sub)
    return _centroid_tree(sub, full_adj, collect(1:n),
                          zeros(Int, n), zeros(Int, n), zeros(Int, n), Ref(0))
end

# ---------------------------------------------------------------------------
# Direct (base-case) submap construction
# ---------------------------------------------------------------------------

"""
    direct_submap(g, lo, hi, γ, stats=nothing) -> Submap

Build the exact vertical visibility map of the subchain `lo:hi` inside
`S.open_root(g, lo, hi, extreme)` by repeatedly splitting the pending
face at its first inward vertical ray, then coarsen to granularity `γ`
(if `γ > 1`) and build the centroid tree.
"""
function direct_submap(g::S.Geometry, lo::Int, hi::Int, gamma::Int,
                       stats::Union{Nothing,Statistics}=nothing)::Submap
    lo <= hi || error("direct_submap: lo ($lo) > hi ($hi)")
    extreme = lo
    best_x = S.vertex(g, lo)[1]
    for t in (lo + 1):hi
        x = S.vertex(g, t)[1]
        if x > best_x
            best_x = x
            extreme = t
        end
    end

    pending = S.Face[S.open_root(g, lo, hi, extreme)]
    walls = S.Gap[]
    leaves = S.Face[]
    while !isempty(pending)
        f = pop!(pending)
        segments = S.expand(g, f)
        rays = S.inward_rays(segments)
        if isempty(rays)
            push!(leaves, f)
        else
            p, d = first(rays)
            hit = S.direct_hit(g, segments, p.point, d)
            hit === nothing && error("direct_submap: inward ray from $(p.point) misses the face")
            gap = S.Gap(p, hit)
            push!(walls, gap)
            c1, c2 = S.split_face(g, f, gap, length(walls))
            push!(pending, c1, c2)
        end
    end

    sub = Submap(lo, hi, extreme, 1, leaves, walls,
                 rebuild_wall_adj(leaves, walls), nothing)
    if gamma > 1
        coarsen_submap!(sub, gamma, stats)
    end
    sub.tree = build_centroid_tree(sub)
    if stats !== nothing
        stats.direct_submaps += 1
    end
    return sub
end

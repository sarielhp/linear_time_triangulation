# ---------------------------------------------------------------------------
# Hierarchy layout and ray-shooting oracles (Chazelle §3.4, §4.1)
#
# Blocks form a complete binary heap over the edge range `0:n` exactly as
# in prog/03/prog/04: `padded` is the next power of two >= n, leaf `i`
# (`0 <= i < n`) sits at index `padded + i` covering `[i, i+1]`, and an
# internal node `i` covers its children `2i` and `2i+1`.  A dyadic block
# of width `w` covering `[cur, cur+w]` therefore has id
# `(padded ÷ w) + (cur ÷ w)`.
# ---------------------------------------------------------------------------

"""
    layout_hierarchy(g; beta=1//5, base_size=8) -> Hierarchy

Build the dyadic block heap over `0:S.edge_count(g)` with no submaps or
oracles attached yet.
"""
function layout_hierarchy(g::S.Geometry; beta::Rational{Int}=1//5,
                          base_size::Int=8)::Hierarchy
    n = S.edge_count(g)
    n > 0 || error("layout_hierarchy: geometry has no edges")
    padded = nextpow(2, n)
    blocks = Vector{Union{Nothing,S.Block}}(nothing, 2 * padded - 1)
    for i in 0:(n - 1)
        blocks[padded + i] = S.Block(i, i + 1, 1, S.rightmost(g, i, i + 1))
    end
    for i in (padded - 1):-1:1
        left = blocks[2i]
        isnothing(left) && continue
        right = blocks[2i + 1]
        hi = isnothing(right) ? left.hi : right.hi
        extreme = isnothing(right) ? left.extreme :
            S.rightmost(g, left.extreme, right.extreme)
        blocks[i] = S.Block(left.lo, hi, 2 * left.width, extreme)
    end
    return Hierarchy(g, beta, base_size, padded, blocks,
                     Vector{Union{Nothing,Submap}}(nothing, length(blocks)),
                     Vector{Union{Nothing,Oracle}}(nothing, length(blocks)),
                     Statistics())
end

"""
    build_oracle(g, b, sub, stats) -> Oracle

Build a §3.4 query-map oracle for block `b` from its submap `sub`.
Trivial blocks (at most one cell, or width at most 8) get no map and are
shot by direct edge scans instead.
"""
function build_oracle(g::S.Geometry, b::S.Block, sub::Submap,
                      stats::Statistics)::Oracle
    if length(sub.cells) <= 1 || (b.hi - b.lo) <= 8
        return Oracle(b, nothing)
    end
    map = S.query_map(g, b, sub.cells, length(sub.walls), stats.qstats)
    stats.oracle_builds += 1
    return Oracle(b, map)
end

"""
    shoot_subchain(h, block_id, p, d) -> S.Contact

Shoot the vertical ray from `p` in direction `d` against the original
edges of one dyadic block.  Uses the block's query-map oracle when one
exists, and otherwise scans the block's edges directly.  The result is
the nearest chain contact, or the frame exit when the ray misses the
chain inside the block's frame.
"""
function shoot_subchain(h::Hierarchy, block_id::Int, p::S.Point, d::Int)::S.Contact
    (1 <= block_id <= length(h.blocks)) ||
        throw(ArgumentError("shoot_subchain: block id $block_id out of range"))
    b = h.blocks[block_id]
    b === nothing && throw(ArgumentError("shoot_subchain: block $block_id is padding"))
    g = h.geometry

    oracle = block_id <= length(h.oracles) ? h.oracles[block_id] : nothing
    # A ray starting outside the frame, or beyond the frame in its
    # direction of travel, cannot meet any chain edge (all lie inside
    # the frame).  Return the frame exit directly instead of asking the
    # oracle probe, which is only defined inside the clipped frame.
    outside = p[1] < g.frame[1][1] || p[1] > g.frame[2][1] ||
              (d > 0 && p[2] > g.frame[3][2]) ||
              (d < 0 && p[2] < g.frame[1][2])
    if outside
        if oracle !== nothing && oracle.map !== nothing
            h.stats.oracle_queries += 1
        else
            h.stats.direct_queries += 1
        end
        return S.frame_exit(g, p, d)
    end
    if oracle !== nothing && oracle.map !== nothing
        h.stats.oracle_queries += 1
        return S.physical_query(g, S.Supplier(b, S.Gap[], oracle.map), p, d,
                                h.stats.qstats)
    end

    h.stats.direct_queries += 1
    best = S.frame_exit(g, p, d)
    for i in (b.lo + 1):min(b.hi, S.edge_count(g))
        best = S.take_nearer(best, S.original_edge_hit(g, i, p, d), d)
    end
    if b.lo < b.hi && 0 <= b.extreme <= S.edge_count(g)
        ev = S.vertex(g, b.extreme)
        if p[1] == ev[1] && d * (ev[2] - p[2]) > 0
            hit = S.chain_contact(g, b.extreme,
                                  clamp(b.extreme + 1, b.lo + 1, b.hi))
            best = S.take_nearer(best, hit, d)
        end
    end
    return best
end

# ---------------------------------------------------------------------------
# Arc cutting (Chazelle §3.4): a bank entry becomes at most two partial
# end-editions plus maximal aligned dyadic blocks over its integer-edge
# interior.
# ---------------------------------------------------------------------------

struct ArcCut
    partial_edges::Vector{S.Portion}
    block_ids::Vector{Int}
end

function _partial_portion(g::S.Geometry, a, b, edge::Int)::S.Portion
    return S.Portion(S.chain_contact(g, S.Scalar(a), edge),
                     S.chain_contact(g, S.Scalar(b), edge), edge)
end

function _highest_power_of_two_le(limit::Int)::Int
    w = 1
    while 2 * w <= limit
        w *= 2
    end
    return w
end

"""
    arc_cut(h, e; max_width=h.padded) -> ArcCut

Decompose a bank entry `e` covering parameters `[lo, hi]` into partial
portions of its first/last original edges plus the maximal aligned
dyadic blocks (of width at most `max_width`) covering the integer
interval `[ceil(lo), floor(hi))`.  The pieces cover `[lo, hi]` exactly,
with no gaps or overlaps beyond shared endpoints.
"""
function arc_cut(h::Hierarchy, e::S.Entry; max_width::Int=h.padded)::ArcCut
    e.kind == S.BANK || throw(ArgumentError("arc_cut: entry is not a bank entry"))
    h.stats.arc_cuts += 1
    g = h.geometry
    partial_edges = S.Portion[]
    block_ids = Int[]
    lo, hi = minmax(e.a.parameter, e.b.parameter)
    lo == hi && return ArcCut(partial_edges, block_ids)

    if floor(Int, lo) == ceil(Int, hi) - 1
        idx = floor(Int, lo) + 1
        push!(partial_edges, _partial_portion(g, lo, hi, idx))
        return ArcCut(partial_edges, block_ids)
    end

    a = ceil(Int, lo)
    b = floor(Int, hi)
    if lo < a
        push!(partial_edges, _partial_portion(g, lo, a, floor(Int, lo) + 1))
    end
    if b < hi
        push!(partial_edges, _partial_portion(g, b, hi, b + 1))
    end

    effective_max = min(max_width, h.padded)
    effective_max >= 1 || throw(ArgumentError("arc_cut: max_width must be positive"))
    cur = a
    while cur < b
        w = _highest_power_of_two_le(min(effective_max, b - cur))
        while cur % w != 0
            w >>= 1
        end
        bid = (h.padded ÷ w) + (cur ÷ w)
        blk = h.blocks[bid]
        blk === nothing && error("arc_cut: dyadic block $bid for [$cur, $(cur + w)) is missing")
        (blk.lo == cur && blk.hi == cur + w) ||
            error("arc_cut: block $bid covers [$(blk.lo), $(blk.hi)), expected [$cur, $(cur + w))")
        push!(block_ids, bid)
        cur += w
    end
    return ArcCut(partial_edges, block_ids)
end

"""
    shoot_arc(h, e, p, d; max_width=h.padded) -> Union{Nothing,S.Contact}

Nearest hit of the ray from `p` in direction `d` on the bank arc `e`, or
nothing when the ray misses the arc.  Frame exits from subchain queries
are ignored: only genuine chain contacts count.
"""
function shoot_arc(h::Hierarchy, e::S.Entry, p::S.Point, d::Int;
                   max_width::Int=h.padded)::Union{Nothing,S.Contact}
    g = h.geometry
    cut = arc_cut(h, e; max_width=max_width)
    best = nothing
    for seg in cut.partial_edges
        best = S.take_nearer(best, S.portion_hit(g, seg, p, d; inclusive=false), d)
    end
    for bid in cut.block_ids
        hit = shoot_subchain(h, bid, p, d)
        S.on_chain(hit) || continue
        best = S.take_nearer(best, hit, d)
    end
    return best
end

"""
    local_shoot_face(h, f, p, d; max_width=h.padded) -> Union{Nothing,S.Contact}

Nearest hit of the ray from `p` in direction `d` on the bank and frame
boundary of face `f` (wall entries are internal chords, not obstacles).
"""
function local_shoot_face(h::Hierarchy, f::S.Face, p::S.Point, d::Int;
                          max_width::Int=h.padded)::Union{Nothing,S.Contact}
    h.stats.local_shoots += 1
    g = h.geometry
    best = nothing
    for e in f.entries
        if e.kind == S.BANK
            hit = shoot_arc(h, e, p, d; max_width=max_width)
            best = S.take_nearer(best, hit, d)
        elseif e.kind == S.FRAME
            seg = S.Portion(e.a, e.b, -e.id)
            best = S.take_nearer(best, S.portion_hit(g, seg, p, d; inclusive=false), d)
        else
            continue
        end
    end
    return best
end

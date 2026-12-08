function direct_shoot(g,b,p,d)
    best = S.frame_exit(g,p,d)
    for i in b.lo+1:b.hi
        best = S.take_nearer(best,S.original_edge_hit(g,i,p,d),d)
    end
    best
end

function generator_contact(g,b,generator)
    t = generator-1
    S.chain_contact(g,t,clamp(generator,b.lo+1,b.hi))
end

# Reflect the incidence primitive's left tilt to look just right of the ray.
# Facing along a CCW cell boundary, its open sector runs from the outgoing
# tangent to the reversed incoming tangent. Reflection swaps these two rays.
function before_hit(g,outgoing,incoming,start,finish,d)
    u = S.toward(g,outgoing,start,true)
    v = S.toward(g,incoming,finish,false)
    S.LocalIncidence.incoming_sector_contains((-v[1],v[2]),(-u[1],u[2]),d)
end

function arrival_cell(h,map,hit,d)
    g = h.geometry
    for (i,f) in pairs(map.subdivision.cells), (j,e) in pairs(f.entries)
        h.stats.routing_entries += 1
        prev = f.entries[mod1(j-1,length(f.entries))]
        if S.same_contact(g,e.a,hit) || S.same_contact(g,prev.b,hit)
            before_hit(g,e,prev,e.a,prev.b,d) && return i
        elseif S.interior_contact(e,hit) && before_hit(g,e,e,hit,hit,d)
            return i
        end
    end
    error("DI SHOOT could not locate the incident cell before hit $hit in direction $d")
end

function shoot_targets(h,targets,p,d,generator,depth,best)
    for id in targets
        hit = shoot_cached(h,id,p,d,generator,depth)
        best = S.take_nearer(best,hit,d)
    end
    best
end

function route_shoot(h,b,map,p,d,generator,depth)
    stats = h.stats
    stats.routed_shoots += 1
    stats.separator_target_queries += length(map.separator_targets)
    best = S.frame_exit(h.geometry,p,d)
    best = shoot_targets(h,map.separator_targets,p,d,generator,depth+1,best)
    t = generator-1
    if b.lo <= t <= b.hi && d*(h.geometry.vertices[generator][2]-p[2]) > 0
        stats.generator_hits += 1
        best = S.take_nearer(best,generator_contact(h.geometry,b,generator),d)
    end
    label = map.group_of[arrival_cell(h,map,best,d)]
    iszero(label) && return best
    stats.group_routes += 1
    targets = map.group_targets[label]
    stats.group_target_queries += length(targets)
    shoot_targets(h,targets,p,d,generator,depth+1,best)
end

function shoot_cached(h,id,p,d,generator,depth)
    stats = h.stats
    stats.shoot_calls += 1
    stats.recursive_shoots += Int(depth > 0)
    stats.max_query_depth = max(stats.max_query_depth,depth)
    if h.query_stamp[id] == h.epoch
        stats.memoized_shoots += 1
        return h.query_hits[id]
    end
    b = h.blocks[id]::S.Block
    found = if is_small(h,b)
        stats.small_shoots += 1
        stats.small_shoot_edge_tests += b.hi-b.lo
        direct_shoot(h.geometry,b,p,d)
    else
        route_shoot(h,b,h.maps[id]::RoughMap,p,d,generator,depth)
    end
    h.query_hits[id] = found
    h.query_stamp[id] = h.epoch
    found
end

function shoot_from_targets(h,targets,p,d,generator)
    h.epoch += 1
    shoot_targets(h,targets,p,d,generator,0,S.frame_exit(h.geometry,p,d))
end

"""
    shoot(hierarchy, id, origin, direction, generator)

Shoot against the chain in a proper occupied heap block and the enclosing box.
Pass the physical ray origin on the vertical line of the one-based original
vertex `generator`, and direction `-1` (down) or `1` (up). Points at the
origin are excluded. The returned contact uses an original edge or box side.
"""
function shoot(h::Hierarchy,id::Int,origin,d::Int,generator::Int)
    2 <= id <= length(h.blocks) && !isnothing(h.blocks[id]) ||
        throw(ArgumentError("expected an occupied proper block ID"))
    d in (-1,1) || throw(ArgumentError("expected direction -1 or 1"))
    g = h.geometry
    p = S.point(origin)
    1 <= generator <= length(g.vertices) && p[1] == g.vertices[generator][1] ||
        throw(ArgumentError("origin must be on the original generator's vertical line"))
    a,_,c,_ = g.frame
    a[2] <= p[2] <= c[2] || throw(ArgumentError("origin is outside the box"))
    exit = S.frame_exit(g,p,d)
    exit.point == p && return exit
    shoot_from_targets(h,(id,),p,d,generator)
end

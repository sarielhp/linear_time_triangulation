# Negative wall ids belong to this trial subdivision. Permanent sides of
# the original face keep their positive ids and their weights.
struct TrialSubdivision
    cells::Vector{Face}
    gaps::Vector{Gap}
end
TrialSubdivision(face::Face) = TrialSubdivision([face], Gap[])

function install_trial!(g, trial::TrialSubdivision, gap)
    d = direction(gap)
    for (i, cell) in pairs(trial.cells)
        start = locate(g,cell,gap.a,d)
        isnothing(start) && continue
        stop = locate(g,cell,gap.b,-d)
        isnothing(stop) && error("projected wall has no far visit in its trial cell")
        push!(trial.gaps,gap)
        first,second = split_face(cell,gap,start,stop,-length(trial.gaps))
        trial.cells[i] = first
        push!(trial.cells,second)
        return
    end
    # A coincident installed gap has no remaining open departure sector.
end

function trial_tree(trial, balance_sides)
    neighbors = [Tuple{Int,Int}[] for _ in trial.cells]
    first_owner = zeros(Int,length(trial.gaps))
    weights = zeros(Int,length(trial.cells))
    for (i,cell) in pairs(trial.cells)
        old_sides = 0
        for side in cell.entries
            side.kind == WALL || continue
            if side.id > 0
                old_sides += 1
                continue
            end
            wall = -side.id
            other = first_owner[wall]
            if iszero(other)
                first_owner[wall] = i
            else
                push!(neighbors[i],(other,wall))
                push!(neighbors[other],(i,wall))
            end
        end
        weights[i] = balance_sides ? old_sides : cell.marks
    end
    neighbors,weights
end

# Orient the tree once and sum the weights from leaves to root.
function subtree_weights!(neighbors, weights)
    parent = zeros(Int,length(weights))
    order = [1]
    for node in order
        for (child,_) in neighbors[node]
            child == parent[node] && continue
            parent[child] = node
            push!(order,child)
        end
    end
    for node in Iterators.reverse(order)
        node == 1 || (weights[parent[node]] += weights[node])
    end
    parent
end

function centroid_choice(trial, balance_sides)
    neighbors,weights = trial_tree(trial,balance_sides)
    parent = subtree_weights!(neighbors,weights)
    total = weights[1]
    node = 1
    while true
        heaviest = wall_id = next_node = 0
        for (neighbor,wall) in neighbors[node]
            mass = neighbor == parent[node] ? total-weights[node] : weights[neighbor]
            if mass > heaviest
                heaviest,wall_id,next_node = mass,wall,neighbor
            end
        end
        if 2heaviest > total
            node = next_node
        elseif 5heaviest >= total
            return (;gap=trial.gaps[wall_id],cell=node)
        else
            return (;gap=nothing,cell=node)
        end
    end
end

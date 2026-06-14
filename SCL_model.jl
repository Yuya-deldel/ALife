# Substrate-Catalyst-Link model
# 2S + C -> L + C 
# L + L -> L-L 
# L -> 2S

using Plots

##############################
# parameters and data structs

const SPACE_SIZE = 16

# initial conditions
const INITIAL_SUBSTRATE_DENSITY = 0.8
const INITIAL_CATALYST_POSITIONS = [(8, 8)]
const INITIAL_BONDED_LINK_POSITIONS = [
    (5, 6, 6, 5), (6, 5, 7, 5), (7, 5, 8, 5), (8, 5, 9, 5), (9, 5, 10, 5),
    (10, 5, 11, 6), (11, 6, 11, 7), (11, 7, 11, 8), (11, 8, 11, 9), (11, 9, 11, 10),
    (11, 10, 10, 11), (10, 11, 9, 11), (9, 11, 8, 11), (8, 11, 7, 11), (7, 11, 6, 11),
    (6, 11, 5, 10), (5, 10, 5, 9), (5, 9, 5, 8), (5, 8, 5, 7), (5, 7, 5, 6),
]

# model-parameters
const PRODUCTION_PROBABILITY                = 0.95
const DISINTEGRATION_PROBABILITY            = 0.0005
const BONDING_CHAIN_INITIATE_PROBABILITY    = 0.1
const BONDING_CHAIN_EXTEND_PROBABILITY      = 0.6
const BONDING_CHAIN_SPLICE_PROBABILITY      = 0.9
const BOND_DECAY_PROBABILITY                = 0.0005
const ABSORPTION_PROBABILITY                = 0.5
const EMISSION_PROBABILITY                  = 0.5

@enum CellType::UInt8 begin 
    Catalyst
    Substrate 
    Link 
    Link_Substrate
    Hole
end

function mobility_factor(celltype)
    if celltype == Catalyst
        return 0.0001 
    elseif celltype == Substrate
        return 0.1 
    elseif celltype == Link 
        return 0.05 
    elseif celltype == Link_Substrate
        return 0.05 
    else
        return 0.1 
    end 
end

mutable struct Cell 
    type::CellType
    disintegrating_flag::Bool 
    bonds
end

##############################
# main routines
function initialize()
    particles = Array{Cell}(undef, SPACE_SIZE, SPACE_SIZE)
    for x = 1 : SPACE_SIZE, y = 1 : SPACE_SIZE
        if rand() < INITIAL_SUBSTRATE_DENSITY
            particles[x, y] = Cell(Substrate, false, [])
        else
            particles[x, y] = Cell(Hole, false, [])
        end
    end

    for (x, y) in INITIAL_CATALYST_POSITIONS
        particles[x, y].type = Catalyst
    end

    for (x0, y0, x1, y1) in INITIAL_BONDED_LINK_POSITIONS
        particles[x0, y0].type = Link 
        push!(particles[x0, y0].bonds, (x0, y0, x1, y1))
        push!(particles[x1, y1].bonds, (x1, y1, x0, y0))
    end
    return particles
end

function move!(particles)
    moved = fill(false, SPACE_SIZE, SPACE_SIZE)
    for x = 1 : SPACE_SIZE, y = 1 : SPACE_SIZE
        cell = particles[x, y]
        n_x, n_y = get_random_neumann_neighborhood(x, y)
        n_cell = particles[n_x, n_y]
        
        # 2 粒子の mobility factor の相乗平均を total mobility factor とする
        move_flag = rand() < sqrt(mobility_factor(cell.type) * mobility_factor(n_cell.type))
        is_moved = moved[x, y] || moved[n_x, n_y]                   # すでに動いている
        is_free = isempty(cell.bonds) && isempty(n_cell.bonds)      # bond で束縛されていない
        if move_flag && !is_moved && is_free    
            # 粒子の移動 (入れ替え)
            particles[x, y] = n_cell
            particles[n_x, n_y] = cell 
            moved[x, y] = true 
            moved[n_x, n_y] = true 
        end
    end
end

function reaction!(particles)
    for x = 1 : SPACE_SIZE, y = 1 : SPACE_SIZE
        production!(particles, x, y, PRODUCTION_PROBABILITY)
        disintegration!(particles, x, y ,DISINTEGRATION_PROBABILITY)
        bonding!(particles, x, y, BONDING_CHAIN_INITIATE_PROBABILITY, BONDING_CHAIN_SPLICE_PROBABILITY, BONDING_CHAIN_EXTEND_PROBABILITY)
        bond_decay!(particles, x, y, BOND_DECAY_PROBABILITY)
        absorption!(particles, x, y, ABSORPTION_PROBABILITY)
        emission!(particles, x, y, EMISSION_PROBABILITY)
    end
end

function plotSCL(particles)
    X_substrate, Y_substrate = [], []
    X_catalyst, Y_catalyst = [], []
    X_Link, Y_Link = [], []
    plt = plot()
    for x = 1 : SPACE_SIZE, y = 1 : SPACE_SIZE
        celltype = particles[x, y].type 
        if celltype == Substrate 
            push!(X_substrate, x)
            push!(Y_substrate, y)
        elseif celltype == Catalyst
            push!(X_catalyst, x)
            push!(Y_catalyst, y)
        elseif celltype == Link
            push!(X_Link, x)
            push!(Y_Link, y)
            plot_bonds!(plt, particles[x, y].bonds)
        elseif celltype == Link_Substrate 
            push!(X_substrate, x)
            push!(X_Link, x)
            push!(Y_substrate, y)
            push!(Y_Link, y)
            plot_bonds!(plt, particles[x, y].bonds)
        end
    end

    scatter!(plt, X_catalyst, Y_catalyst, markershape=:circle, markersize=20, markercolor=:purple)
    scatter!(plt, X_Link, Y_Link, markershape=:rect, markersize=20, markercolor=:white, markerstrokewidth=2, markerstrokecolor=:blue) 
    scatter!(plt, X_substrate, Y_substrate, markershape=:circle, markersize=15, markercolor=:green)
    
    return plt
end

function mkmp4(steps, filename)
    default(
        xshowaxis=false, 
        yshowaxis=false,
        xlims=(0, SPACE_SIZE+1), 
        ylims=(0, SPACE_SIZE+1), 
        size=(1000, 1000),
        legend=:none,
        markeralpha = 0.8
    )
    
    anim = Animation()
    particles = initialize()
    for _ = 1 : steps 
        move!(particles)
        reaction!(particles)

        plt = plotSCL(particles)
        frame(anim, plt) 
    end

    mp4(anim, "SCL_$(filename).mp4", fps=2)
end

##############################
# subroutines
function _idx(index, δ)
    if index == 1 && δ == -1
        return SPACE_SIZE
    elseif index == SPACE_SIZE && δ == 1
        return 1
    else 
        return index + δ
    end
end

function get_random_neumann_neighborhood(x, y)
    neighborhood = [(x, _idx(y, 1)), (x, _idx(y, -1)), (_idx(x, 1), y), (_idx(x, -1), y)]
    n_x, n_y = rand(neighborhood)
    return n_x, n_y
end

function get_moore_neighborhood(x, y)
    neighborhood = [
        (_idx(x, -1), _idx(y, -1)), (x, _idx(y, -1)), (_idx(x, 1), _idx(y, -1)),
        (_idx(x, -1), y), (_idx(x, 1), y),
        (_idx(x, -1), _idx(y, 1)), (x, _idx(y, 1)), (_idx(x, 1), _idx(y, 1))
    ]
    return neighborhood
end

function get_random_moore_neighborhood(x, y)
    neighborhood = get_moore_neighborhood(x, y)
    n_x, n_y = rand(neighborhood)
    return n_x, n_y
end

# pick up 2 neighbor cells
function get_random_2_moore_neighborhood(x, y)
    n0_x, n0_y = get_random_moore_neighborhood(x, y)
    if x == n0_x 
        n1_x = rand([_idx(n0_x, -1), _idx(n0_x, 1)])
        n1_y = n0_y
    elseif y == n0_y
        n1_x = n0_y
        n1_y = rand([_idx(n0_y, -1), _idx(n0_y, 1)])
    else
        n1_x, n1_y = rand([(x, n0_y), (n0_x, y)])
    end
    return n0_x, n0_y, n1_x, n1_y
end

# x, y の moore 近傍のうち、n_x, n_y に隣接する二つの座標を返す
function get_adjacent_moore_neighborhood(x, y, n_x, n_y)
    if x == n_x
        n0_x = _idx(n_x, -1)
        n0_y = n_y
        n1_x = _idx(n_x, 1)
        n1_y = n_y
    elseif y == n_y 
        n0_x = n_x
        n0_y = _idx(n_y, -1)
        n1_x = n_x
        n1_y = _idx(n_y, 1)
    else
        n0_x = x
        n0_y = n_y 
        n1_x = n_x 
        n1_y = y
    end
    return n0_x, n0_y, n1_x, n1_y
end

# reaction functions
# 2S + C -> L + C
function production!(particles, x, y, p)
    cell = particles[x, y]
    n0_x, n0_y, n1_x, n1_y = get_random_2_moore_neighborhood(x, y)
    cell_0 = particles[n0_x, n0_y]
    cell_1 = particles[n1_x, n1_y]
    can_react = cell.type == Catalyst && cell_0.type == Substrate && cell_1.type == Substrate
    prod_flag = rand() < p 
    if can_react && prod_flag
        cell_0.type = Hole
        cell_1.type = Link
    end
end

# L -> 2S
function disintegration!(particles, x, y, p)
    cell = particles[x, y]
    # set disintegration flag
    if (cell.type == Link || cell.type == Link_Substrate) && rand() < p
        cell.disintegrating_flag = true
    end

    if cell.disintegrating_flag
        emission!(particles, x, y, 1.1)         # Link が substrate を含む場合は強制放出
        n_x, n_y = get_random_moore_neighborhood(x, y)
        cell_n = particles[n_x, n_y]
        if cell.type == Link && cell_n.type == Hole
            bond_decay!(particles, x, y, 1.1)    # Link の bond をすべて消す
            cell.type = Substrate
            cell_n.type = Substrate
            cell.disintegrating_flag = false
        end
    end       
end

# L + L -> L-L 
function bonding!(particles, x, y, initiate_prob, splice_prob, extend_prob; chain_flag=true, catalyst_flag=true)
    cell = particles[x, y]
    n_x, n_y = get_random_moore_neighborhood(x, y)
    cell_n = particles[n_x, n_y]
    
    # molecular type check
    if !(cell.type == Link) && !(cell.type == Link_Substrate)
        return 
    elseif !(cell_n.type == Link) && !(cell_n.type == Link_Substrate)
        return 
    elseif (x, y, n_x, n_y) in cell.bonds     # すでに bond である
        return 
    elseif length(cell.bonds) >= 2 || length(cell_n.bonds) >= 2   # bonds の数は二個まで
        return 
    end  
    
    # molecular position check
    # 角度 45°
    an0_x, an0_y, an1_x, an1_y = get_adjacent_moore_neighborhood(x, y, n_x, n_y)
    if (x, y, an0_x, an0_y) in cell.bonds || (x, y, an1_x, an1_y) in cell.bonds         
        return 
    end  
    an0_x, an0_y, an1_x, an1_y = get_adjacent_moore_neighborhood(n_x, n_y, x, y)
    if (n_x, n_y, an0_x, an0_y) in cell_n.bonds || (n_x, n_y, an1_x, an1_y) in cell_n.bonds  
        return 
    end 
    # 交差型結合
    an0_x, an0_y, an1_x, an1_y = get_adjacent_moore_neighborhood(x, y, n_x, n_y)
    if (an1_x, an1_y, an0_x, an0_y) in particles[an1_x, an1_y].bonds      
        return 
    end
    
    # moore 近傍に二つの結合をもつ膜分子がある場合は結合しない (chain_flag)
    # moore 近傍に触媒分子が存在する場合は結合しない (catalyst_flag)
    mn_list = [get_moore_neighborhood(x, y); get_moore_neighborhood(n_x, n_y)]
    if catalyst_flag 
        for (mn_x, mn_y) in mn_list
            if particles[mn_x, mn_y].type == Catalyst
                return 
            end
        end
    end
    if chain_flag
        for (mn_x, mn_y) in mn_list 
            if length(particles[mn_x, mn_y].bonds) >= 2 
                if !((mn_x, mn_y, x, y) in particles[mn_x, mn_y].bonds) && !((mn_x, mn_y, n_x, n_y) in particles[mn_x, mn_y].bonds)
                    return 
                end
            end
        end
    end

    # 結合処理
    if length(cell.bonds) == 0 && length(cell_n.bonds) == 0 
        p = initiate_prob
    elseif length(cell.bonds) == 1 && length(cell_n.bonds) == 1
        p = splice_prob
    else
        p = extend_prob
    end
    if rand() < p 
        push!(cell.bonds, (x, y, n_x, n_y))
        push!(cell_n.bonds, (n_x, n_y, x, y))
    end
end

function bond_decay!(particles, x, y, p)
    cell = particles[x, y]
    if (cell.type == Link || cell.type == Link_Substrate) && rand() < p 
        for bond in cell.bonds 
            n_x = bond[3]
            n_y = bond[4]
            cell_n = particles[n_x, n_y]
            setdiff!(cell_n.bonds, [(n_x, n_y, x, y)])
        end
        cell.bonds = []
    end
end

# 膜が基質を吸収する
function absorption!(particles, x, y, p)
    cell = particles[x, y] 
    n_x, n_y = get_random_moore_neighborhood(x, y)
    cell_n = particles[n_x, n_y]

    if cell.type != Link || cell_n.type != Substrate 
        return 
    elseif rand() < p 
        cell.type = Link_Substrate 
        cell_n.type = Hole 
    end 
end

# 膜が基質を放出する
function emission!(particles, x, y, p)
    cell = particles[x, y]
    n_x, n_y = get_random_moore_neighborhood(x, y)
    cell_n = particles[n_x, n_y]

    if cell.type != Link_Substrate || cell_n.type != Hole
        return 
    elseif rand() < p 
        cell.type = Link 
        cell_n.type = Substrate
    end
end

##############################
# plotting subroutines 
function plot_bonds!(plt, bonds)
    for (x0, y0, x1, y1) in bonds
        if !((x1, y1) in get_moore_neighborhood(x0, y0))
            error("irregular bond was found: (x0, y0 : x1, y1) = ", x0, " ", y0, " : ", x1, " ", y1)
        elseif abs(x0 - x1) <= 1 && abs(y0 - y1) <= 1
            plot!(plt, [x0, x1], [y0, y1], linewidth=4, linecolor=:blue, linealpha=0.8)
            return
        end
        
        # boundary case 
        if x0 == 1 && x1 == SPACE_SIZE
            xb0 == 0.5 
            xb1 == SPACE_SIZE + 0.5
        elseif x0 == SPACE_SIZE && x1 == 1 
            xb0 == SPACE_SIZE + 0.5 
            xb1 == 0.5 
        else 
            xb0 == (x0 + x1) * 0.5 
            xb1 == xb0 
        end
        if y0 == 1 && y1 == SPACE_SIZE
            yb0 == 0.5 
            yb1 == SPACE_SIZE + 0.5
        elseif y0 == SPACE_SIZE && y1 == 1 
            yb0 == SPACE_SIZE + 0.5 
            yb1 == 0.5 
        else 
            yb0 == (y0 + y1) * 0.5 
            yb1 == yb0 
        end
        plot!(plt, [x0, xb0], [y0, yb0], linewidth=4, linecolor=:blue, linealpha=0.8)
        plot!(plt, [xb1, x1], [yb1, y1], linewidth=4, linecolor=:blue, linealpha=0.8)
    end
end
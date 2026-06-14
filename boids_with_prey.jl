using Plots

# parameters
const SIZE = 256 

# prey parameters 
PREY_FORCE = 0.001
PREY_MOVEMENT_STEP = 150

# model parameters 
struct Parameters
    f_coh::Float64      # cohesion force 
    f_sep::Float64      # separation force 
    f_ali::Float64      # alignment force
    f_bou::Float64      # boundary force

    d_coh::Float64      # cohesion distance
    d_sep::Float64      # separation distance
    d_ali::Float64      # alignment distance 

    a_coh::Float64      # cohesion angle 
    a_sep::Float64      # separation angle 
    a_ali::Float64      # alignment angle
    
    v_min::Float64      # minimum velocity 
    v_max::Float64      # maximum velocity 
end

mutable struct Data 
    x::Vector{Float64}
    y::Vector{Float64}
    z::Vector{Float64} 
    vx::Vector{Float64}
    vy::Vector{Float64}
    vz::Vector{Float64}
    dv_coh::Array{Float64}
    dv_sep::Array{Float64}
    dv_ali::Array{Float64}
    dv_bou::Array{Float64}
    params::Parameters
end

####################
# main routines
function initialize(parameter_type)
    params = choose_params(parameter_type)

    randinit() = rand(Float64, SIZE) * 2.0 .- 1.0
    x = randinit()
    y = randinit()
    z = randinit()
    vx = randinit() * params.v_min 
    vy = randinit() * params.v_min 
    vz = randinit() * params.v_min
    dv_coh = Array{Float64}(undef, SIZE, 3) 
    dv_sep = Array{Float64}(undef, SIZE, 3) 
    dv_ali = Array{Float64}(undef, SIZE, 3) 
    dv_bou = Array{Float64}(undef, SIZE, 3) 

    prey = rand(Float64, 3) * 2.0 .- 1.0
    
    return Data(x, y, z, vx, vy, vz, dv_coh, dv_sep, dv_ali, dv_bou, params), prey
end

function update!(data, prey)
    for i = 1 : SIZE 
        dist = distances(data, i)
        ang = angles(data, i)

        # 各相互作用が働く個体のリスト
        coh_idx = [j for j = 1 : SIZE if j != i && dist[j] < data.params.d_coh && ang[j] < data.params.a_coh]
        sep_idx = [j for j = 1 : SIZE if j != i && dist[j] < data.params.d_sep && ang[j] < data.params.a_sep]
        ali_idx = [j for j = 1 : SIZE if j != i && dist[j] < data.params.d_ali && ang[j] < data.params.a_ali]
        
        # 相互作用
        data.dv_coh[i, 1] = data.params.f_coh * _average(data.x, coh_idx, data.x[i])
        data.dv_coh[i, 2] = data.params.f_coh * _average(data.y, coh_idx, data.y[i])
        data.dv_coh[i, 3] = data.params.f_coh * _average(data.z, coh_idx, data.z[i])
        data.dv_sep[i, 1] = -data.params.f_sep * _average(data.x, sep_idx, data.x[i]) * length(coh_idx)
        data.dv_sep[i, 2] = -data.params.f_sep * _average(data.y, sep_idx, data.y[i]) * length(sep_idx)
        data.dv_sep[i, 3] = -data.params.f_sep * _average(data.z, sep_idx, data.z[i]) * length(ali_idx)
        data.dv_ali[i, 1] = data.params.f_ali * _average(data.x, ali_idx, data.x[i])
        data.dv_ali[i, 2] = data.params.f_ali * _average(data.y, ali_idx, data.y[i])
        data.dv_ali[i, 3] = data.params.f_ali * _average(data.z, ali_idx, data.z[i])
        
        distance_center = sqrt(data.x[i]^2 + data.y[i]^2 + data.z[i]^2)
        if distance_center > 1.0 
            data.dv_bou[i, 1] = -data.params.f_bou * data.x[i] * (1.0 - 1.0 / distance_center)
            data.dv_bou[i, 2] = -data.params.f_bou * data.y[i] * (1.0 - 1.0 / distance_center)
            data.dv_bou[i, 3] = -data.params.f_bou * data.z[i] * (1.0 - 1.0 / distance_center)
        else
            data.dv_bou[i, 1] = 0.0
            data.dv_bou[i, 2] = 0.0 
            data.dv_bou[i, 3] = 0.0
        end
    end

    # update v
    data.vx += data.dv_coh[:, 1] + data.dv_sep[:, 1] + data.dv_ali[:, 1] + data.dv_bou[:, 1]
    data.vy += data.dv_coh[:, 2] + data.dv_sep[:, 2] + data.dv_ali[:, 2] + data.dv_bou[:, 2]
    data.vz += data.dv_coh[:, 3] + data.dv_sep[:, 3] + data.dv_ali[:, 3] + data.dv_bou[:, 3]

    # update v (prey term)
    prey_force!(data, prey)

    # limit check
    for i = 1 : SIZE 
        v_abs = sqrt(data.vx[i]^2 + data.vy[i]^2 + data.vz[i]^2)
        if v_abs < data.params.v_min
            data.vx[i] = data.params.v_min / v_abs * data.vx[i]
            data.vy[i] = data.params.v_min / v_abs * data.vy[i]
            data.vz[i] = data.params.v_min / v_abs * data.vz[i]
        elseif v_abs > data.params.v_max 
            data.vx[i] = data.params.v_max / v_abs * data.vx[i]
            data.vy[i] = data.params.v_max / v_abs * data.vy[i]
            data.vz[i] = data.params.v_max / v_abs * data.vz[i]
        end
    end

    # update x 
    data.x += data.vx 
    data.y += data.vy 
    data.z += data.vz 
end

function preymove(prey, step)
    if step % PREY_MOVEMENT_STEP == 0
        return rand(Float64, 3) * 2.0 .- 1.0
    else
        return prey
    end
end

function mkmp4(steps, parameter_type, filename)
    default(
        size=(1000, 1000), 
        xlims=(-2, 2), 
        ylims=(-2, 2),
        zlims=(-2, 2),
        xlabel="x",
        ylabel="y",
        zlabel="z",
        arrow=(:closed, 1.0),
        legend=:none,
        linewidth=1
    )
    anim = Animation()

    data, prey = initialize(parameter_type)
    for step = 1 : steps
        update!(data, prey)
        prey = preymove(prey, step)
        
        plt = quiver(data.x, data.y, data.z, quiver = (data.vx, data.vy, data.vz))
        plt = plot3d!(plt, [prey[1]], [prey[2]], [prey[3]], markershape=:circle, markercolor=:red, markersize=10)
        frame(anim, plt)
    end
    
    mp4(anim, "boids_with_prey_$(filename).mp4", fps=20)
end

####################
# subroutines 
# 個体 i 他の個体との距離
function distances(data, i)
    dist = Array{Float64}(undef, SIZE)
    for j = 1 : SIZE
        dist[j] = sqrt((data.x[i] - data.x[j])^2 + (data.y[i] - data.y[j])^2 + (data.z[i] - data.z[j])^2)
    end
    return dist
end

# 個体 i との相対座標と速度とのなす角   
function angles(data, i)
    δx = [data.x[j] - data.x[i] for j = 1 : SIZE]
    δy = [data.y[j] - data.y[i] for j = 1 : SIZE]
    δz = [data.z[j] - data.z[i] for j = 1 : SIZE]
    norm_vi = sqrt(data.vx[i]^2 + data.vy[i]^2 + data.vz[i]^2) 
    
    angle = Array{Float64}(undef, SIZE)
    for j = 1 : SIZE 
        norm_xj = sqrt(δx[j]^2 + δy[j]^2 + δz[j]^2)
        inner_product = data.vx[i] * δx[j] + data.vy[i] * δy[j] + data.vz[i] * δz[j]
        angle[j] = acos(inner_product / (norm_vi * norm_xj))
    end 
    
    return angle 
end


function prey_force!(data, prey)
    for i = 1 : SIZE
        dist² = (prey[1] - data.x[i])^2 + (prey[2] - data.y[i])^2 + (prey[3] - data.z[i])^2
        data.vx[i] += PREY_FORCE * (prey[1] - data.x[i]) / dist²
        data.vy[i] += PREY_FORCE * (prey[2] - data.y[i]) / dist²
        data.vz[i] += PREY_FORCE * (prey[3] - data.z[i]) / dist²
    end
end


function _average(list, idx, μ)
    n = length(idx)
    if n == 0 
        return 0.0
    else
        avr = 0.0
        for j in idx 
            avr += list[j] - μ
        end
        return avr / n 
    end
end

function choose_params(param_type)
    if param_type == :default 
        f_coh = 0.008
        f_sep = 0.4 
        f_ali = 0.06 
        f_bou = 0.001 
        d_coh = 0.5 
        d_sep = 0.05
        d_ali = 0.1 
        a_coh = π/2
        a_sep = π/2 
        a_ali = π/3 
        v_min = 0.005 
        v_max = 0.03
    elseif param_type == :swarm 
        f_coh = 0.2
        f_sep = 0.1 
        f_ali = 0.03 
        f_bou = 0.001 
        d_coh = 0.5 
        d_sep = 0.08
        d_ali = 0.1 
        a_coh = π/2
        a_sep = π/2 
        a_ali = π/3 
        v_min = 0.005 
        v_max = 0.03
    elseif param_type == :torus 
        f_coh = 0.005
        f_sep = 0.5
        f_ali = 0.02 
        f_bou = 0.001 
        d_coh = 0.8 
        d_sep = 0.03
        d_ali = 0.5
        a_coh = π/2
        a_sep = π/2 
        a_ali = π/2 
        v_min = 0.005 
        v_max = 0.03
    elseif param_type == :parallel_dynamic 
        f_coh = 0.008
        f_sep = 0.5 
        f_ali = 0.05 
        f_bou = 0.001 
        d_coh = 0.2 
        d_sep = 0.04
        d_ali = 0.3 
        a_coh = π/2
        a_sep = π/2 
        a_ali = π/2 
        v_min = 0.005 
        v_max = 0.03
    elseif param_type == :parallel_highly
        f_coh = 0.2
        f_sep = 0.5 
        f_ali = 0.01 
        f_bou = 0.001 
        d_coh = 0.8 
        d_sep = 0.05
        d_ali = 0.5 
        a_coh = π
        a_sep = π/2 
        a_ali = π/2 
        v_min = 0.005 
        v_max = 0.03
    end 
    return Parameters(f_coh, f_sep, f_ali, f_bou, d_coh, d_sep, d_ali, a_coh, a_sep, a_ali, v_min, v_max)
end
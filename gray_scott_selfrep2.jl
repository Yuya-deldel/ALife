using Plots

# 3 成分 Gray-Scatt model による自己複製モデル

# simulation parameters
const SPACE_GRID_SIZE = 200
const dx = 0.01 
const dt = 1

const VISUALIZATION_STEP = 16
const ENDTIME = 50000

# model parameters 
const Da = 2e-5
const Db = 1e-5
const Dc = 1e-6  
const r = 0.0347

function select_params(paramtype)
    if paramtype == :ikegami
        k_1 = 0.1
        k_2 = 0.7
        k_3 = 0.003 
    elseif paramtype == :original 
        k_1 = 0.2 
        k_2 = 0.8 
        k_3 = 0.005 
    end
    return k_1, k_2, k_3
end

const a_res_init = 1.02 
const a_res_end = 1.0 
const δa_res = (a_res_init - a_res_end) / 2000

# initialization
function initialize()
    a = ones(Float64, (SPACE_GRID_SIZE, SPACE_GRID_SIZE))
    b = zeros(Float64, (SPACE_GRID_SIZE, SPACE_GRID_SIZE))
    c = zeros(Float64, (SPACE_GRID_SIZE, SPACE_GRID_SIZE))

    # set initial pattern (square in center)
    a[101:110, 101:110] .= 0.45 .+ rand(10, 10) .* 0.1
    b[101:110, 101:110] .= 0.45 .+ rand(10, 10) .* 0.1 
    c[102:108, 113:119] .= 1.5 

    return a, b, c
end

function step(a, b, c, k_1, k_2, k_3, a_res)
    # Laplacian
    Δ_a = (circshift(a, (1, 0)) + circshift(a, (-1, 0)) + circshift(a, (0, 1)) + circshift(a, (0, -1)) - 4*a) ./ dx^2
    Δ_b = (circshift(b, (1, 0)) + circshift(b, (-1, 0)) + circshift(b, (0, 1)) + circshift(b, (0, -1)) - 4*b) ./ dx^2 
    Δ_c = (circshift(c, (1, 0)) + circshift(c, (-1, 0)) + circshift(c, (0, 1)) + circshift(c, (0, -1)) - 4*c) ./ dx^2 
    # 3 成分 Gray-Scott model
    for i = 1 : SPACE_GRID_SIZE, j = 1 : SPACE_GRID_SIZE
        a[i, j] += dt * (Da*Δ_a[i, j] - a[i, j]*b[i, j]^2 + r*(a_res - a[i, j])) 
        b[i, j] += dt * (Db*Δ_b[i, j] + a[i, j]*b[i, j]^2 - k_2*b[i, j]*c[i, j]^2 - k_1*b[i, j])
        c[i, j] += dt * (Dc*Δ_c[i, j] + k_2*b[i, j]*c[i, j]^2 - k_3*c[i, j])
    end
    a_res = max(a_res - δa_res, a_res_end)

    return a, b, c, a_res
end

function mkmp4(paramtype, filename)
    a, b, c = initialize()
    k_1, k_2, k_3 = select_params(paramtype)
    a_res = a_res_init

    anim = Animation()
    for i = 1 : ENDTIME 
        a, b, c, a_res = step(a, b, c, k_1, k_2, k_3, a_res)

        if i % VISUALIZATION_STEP == 0
            plt = heatmap((b + c), size=(400, 400), c=:devon, clims=(0.0, 2.0), showaxis=false)
            frame(anim, plt)
        end
    end 

    mp4(anim, "GrayScott_selfrep2_$(filename).mp4", fps=10)
end
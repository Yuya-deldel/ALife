using Plots

# simulation parameters
const SPACE_GRID_SIZE = 256
const SQUARE_SIZE = 20        # 初期パターン
const dx = 0.01 
const dt = 1.0

const VISUALIZATION_STEP = 50
const ENDTIME = 10000


# initialization
function initialize()
    u = ones(Float64, (SPACE_GRID_SIZE, SPACE_GRID_SIZE))
    v = zeros(Float64, (SPACE_GRID_SIZE, SPACE_GRID_SIZE))

    # set initial pattern (square in center)
    square_upper = SPACE_GRID_SIZE ÷ 2 - SQUARE_SIZE ÷ 2
    square_lower = SPACE_GRID_SIZE ÷ 2 + SQUARE_SIZE ÷ 2
    for i = square_upper : square_lower, j = square_upper : square_lower
        u[i, j] = 0.5
        v[i, j] = 0.25
    end 

    # induce small noizes 
    u += rand(Float64, (SPACE_GRID_SIZE, SPACE_GRID_SIZE)) .* 0.1 
    v += rand(Float64, (SPACE_GRID_SIZE, SPACE_GRID_SIZE)) .* 0.1 
    
    return u, v 
end

function step(u, v, Du, Dv, f, k)
    # Laplacian
    Δ_u = (circshift(u, (1, 0)) + circshift(u, (-1, 0)) + circshift(u, (0, 1)) + circshift(u, (0, -1)) - 4*u) ./ dx^2
    Δ_v = (circshift(v, (1, 0)) + circshift(v, (-1, 0)) + circshift(v, (0, 1)) + circshift(v, (0, -1)) - 4*v) ./ dx^2 
    # Gray_Scott model
    dudt = Du*Δ_u - u .* v .* v + f*(1.0 .- u)
    dvdt = Dv*Δ_v + u .* v .* v - (f+k)*v 

    u += dt * dudt
    v += dt * dvdt
    return u, v 
end

function mkmp4(Du, Dv, f, k, filename)
    u, v = initialize()

    anim = Animation()
    for i = 1 : ENDTIME 
        u, v = step(u, v, Du, Dv, f, k)

        if i % VISUALIZATION_STEP == 0
            plt = heatmap(u, size=(400, 400), c=:devon, clims=(0.0, 1.2), showaxis=false)
            frame(anim, plt)
        end
    end 

    mp4(anim, "GrayScott_$(filename)_f_$(f)_k_$(k).mp4", fps=10)
end
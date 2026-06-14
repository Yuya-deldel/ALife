using Plots

# 3 成分 Gray-Scatt model による自己複製モデル

# simulation parameters
const SPACE_GRID_SIZE = 256
const SQUARE_SIZE = 10        # 初期パターン
const dx = 1 
const dt = 0.5

const VISUALIZATION_STEP = 32
const ENDTIME = 100000

# model parameters 
const Da = 0.3 
const Db = 0.15 
const k = 0.0942
const k_p = 0.0002 
const w = 0.015 
const r = 0.032

# initialization
function initialize()
    a = ones(Float64, (SPACE_GRID_SIZE, SPACE_GRID_SIZE))
    b = zeros(Float64, (SPACE_GRID_SIZE, SPACE_GRID_SIZE))
    p = zeros(Float64, (SPACE_GRID_SIZE, SPACE_GRID_SIZE))

    # set initial pattern (square in center)
    square_upper = SPACE_GRID_SIZE ÷ 2 - SQUARE_SIZE ÷ 2
    square_lower = SPACE_GRID_SIZE ÷ 2 + SQUARE_SIZE ÷ 2
    for i = square_upper : square_lower, j = square_upper : square_lower
        a[i, j] = 0.0
        b[i, j] = 1.0
    end 

    # induce small noizes 
    a += rand(Float64, (SPACE_GRID_SIZE, SPACE_GRID_SIZE)) .* 0.1 
    b += rand(Float64, (SPACE_GRID_SIZE, SPACE_GRID_SIZE)) .* 0.1 
    p += rand(Float64, (SPACE_GRID_SIZE, SPACE_GRID_SIZE)) .* 0.1 
    
    return a, b, p
end

function step(a, b, p)
    # Laplacian
    Δ_a = (circshift(a, (1, 0)) + circshift(a, (-1, 0)) + circshift(a, (0, 1)) + circshift(a, (0, -1)) - 4*a) ./ dx^2
    Δ_b = (circshift(b, (1, 0)) + circshift(b, (-1, 0)) + circshift(b, (0, 1)) + circshift(b, (0, -1)) - 4*b) ./ dx^2 
    # 3 成分 Gray-Scott model
    for i = 1 : SPACE_GRID_SIZE, j = 1 : SPACE_GRID_SIZE
        a[i, j] += dt * (Da*Δ_a[i, j] - exp(-w*p[i, j])*a[i, j]*b[i, j]^2 + r*(1.0 - a[i, j])) 
        b[i, j] += dt * (Db*Δ_b[i, j] + exp(-w*p[i, j])*a[i, j]*b[i, j]^2 - k*b[i, j])
        p[i, j] += dt * (k*b[i, j] - k_p*p[i, j])
    end

    return a, b, p 
end

function mkmp4(filename)
    a, b, p = initialize()

    anim = Animation()
    for i = 1 : ENDTIME 
        a, b, p = step(a, b, p)

        if i % VISUALIZATION_STEP == 0
            plt = heatmap((b + p ./ 50.0), size=(400, 400), c=:devon, clims=(0.0, 1.2), showaxis=false)
            frame(anim, plt)
        end
    end 

    mp4(anim, "GrayScott_selfrep_$(filename).mp4", fps=10)
end
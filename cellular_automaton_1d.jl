using Plots 

# simulation parameters
const SPACE_SIZE = 600
const TIMESTEP = SPACE_SIZE

# init_type: :random, :onepixel
function initialize(init_type)
    state = zeros(Int, (TIMESTEP, SPACE_SIZE))
    
    if init_type == :random 
        state[1, :] = rand((0, 1), SPACE_SIZE)
    elseif init_type == :onepixel
        state[1, size(state, 2) ÷ 2] = 1
    end

    return state
end

# code: Wolfram's binary code: 0 ~ 255
function update(state, step, code)
    for i = 1 : SPACE_SIZE
        if i == 1
            left = state[step, SPACE_SIZE]
        else
            left = state[step, i-1]
        end
        center = state[step, i]
        if i == SPACE_SIZE
            right = state[step, 1]
        else
            right = state[step, i+1]
        end

        # update by Wolfram code
        binary = 4*left + 2*center + right 
        if (code >> binary) & 1 == 1
            state[step+1, i] = 1
        else
            state[step+1, i] = 0
        end
    end

    return state
end

function visualize(init_type, code)
    state = initialize(init_type)
    for step = 1 : TIMESTEP-1
        state = update(state, step, code)
    end

    heatmap(state, c=cgrad(:grays, rev=true), colorbar=:none)
end
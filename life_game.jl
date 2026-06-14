using Plots 

# simulation parameters
const WIDTH = 100
const HEIGHT = 100

function initialize()
    function th()
        x = rand()
        if x < 0.85
            return 0
        else 
            return 1
        end 
    end

    state = Array{UInt8}(undef, HEIGHT, WIDTH)
    for i = 1:HEIGHT, j = 1:WIDTH
        state[i, j] = UInt8(th())
    end 

    next = Array{UInt8}(undef, HEIGHT, WIDTH)
    return state, next
end

function _hidx(index, δ)
    if index == 1 && δ == -1
        return HEIGHT
    elseif index == HEIGHT && δ == 1
        return 1
    else 
        return index + δ
    end
end

function _widx(index, δ)
    if index == 1 && δ == -1
        return WIDTH
    elseif index == WIDTH && δ == 1
        return 1
    else 
        return index + δ
    end
end

function update(state, next)
    for i = 1 : HEIGHT, j = 1 : WIDTH
        nw = state[_hidx(i,-1), _widx(j,-1)]
        n = state[_hidx(i,-1), j]
        ne = state[_hidx(i,-1), _widx(j,1)]
        w = state[i, _widx(j,-1)]
        c = state[i, j]
        e = state[i, _widx(j,1)]
        sw = state[_hidx(i,1), _widx(j,-1)]
        s = state[_hidx(i,1), j]  
        se = state[_hidx(i,1), _widx(j,1)]

        # update by Conway's life game rule
        neighbor_cell_sum = nw + n + ne + w + e + sw + s + se 
        if c == 0 && neighbor_cell_sum == 3
            next[i, j] = 1
        elseif c == 1 && (neighbor_cell_sum == 2 | neighbor_cell_sum == 3)
            next[i, j] = 1
        else 
            next[i, j] = 0 
        end
    end 

    state = next 
    return state, next
end

function mkmp4(steps, filename)
    state, next = initialize()

    anim = Animation()
    for _ = 1 : steps 
        state, next = update(state, next)

        plt = heatmap(state, c=cgrad(:grays, rev=true), colorbar=:none)
        frame(anim, plt)
    end

    mp4(anim, "LifeGame_$(filename).mp4", fps=5)
end
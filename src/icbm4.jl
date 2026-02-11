# Define parameter struct (immutable)
struct ModelParams
    k1::Float64
    k2::Float64
    alpha::Float64
end

# Define state variables (mutable)
mutable struct ModelState
    C1::Float64 # kg C m-3
    C2::Float64 # kg C m-3
end

# Define the model struct
mutable struct Model
    params::ModelParams  # Immutable parameters
    state::ModelState    # Mutable state variables
end

# Functions to compute environmental modifier (fenv) based on temperature
function env_modifier(temperature::Float64)
    return 47.9 / (1 + exp((106 / (temperature + 18.3))))
end

function env_modifier(temperature::Float64, Q10::Float64=2.0, Tref::Float64=10.0)
    return Q10 ^ ((temperature - Tref) / 10)
end

# Time derivative function
function time_derivative(u, p, t)
    L, params, temperature = p
    k1, k2, alpha = params.k1, params.k2, params.alpha
    C1, C2 = u

    # Compute environmental factor (fenv) based on temperature
    fenv = env_modifier(temperature[t])

    # Modify rates by environmental factor
    k1 *= fenv
    k2 *= fenv

    # Compute derivatives
    dC1dt = L[t] - k1 * C1
    dC2dt = alpha * k1 * C1 - k2 * C2

    return dC1dt, dC2dt
end

# Forward Euler solver
function forward_euler!(model::Model, t::AbstractVector, L::AbstractVector, temperature::AbstractVector)
    # Time step (assumes uniform spacing in t)
    dt = t[2] - t[1]

    # Number of time steps
    n = length(t)

    # Initial conditions
    C1, C2 = model.state.C1, model.state.C2

    # Storage for results
    C = zeros(2, n)
    C[1, 1] = C1
    C[2, 1] = C2

    # Solve using Forward Euler
    for i in 2:n
        dC1dt, dC2dt = time_derivative([C1, C2], (L, model.params, temperature), i)
        C1 += dC1dt * dt
        C2 += dC2dt * dt

        # Store results
        C[1, i] = C1
        C[2, i] = C2
    end

    # Update the model state
    model.state.C1 = C1
    model.state.C2 = C2

    return C
end
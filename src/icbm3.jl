using DifferentialEquations

# Define parameter struct (immutable)
struct ModelParams
    k1::Float64
    k2::Float64
    alpha::Float64
end

# Define state variables (mutable)
mutable struct ModelState
    C1::Float64
    C2::Float64
end

# Define the model struct
mutable struct Model
    params::ModelParams  # Immutable parameters
    state::ModelState    # Mutable state variables
end

# Function to compute environmental modifier (fenv) based on temperature
function env_modifier(temperature::Float64)
    return 47.9 / (1 + exp((106 / (temperature + 18.3))))
end

# Define time derivatives with dynamic environmental factors
function time_derivative!(du, u, p, t)
    L, params, temperature = p
    k1, k2, alpha = params.k1, params.k2, params.alpha
    C1, C2 = u

    # Ensure the time `t` is properly rounded or cast to integer before accessing arrays
    t_idx = round(Int, t)  # Round `t` to the nearest integer to use as an index

    # Compute environmental factor (fenv) based on temperature
    k1 = k1 * env_modifier(temperature[t_idx])  # Use temperature at time t
    k2 = k2 * env_modifier(temperature[t_idx])

    # Compute the derivatives
    du[1] = L[t_idx] - k1 * C1  # Use litter input at time t
    du[2] = alpha * k1 * C1 - k2 * C2  # Use k1 and k2 modified by temperature
end

# Compute function with model and time-dependent environmental factors
function compute(model::Model, t::AbstractVector, L::AbstractVector, temperature::AbstractVector)

    # Initial conditions from the state
    u0 = [model.state.C1, model.state.C2]

    # Define the parameter tuple to be passed into the ODE solver
    params = (L, model.params, temperature)

    # Solve the differential equations
    prob = ODEProblem(time_derivative!, u0, (t[1], t[end]), params)
    sol = solve(prob, Tsit5(), saveat=t)

    # Update the state variables after computation
    model.state.C1 = sol[1, end]
    model.state.C2 = sol[2, end]

    # Return the solution array
    C = zeros(2, length(t))
    C[1, :] = sol[1, :]
    C[2, :] = sol[2, :]

    return C
end
# 1. Define structs to hold parameters and states (using typed fields instead of Dicts)
struct spara
    enable_peat_top::Bool
    enable_peat_middle::Bool
    enable_peat_bottom::Bool
    n::Int
    nLyrs::Int
    dz::Vector
    z::Vector
    bd_bottom::Vector
    bd_top::Vector
    sfc_specification::Int
end

# 2. Define initialization function for SPara struct
function initialize_parameters()
    # Default parameter values
    enable_peat_top = true
    enable_peat_middle = true
    enable_peat_bottom = true
    n = 5
    nLyrs = 3
    dz = [0.2, 0.3, 0.4]
    z = cumsum(dz) .- dz ./ 2
    bd_bottom = [0.9, 1.0, 1.1]
    bd_top = [0.8, 0.9, 1.0]
    sfc_specification = 2
    # Return an instance of SPara with these values
    return spara(enable_peat_top, enable_peat_middle, enable_peat_bottom, n, nLyrs, dz, z, bd_bottom, bd_top, sfc_specification)
end

struct States
    mass::Matrix{Float64}        # A matrix for the mass states
    temperature::Float64         # A scalar for the temperature state
    time::Float64                # A scalar for time
end

function initialize_states()
    # Define initial states
    mass = [100.0 100.0 100.0 100.0;  # Initial mass states
            100.0 100.0 100.0 100.0]
    temperature = 20.0  # Initial temperature
    time = 0.0          # Initial time
    return States(mass, temperature, time)
end

function get_rates()
    # Define initial states
    mass = [100.0 100.0 100.0 100.0;  # Initial mass states
            100.0 100.0 100.0 100.0]
    temperature = 20.0  # Initial temperature
    time = 0.0          # Initial time
    return States(mass, temperature, time)
end

# 3. Define a constructor for the model
struct Model
    params::Parameters
    states::States
    timestep::Float64
end

# Constructor for initializing the model
function Model()
    params = initialize_parameters()
    states = initialize_states()
    timestep = 0.1
    return Model(params, states, timestep)
end

# 4. Define the process function that updates the model state at each timestep
function decompose(model::Model)
    # Get the current state and parameters
    states = model.states
    params = model.params
    
    # Example process calculation, e.g., updating mass and temperature based on parameters
    t = states.temperature
    k1 = params.k1
    k2 = params.k2
    
    # Example update rules for mass and temperature
    updated_mass = states.mass[1,1] * (1 + k1 * t)
    updated_temperature = t + k2 * model.timestep
    
    # Update the state
    model.states.mass[1,1] = updated_mass
    model.states.temperature = updated_temperature
    model.states.time += model.timestep
    
    return model
end

# 5. Run the model for a given number of timesteps
function run_model(model::Model, num_steps::Int)
    for i in 1:num_steps
        model = process(model)
        println("Step $i: Time = ", model.states.time, ", Temperature = ", model.states.temperature, ", Mass = ", model.states.mass[1,1])
    end
end

# Example of running the model:
model = Model()  # Initialize model
run_model(model, 10)  # Run for 10 timesteps
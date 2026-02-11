using Interpolations

# Define params struct (immutable)
struct ModelInput
    T_air::Float64
    T_peat_top::Float64
    T_peat_middle::Float64
    T_peat_bottom::Float64
    ThetaN::Float64
    Airv_peat_top::Float64
    Airv_peat_middle::Float64
    Airv_peat_bottom::Float64
    H_w::Float64
end

# Define params struct (immutable)
mutable struct ModelParams
    C_modif::Float64
    C_in_peat::
end

# Define rates struct (mutable)
mutable struct ModelRates
    k1::Float64
    k2::Float64
    k3::Float64
    k4::Float64
    k5::Float64
    k6::Float64
    k7::Float64
    k8::Float64
    k9::Float64
end

# Define state variables (mutable)
mutable struct ModelState
    L0nw::Float64 # kg C m-3
    L0w::Float64
    Lnw::Float64
    Lw::Float64
    Fnw::Float64
    Fw::Float64
    H::Float64
    P1::Float64
    P2::Float64
    P3::Float64
end

# Define a struct to hold the temperature functions
struct TemperatureFunctions
    t2::LinearInterpolation{Float64, Float64, Vector{Float64}, Vector{Float64}}
    t3::LinearInterpolation{Float64, Float64, Vector{Float64}, Vector{Float64}}
    t4::LinearInterpolation{Float64, Float64, Vector{Float64}, Vector{Float64}}
    t5::LinearInterpolation{Float64, Float64, Vector{Float64}, Vector{Float64}}
    t6::LinearInterpolation{Float64, Float64, Vector{Float64}, Vector{Float64}}
end

# Define the model struct
mutable struct Model
    params::ModelParams     # Immutable parameters
    rates::ModelRates       # Immutable parameters
    state::ModelState       # Mutable state variables
end

# Functions to compute environmental modifier (fenv) based on temperature
function env_modifier(temperature::Float64, Q10::Float64=2.0, Tref::Float64=10.0)
    return Q10 ^ ((temperature - Tref) / 10)
end

# Constructor function to create instances of TemperatureFunctions
function TemperatureFunctions()
    t2 = LinearInterpolation([-40.0, -5.0, -1.0, 25.0, 35.0, 60.0], 
                              [0.0, 0.0, 0.2, 1.53, 1.53, 0.0])
    t3 = LinearInterpolation([-40.0, -3.0, 0.0, 7.0, 60.0], 
                              [0.0, 0.0, 1.3, 1.3, 0.0])
    t4 = LinearInterpolation([-40.0, -5.0, 1.0, 20.0, 40.0, 80.0], 
                              [0.0, 0.0, 0.2, 1.0, 1.0, 0.0])
    t5 = LinearInterpolation([-40.0, -5.0, 1.0, 13.0, 25.0, 50.0], 
                              [0.0, 0.0, 0.2, 1.0, 1.0, 0.0])
    t6 = LinearInterpolation([-40.0, -5.0, 1.0, 27.5, 35.0, 60.0], 
                              [0.0, 0.0, 0.2, 1.95, 1.95, 0.0])
    return TemperatureFunctions(t2, t3, t4, t5, t6)
end


function get_rates(tair::Float64, tp_top::Float64, tp_middle::Float64, tp_bottom::Float64, 
                    wn::Float64, peat_w1::Float64, peat_w2::Float64, peat_w3::Float64, 
                    H_w::Float64, pH::Float64, ash::Float64, nitrogen::Float64, phi1236::Function, 
                    phi4::Function, phi5::Function, t2::Function, t3::Function, t4::Function, t5::Function,
                    t6::Function, t7::Function,
                    enable_peattop::Bool=true, enable_peatmiddle::Bool=true, enable_peatbottom::Bool=true)

    # Calculate nu based on pH
    nu = clamp(0.701 * pH - 1.6018 - 0.038 * pH^2, 0.0, 1.0)

    # Create an instance
    temp_funcs = TemperatureFunctions()

    # Use temp functions
    t2 = temp_funcs.t2(tair)
    t3 = temp_funcs.t3(tair)
    t4 = temp_funcs.t4(tair)
    t5 = temp_funcs.t5(tair)
    t6 = temp_funcs.t6(tair)
    t7 = temp_funcs.t7(tair)

    # Adjusted decomposition rates
    k1 = (0.002 + 0.00009 * ash + 0.003 * nitrogen) * min(0.1754 * exp(0.0871 * tair), 1.0) * phi1236(wn) * nu
    k2 = clamp((0.00114 - 0.00028 * nitrogen) * t2(tair) * phi1236(wn) * nu, 0.0, 1.0)
    k3 = clamp((0.04 - 0.003 * nitrogen) * t3(tair) * phi1236(wn), 0.0, 1.0)
    k4 = 0.005 * nitrogen * t4(tair) * phi4(wn)
    k5 = 0.007 * t5(tair) * phi5(wn)

    # Modified decomposition rates for peat
    k6 = 0.0006 * t6(tp_top) * phi1236(wn)
    k7 = 0.00045 * t7(tp_top) * peat_w1 * enable_peattop
    k8 = 0.0001 * t7(tp_middle) * peat_w2 * enable_peatmiddle
    k9 = 0.0001 * t7(tp_bottom) * peat_w3 * enable_peatbottom * 0.1

    return k1, k2, k3, k4, k5, k6, k7, k8, k9
end


function decompose(k1, k2, k3, k4, k5, k6, k7, k8, k9, M)
    """
    Main matrix contains 11 storages 
    0 - L0L input of leaf and fine root litter
    1 - L0W input of branch and coarse root, i.e. woody litter
    2 - LL storage of leaf litter
    3 - LW storage of woody litter
    4 - FL storage of leaf F material
    5 - FW storage of woody F material 
    6 - H storage of humus material from 4 and 5
    7 - P1 storage of peat; depth 0-30 cm
    8 - P2 storage of peat; depth 30-60 cm
    9 - P3 storage of peat; depth 60 - bottom cm
    10 - Out cumulative output of mass
    """

    # Define parameters
    const FRACT = 1.05

    # Diagonal array
    diagonal_shape = (11, 11)  # Square matrix dimensions
    kmat = zeros(Float64, diagonal_shape)

    # Fill diagonal elements
    kmat[3, 3] = 1 - (FRACT * k1 + k3)
    kmat[4, 4] = 1 - (FRACT * k1 * mu_k1 + k3 * mu_k3)
    kmat[5, 5] = 1 - (FRACT * k2 + k4 + k5)
    kmat[6, 6] = 1 - (FRACT * k2 * mu_k2 + k4 + k5)
    kmat[7, 7] = 1 - (FRACT * k6)
    kmat[8, 8] = 1 - (FRACT * k7)
    kmat[9, 9] = 1 - (FRACT * k8)
    kmat[10, 10] = 1 - (FRACT * k9)
    kmat[11, 11] = 1

    # Fill 1st subdiagonal
    kmat[7, 6] = k4 + k5       # to H from FW
    kmat[11, 10] = FRACT * k9  # to Out from P3

    # Fill 2nd subdiagonal
    kmat[3, 1] = 1             # to LL from L0L
    kmat[4, 2] = 1             # to LW from L0W
    kmat[5, 3] = k3            # to FL from LL
    kmat[6, 4] = k3 * mu_k3    # to FW from LW
    kmat[7, 5] = k4 + k5       # to H from FL
    kmat[11, 9] = FRACT * k8  # to Out from P2

    # Fill 3rd subdiagonal (only to Out)
    kmat[11, 8] = FRACT * k7  # to Out from P1

    # Fill 4th subdiagonal
    kmat[11, 7] = FRACT * k6  # to Out from H

    # Fill 5th subdiagonal
    kmat[11, 6] = FRACT * k2 * mu_k2  # to Out from FW

    # Fill 6th subdiagonal
    kmat[11, 5] = FRACT * k2  # to Out from FL

    # Fill 7th subdiagonal
    kmat[11, 4] = FRACT * k1 * mu_k1  # to Out from LW

    # Fill 8th subdiagonal
    kmat[11, 3] = FRACT * k1  # to Out from LL

    # Apply the matrix to `M`
    M_tmp = vec(M)
    M_tmp = kmat * M_tmp
    M = reshape(M_tmp, x, y, 11)
end

function photoacclim(T::Float64, X::Float64, phenopara::Dict{String, Float64})
    """
    Computes new stage of temperature acclimation and phenology modifier.
    Based on Peltoniemi et al. 2015 Bor.Env.Res.
    
    INPUT:
        T - daily mean air temperature (degC)
        X - current acclimation state
        phenopara - parameters for phenology as a dictionary with keys:
            'tau' - time constant for acclimation
            'xo' - threshold for acclimation
            'smax' - maximum acclimation response
            'fmin' - minimum phenology modifier
    
    OUTPUT:
        fPheno - phenology modifier [0...1]
        updated_X - updated acclimation state
    """
    # Update acclimation state
    tau = phenopara["tau"]
    updated_X = X + 1.0 / tau * (T - X)  # degC

    # Compute phenology modifier
    S = max(updated_X - phenopara["xo"], 0.0)
    fPheno = max(phenopara["fmin"], min(S / phenopara["smax"], 1.0))

    return fPheno, updated_X
end
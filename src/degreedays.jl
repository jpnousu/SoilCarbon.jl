mutable struct DegreeDays
    DDsum::Float64  # Degree-day sum
    T0::Float64     # Threshold temperature (default: 5.0)

    function DegreeDays(T0::Float64 = 5.0)
        new(0.0, T0)
    end
end

function degreedays!(dd::DegreeDays, T::Float64, doy::Int)
    """
    Updates the degree-day sum stored in a DegreeDays struct.
    
    INPUT:
        dd  - DegreeDays struct (mutable, holds DDsum and T0)
        T   - daily mean temperature (degC)
        doy - day of year (1...366, integer)
    
    OUTPUT:
        Updates the DDsum field in the DegreeDays struct.
    """
    # Update degree-day sum
    dd.DDsum += max(0.0, T - dd.T0)

    # Reset at the beginning of the year
    if doy == 1
        dd.DDsum = 0.0
    end
end
function degreedays(T::Float64, doy::Int, DDsum::Float64, T0::Float64)
    DDsum += max(0.0, T - T0)
    if doy == 1
        DDsum = 0.0
    end
    return DDsum
end
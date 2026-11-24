using JuMP, InfiniteOpt

abstract type complement_formulation end
struct fully_relaxed      <: complement_formulation end
struct native             <: complement_formulation end
struct indicator          <: complement_formulation end
struct hybrid             <: complement_formulation 
    formulations::Vector{Pair{Function, complement_formulation}}
end
mutable struct scholtes           <: complement_formulation 
     ϵ::Float64
end
mutable struct lin_fukushima      <: complement_formulation 
    ϵ::Float64
end
mutable struct fischer_burmeister <: complement_formulation 
    ϵ::Float64
end

abstract type battery_model_relaxation end
struct exact             <: battery_model_relaxation end
struct simple_lp         <: battery_model_relaxation end
struct nazir_almassalkhi <: battery_model_relaxation end
struct extn_lp           <: battery_model_relaxation end
struct to_lp             <: battery_model_relaxation end

# TODO: complement_formulation struct should include potential relaxation variable

struct FormulationSettings
    battery_model_relaxation::battery_model_relaxation
    complements::complement_formulation
end

# Default domain restriction: all timesteps included
function complement!(model::InfiniteModel, xpos, xneg, formulation_settings::FormulationSettings; data = nothing, pred = x -> true)
    complement!(model::InfiniteModel, xpos, xneg, formulation_settings.complements; data = data, pred = pred)
end

function complement!(model::InfiniteModel, xpos, xneg, formulation::complement_formulation; data = nothing, pred = x -> true)
    t = model[:t]
    restriction = DomainRestriction(pred, t)

    complement!(model, xpos, xneg, restriction, formulation; data = data)
end

function complement!(model::InfiniteModel, xpos, xneg, restriction::DomainRestriction, complement_formulation::hybrid; data = nothing)
    ts = supports(model[:t])

    # We expect pred to be a predicate function, taking the problem data and a timestep and returning a bool value
    for (pred, form) in complement_formulation.formulations
        complement!(model, xpos, xneg, form; data = data, pred = t -> pred(data, t))
    end
end

function complement!(model::InfiniteModel, xpos, xneg, restriction::DomainRestriction, complement_formulation::fully_relaxed; data = nothing)
end

function complement!(model::InfiniteModel, xpos, xneg, restriction::DomainRestriction, complement_formulation::native; data = nothing)
    return @constraint(model, xpos ⟂ xneg, restriction)
end

function complement!(model::InfiniteModel, xpos, xneg, restriction::DomainRestriction, complement_formulation::scholtes; data = nothing)
    ϵ = complement_formulation.ϵ

    @constraint(model, xpos * xneg <= ϵ, restriction)
end

function complement!(model::InfiniteModel, xpos, xneg, restriction::DomainRestriction, complement_formulation::lin_fukushima; data = nothing)
    # lower and upper bounds not needed!
    delete_lower_bound(xpos)
    delete_lower_bound(xneg)

    ϵ = complement_formulation.ϵ

    @constraint(model, xpos * xneg <= relaxation^2)
    @constraint(model, (xpos + ϵ) * (xneg + ϵ) >= relaxation^2, restriction)
end

function complement!(model::InfiniteModel, xpos, xneg, restriction::DomainRestriction, complement_formulation::fischer_burmeister; data = nothing)
    ϵ = complement_formulation.ϵ
    @constraint(model, xpos + xneg - (xpos^2 + xneg^2 + ϵ)^(1/2) == 0, restriction)
end

function battery_model!(model::InfiniteModel, battery_model_relaxation::exact, genInfo::Generic)
end

function battery_model!(model::InfiniteModel, battery_model_relaxation::simple_lp, genInfo::Generic)
end

function battery_model!(model::InfiniteModel, battery_model_relaxation::nazir_almassalkhi, genInfo::Generic)
    # parameters
    # @unpack PowerLim, vLim, Np, Ns, ηC = genInfo
    # imax     =1e3*PbessMax/Np/Ns/vLim[1]

    # # variables
    # ibess⁻   = model[:ibess⁻]
    # ibess⁺   = model[:ibess⁺]

    # # parameters
    # PbessMax = upper_bound(PbessPos)
    # PbessMin = upper_bound(PbessNeg)
    # Pmax = max(PbessMax, PbessMin)

    # @constraint(model, ibess, ibess⁺ - ibess⁻)
    # @constraint(model, ibess⁺ - ibess⁻ <= Pmax)
end

function battery_model!(model::InfiniteModel, battery_model_relaxation::extn_lp, genInfo::Generic)
    t=model[:t];
    Δt=Float64(supports(t)[2]-supports(t)[1])

    # variables
    PbessPos = model[:PbessPos]
    PbessNeg = model[:PbessNeg]
    ibess⁻   = model[:ibess⁻]
    ibess⁺   = model[:ibess⁺]
    Qbess    = model[:Qbess]
    SoCbess  = model[:SoCbess]
    
    # Extract data
    @unpack PowerLim, SoCLim, initQ, SoHQ, η = genInfo
    PbessMax = PowerLim[2]; # Max power [kW]
    PbessMin = PowerLim[1]; # Min power [kW]
    SoCbessMin = SoCLim[1]; # Min State of Charge [p.u.]
    SoCbessMax = SoCLim[2]; # Max State of Charge [p.u.]
    Qbess0 = initQ*SoHQ;    # Intial capacity [Ah]

    # 2e
    for (t_minus_one, t) in zip(supports(t)[1:end-1], supports(t)[2:end])
        @constraint(model, ibess⁻(t) * Δt * (1/3600) <= (Qbess(t) * SoCbessMax - Qbess0 * SoCbess(t_minus_one))/η)
    end
    
    # 2f
    for (t_minus_one, t) in zip(supports(t)[1:end-1], supports(t)[2:end])
        @constraint(model, ibess⁺(t) * Δt * (1/3600) <= Qbess0 * SoCbess(t_minus_one) - Qbess(t) * SoCbessMin)
    end

    # 1g
    @constraint(model, PbessPos <= (PbessMax - (PbessMax/PbessMin)) * PbessNeg)

    # println(model)
    # throw("STOPPED")
end

function battery_model!(model::InfiniteModel, battery_model_relaxation::to_lp, genInfo::Generic)
    t=model[:t];
    Δt=Float64(supports(t)[2]-supports(t)[1])

    # variables
    PbessPos = model[:PbessPos]
    PbessNeg = model[:PbessNeg]
    ibess⁻   = model[:ibess⁻]
    ibess⁺   = model[:ibess⁺]
    Qbess    = model[:Qbess]
    SoCbess  = model[:SoCbess]

    @variable(model, 0 <= δₚ <= 1, Infinite(t))
    
    # Extract data
    @unpack PowerLim, SoCLim, initQ, SoHQ = genInfo
    PbessMax = PowerLim[2]; # Max power [kW]
    PbessMin = PowerLim[1]; # Min power [kW]
    SoCbessMin = SoCLim[1]; # Min State of Charge [p.u.]
    SoCbessMax = SoCLim[2]; # Max State of Charge [p.u.]
    Qbess0 = initQ*SoHQ*3600;    # Intial capacity in As

    # # 4a
    for (t_minus_one, t) in zip(supports(t)[1:end-1], supports(t)[2:end])
        @constraint(model, SoCbess(t_minus_one) * Qbess0 >= SoCbessMin * Qbess0 + ibess⁺(t) * Δt)
    end
    
    # 4b
    for (t_minus_one, t) in zip(supports(t)[1:end-1], supports(t)[2:end])
        @constraint(model, SoCbess(t_minus_one) * Qbess0 <= SoCbessMax * Qbess0 - ibess⁻(t) * Δt)
    end

    # 1c
    @constraint(model, PbessNeg <= -PbessMin * δₚ)
    # 1d
    @constraint(model, PbessPos <= PbessMax *(1 - δₚ))
    # println(model)
    # throw("STOPPED")
end

# function complement!(model::InfiniteModel, xpos, xneg, t, complement_formulation::indicator)
#     # create
#     xpos_indicator = @variable(model, Infinite(t), base_name=name(xpos)*"_indicator", binary=true)
#     xneg_indicator = @variable(model, Infinite(t), base_name=name(xneg)*"_indicator", binary=true)

#     @constraint(model, xpos_indicator + xneg_indicator = 0)
#     @constraint(model, xneg_indicator * xpos = 0)
#     @constraint(model, xpos_indicator * xneg = 0)

#     @constraint(model, xpos * xneg <= epsilon)
# end
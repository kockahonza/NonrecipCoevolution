module V1

using Random

using Makie
using ColorSchemes
using Colors
using EnumX

function make_full_J(N1, N2;
    J1=nothing,
    J2=nothing,
    J12=nothing,
    J21=nothing,
)
    if isnothing(J1)
        J1 = zeros(N1, N1)
    end
    if isnothing(J2)
        J2 = zeros(N2, N2)
    end
    if isnothing(J12)
        J12 = zeros(N1, N2)
    end
    if isnothing(J21)
        J21 = zeros(N2, N1)
    end
    [J1 J12; J21 J2]
end
export make_full_J

function calc_fitness(h, J, s)
    ss = 0.0
    @inbounds for i in 1:length(h)
        ss += h[i] * s[i]
        for j in 1:length(h)
            ss += s[i] * J[i, j] * s[j]
        end
    end
    ss
end
export calc_fitness

@enumx SingleStepOutcome A1 R1 A2 R2 None
export SingleStepOutcome
function ssoutcome_to_color1(sso)
    if sso == SingleStepOutcome.A1
        ColorSchemes.Blues[end-3]
    elseif sso == SingleStepOutcome.A2
        ColorSchemes.Reds[end-3]
    elseif sso == SingleStepOutcome.R1
        ColorSchemes.Blues[end-3]
        ColorSchemes.Greys[1]
        RGBA(1.0, 1.0, 1.0, 0.0)
    elseif sso == SingleStepOutcome.R2
        ColorSchemes.Reds[end-3]
        ColorSchemes.Greys[1]
        RGBA(1.0, 1.0, 1.0, 0.0)
    else
        RGBA(0.0, 0.0, 0.0, 1.0)
    end
end
export ssoutcome_to_color1

"""
Keeping things simple - we're doing iterations and in each iteration there will be
one mutation, either on s1 or s2, with possibly unequal probabilities of these.
There is no proper time. Here s1 is mutated towards maximizing fitness and s2 towards
minimizing it.
"""
function do_metro_run1(h, J, s1, s2, T, iterations;
    pm1=0.5,
    seed=42,
)
    N1 = length(s1)
    N2 = length(s2)
    N = N1 + N2
    @assert size(h) == (N1 + N2,)
    @assert size(J) == (N1 + N2, N1 + N2)
    @assert all(in((-1, 1)), s1)
    @assert all(in((-1, 1)), s2)

    rng = Xoshiro(seed)

    s = [s1; s2]
    F0 = calc_fitness(h, J, s)

    states = Matrix{Int}(undef, length(s), iterations + 1)
    states[:, 1] .= s
    Fs = Vector{Float64}(undef, iterations + 1)
    Fs[1] = F0
    stepoutcomes = Vector{SingleStepOutcome.T}(undef, iterations + 1)
    stepoutcomes[1] = SingleStepOutcome.None

    for i in 2:(iterations+1)
        s = @view states[:, i]
        s .= @view states[:, i-1]

        mut1 = rand(rng) < pm1
        mut_i, mut_sign = if mut1
            rand(rng, 1:N1), +1.0
        else
            rand(rng, (N1+1):N), -1.0
        end

        s[mut_i] *= -1
        F = calc_fitness(h, J, s)

        prob_accepting = exp(mut_sign * (F - Fs[i-1]) / T)
        if (prob_accepting < 1.0) && rand(rng) > prob_accepting # reject mutation
            s[mut_i] *= -1
            F = Fs[i-1]
            stepoutcomes[i] = if mut1
                SingleStepOutcome.R1
            else
                SingleStepOutcome.R2
            end
        else
            stepoutcomes[i] = if mut1
                SingleStepOutcome.A1
            else
                SingleStepOutcome.A2
            end
        end

        Fs[i] = F
    end

    (;
        states, Fs, stepoutcomes,       # results
        h, J, s0=s, N1, N2, T, pm1,     # more physicsy params
        seed, iterations,               # technical params
    )
end
export do_metro_run1

function plot_metro_results1!(place, run_results; indices=nothing)
    states = run_results.states
    Fs = run_results.Fs
    stepoutcomes = run_results.stepoutcomes

    if !isnothing(indices)
        indices = map(indices) do i
            if i > 0
                i
            else
                length(stepoutcomes) + 1 + i
            end
        end

        indices = indices[1]:indices[2]
        states = states[:, indices]
        Fs = Fs[indices]
        stepoutcomes = stepoutcomes[indices]
    end

    out_ax = Axis(place[1, 1]; ylabel="Step")
    kym_ax = Axis(place[2, 1]; ylabel="Kymograph")
    fit_ax = Axis(place[3, 1]; ylabel="Fitness")

    linkxaxes!(out_ax, fit_ax)
    linkxaxes!(kym_ax, fit_ax)

    hidexdecorations!(out_ax)
    hideydecorations!(out_ax; label=false)
    hidexdecorations!(kym_ax)

    lalp = length(stepoutcomes)
    out_hm = heatmap!(
        out_ax,
        reshape(ssoutcome_to_color1.(stepoutcomes), (lalp, 1));
        # colormap=:tab10, colorrange=(0, 4)
    )

    hm = heatmap!(kym_ax, states')
    hlines!(kym_ax, [run_results.N1]; color=:red)

    fls = lines!(fit_ax, Fs)

    rowsize!(place, 1, Relative(0.1))
    rowgap!(place, 6)

    xlims!(fit_ax, (1, length(Fs)))

    (kym_ax, fit_ax), (hm, fls)
end
function plot_metro_results1(args...; kwargs...)
    fig = Figure()
    ax, rest = plot_metro_results1!(GridLayout(fig[1, 1]), args...; kwargs...)
    fig
end
export plot_metro_results1!, plot_metro_results1

end

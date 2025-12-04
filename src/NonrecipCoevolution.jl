module NonrecipCoevolution

projectdir(args...) = abspath(joinpath(pkgdir(ReceptorLigand), args...))
scriptsdir(args...) = joinpath(projectdir(), "scripts", args...)
datadir(args...) = joinpath(projectdir(), "data", args...)
plotsdir(args...) = joinpath(projectdir(), "plots", args...)
export projectdir, scriptsdir, datadir, plotsdir

include("./V1.jl")

end # module ReceptorLigand

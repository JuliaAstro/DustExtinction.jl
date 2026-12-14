```@setup plotting
using DustExtinction, CairoMakie
using DustExtinction: ExtinctionLaw
include("./plotting.jl")
```

# [Dust Maps](@id maps)

## Usage

```@meta
DocTestSetup = quote
    using DustExtinction, Random
    Random.seed!(1)
end
```

```jldoctest
julia> dustmap = SFD98Map();

julia> dustmap(0, 2)
0.020303287464050277

julia> l = range(-π, π, length=5)
-3.141592653589793:1.5707963267948966:3.141592653589793

julia> b = range(-π/2, π/2, length=5)
-1.5707963267948966:0.7853981633974483:1.5707963267948966

julia> [dustmap(l[i], b[j]) for i in 1:length(l), j in 1:length(b)]
5×5 Matrix{Float64}:
 0.0159853  0.105782    1.40486  0.0158918  0.0119615
 0.0159853  0.0268289   3.47788  0.0654852  0.0119615
 0.0159853  0.0343457  99.6976   0.103875   0.0119615
 0.0159853  0.0432165   2.60569  0.0178195  0.0119615
 0.0159853  0.105782    1.40486  0.0158918  0.0119615

```

```@example plotting
dplot() # hide
```

## Advanced Usage

Our dust maps also have native support for `Unitful.jl`, `DynamicQuantities.jl`, `Measurements.jl`, and `SkyCoords.jl`. Unit support is loaded automatically as a package extension once `Unitful.jl` and `UnitfulAstro.jl`, or `DynamicQuantities.jl`, are loaded.

```jldoctest
julia> using Measurements, Unitful, UnitfulAstro

julia> using SkyCoords: GalCoords

julia> using Unitful: °

julia> l = 45°; b = 0°;

julia> dustmap = SFD98Map();

julia> dustmap(l, b)
6.4290331211742355 mag

julia> l = l ± 0.1°; b = b ± 0.3°;

julia> dustmap(l, b)
6.4 ± 5.7 mag

julia> dustmap(GalCoords(l, b))
6.4 ± 5.7
```

## Available Dust Maps

```@docs
SFD98Map
CSFDMap
```

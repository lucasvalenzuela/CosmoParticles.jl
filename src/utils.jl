"""
    get_dims(projection::Symbol)
    get_dims(dims::AbstractArray)

Returns the 2D dimensions of the passed projection, or the dimensions themselves.

The following dimensions are returned:
- `[1, 3]`: `:edgeon` or `:xz`
- `[2, 3]`: `:sideon` or `:yz`
- `[1, 2]`: `:faceon` or `:xy`
- `[2, 1]`: `:yx`
- `[3, 1]`: `:zx`
- `[3, 2]`: `:zy`

# Examples
```jldoctest
julia> CosmoParticles.get_dims(:edgeon)
2-element Vector{Int64}:
 1
 3

julia> CosmoParticles.get_dims([2, 3])
2-element Vector{Int64}:
 2
 3
```
"""
function get_dims(projection::Symbol)
    if projection === :edgeon || projection === :xz
        return [1, 3]
    elseif projection === :sideon || projection === :yz
        return [2, 3]
    elseif projection === :faceon || projection === :xy
        return [1, 2]
    elseif projection === :yx
        return [2, 1]
    elseif projection === :zx
        return [3, 1]
    elseif projection === :zy
        return [3, 2]
    else
        throw(
            ArgumentError(
                "The projection `:$projection` is not valid. Please use `:edgeon`, `:sideon`, `:faceon`, `:xy`, `:yx`, `:xz`, `:zx`, `:yz`, or `:zy`.",
            ),
        )
    end
end
get_dims(dims) = dims

"""
    get_losdim(projection::Symbol)
    get_losdim(dims::AbstractArray)

Returns the 1D line-of-sight dimension of the passed projection, or of the passed 2D dimensions.

The following dimensions are returned:
- `2`: `:edgeon` or `:xz` or `:zx` or `[1, 3]`
- `1`: `:sideon` or `:yz` or `:zy` or `[2, 3]`
- `3`: `:faceon` or `:xy` or `:yx` or `[1, 2]`

# Examples
```jldoctest
julia> CosmoParticles.get_losdim(:edgeon)
2

julia> CosmoParticles.get_losdim([1, 2])
3
```
"""
function get_losdim(projection::Symbol)
    if projection === :edgeon || projection === :xz || projection === :zx
        return 2
    elseif projection === :sideon || projection === :yz || projection === :zy
        return 1
    elseif projection === :faceon || projection === :xy || projection === :yx
        return 3
    else
        throw(
            ArgumentError(
                "The projection `:$projection` is not valid. Please use `:edgeon`, `:sideon`, `:faceon`, `:xy`, `:yx`, `:xz`, `:zx`, `:yz`, or `:zy`.",
            ),
        )
    end
end
get_losdim(dims) = setdiff(1:3, dims)[1]



"""
    CosmoParticles._applyind(a, ind::Union{AbstractVector,Colon})

Apply indices or mask to a `Vector` or `Matrix`.

The following indexing is applied:
- `a::Vector`: `a[ind]` is returned.
- `a::Matrix`: `a[:, ind]` is returned.
"""
_applyind(a::AbstractVector, ind::Union{AbstractVector,Colon}) = a[ind]
_applyind(a::AbstractMatrix, ind::Union{AbstractVector,Colon}) = a[:, ind]
_applyind(a::ApplyVector{<:Any,F}, mask::AbstractVector{Bool}) where {F<:Union{typeof(hcat),typeof(vcat)}} =
    a[mask]
_applyind(a::ApplyMatrix{<:Any,F}, mask::AbstractVector{Bool}) where {F<:Union{typeof(hcat),typeof(vcat)}} =
    a[:, mask]

function _applyind(a::ApplyVector{<:Any,F}, ind::AbstractVector) where {F<:Union{typeof(hcat),typeof(vcat)}}
    checkbounds(a, ind)
    anew = similar(a, length(ind))
    @inbounds for (i, indi) in enumerate(ind)
        anew[i] = a[indi]
    end
    return anew
end

function _applyind(a::ApplyMatrix{<:Any,F}, ind::AbstractVector) where {F<:Union{typeof(hcat),typeof(vcat)}}
    Base.require_one_based_indexing(a)
    checkbounds(a, :, ind)
    n = size(a, 1)
    anew = similar(a, n, length(ind))
    @inbounds for (i, indi) in enumerate(ind)
        for j in 1:n
            anew[j, i] = a[j, indi]
        end
    end
    return anew
end

"""
    CosmoParticles.applyind!(p::AbstractParticles, ind::Union{AbstractVector,Colon})

In-place application of indices or mask to all particle properties.

# Examples
```jldoctest
julia> p = Particles(:dm, :mass => [1.0, 2.0, 3.0]);

julia> CosmoParticles.applyind!(p, [true, false, true]);

julia> p[:mass]
2-element Vector{Float64}:
 1.0
 3.0
```
"""
function applyind!(p::AbstractParticles, ind::Union{AbstractVector,Colon})
    Threads.@threads for key in keys(p) |> collect # collect used for compatibility with threads
        _setprop!(p, key, _applyind(p[key], ind))
    end

    return p
end

"""
    CosmoParticles.applyind(p::AbstractParticles, ind::Union{AbstractVector,Colon}; affect=keys(p))

Create new particles with the given indices or mask applied to all particle properties.

This can also be called by the simple syntax `p[ind]`.
If the keyword argument `affect` is a vector of `Symbol`s, only those properties are indexed into and
added to the newly created particles object.

# Examples
```jldoctest
julia> p = Particles(:dm, :mass => [1.0, 2.0, 3.0]);

julia> CosmoParticles.applyind(p, [1, 3])[:mass]
2-element Vector{Float64}:
 1.0
 3.0
```
"""
function applyind(p::AbstractParticles, ind::Union{AbstractVector,Colon}; affect=keys(p))
    affected_keys = intersect(affect, keys(p)) |> collect # collect used for compatibility with threads

    # preallocate particles (to avoid threading issues)
    pnew = empty(p)
    for key in affected_keys
        key::Symbol # the element type of `affect` is not known
        pnew[key] = p[key]
    end

    Threads.@threads for key in affected_keys
        _setprop!(pnew, key, _applyind(p[key], ind))
    end

    return pnew
end




"""
    CosmoParticles._removeind(a, ind::AbstractVector)

Remove indices of a `Vector` or `Matrix`.

The vector `ind` has to contain unique and sorted indices: `sort!(unique!(ind))`.
Additionally, all elements in `ind` have to be valid indices in `a`.

The following indexing is applied:
- `a::Vector`: `a[Not(ind)]` is returned.
- `a::Matrix`: `a[:, Not(ind)]` is returned.
"""
_removeind(a::AbstractFillVector, ind::AbstractVector) = a[begin:(end - length(ind))]

# The removal loops step through `a` and `ind` from index 1 and require `ind` to hold valid indices of `a` in
# strictly increasing order.
function _check_removeind(a::AbstractArray, ind::AbstractVector)
    Base.require_one_based_indexing(a, ind)
    issorted(ind; lt=(≤)) || throw(ArgumentError("indices must be unique and sorted"))
    return nothing
end

function _removeind(a::AbstractVector, ind::AbstractVector)
    _check_removeind(a, ind)
    checkbounds(a, ind)
    na = length(a)
    nind = length(ind)
    nanew = na - nind
    anew = similar(a, nanew)

    # catch empty array (otherwise throws BoundsError in loop)
    na == nind && return anew

    ia = 1
    iind = 1
    ianew = 1
    @inbounds while true
        while iind > nind || ia < ind[iind]
            anew[ianew] = a[ia]
            ia += 1
            ianew += 1
            ianew > nanew && return anew
        end
        ia += 1
        iind += 1
    end
end

function _removeind(a::AbstractMatrix, ind::AbstractVector)
    _check_removeind(a, ind)
    checkbounds(a, :, ind)
    n = size(a, 1)
    na = size(a, 2)
    nind = length(ind)
    nanew = na - nind
    anew = similar(a, n, nanew)

    # catch empty array (otherwise throws BoundsError in loop)
    na == nind && return anew

    ia = 1
    iind = 1
    ianew = 1
    @inbounds while true
        while iind > nind || ia < ind[iind]
            for j in 1:n
                anew[j, ianew] = a[j, ia]
            end
            ia += 1
            ianew += 1
            ianew > nanew && return anew
        end
        ia += 1
        iind += 1
    end
end

# The indices are checked once for all properties, before the properties are changed in parallel. A mask of the
# particles is converted to the indices of the particles to remove.
function _removal_indices(p::AbstractParticles, mask::AbstractVector{Bool})
    n = particle_number(p)
    length(mask) == n ||
        throw(DimensionMismatch("the mask has length $(length(mask)), but there are $n particles"))
    return findall(mask)
end
function _removal_indices(p::AbstractParticles, ind::AbstractVector)
    Base.require_one_based_indexing(ind)
    issorted(ind; lt=(≤)) || throw(ArgumentError("indices must be unique and sorted"))
    isempty(ind) || (1 ≤ first(ind) && last(ind) ≤ particle_number(p)) || throw(BoundsError(p, ind))
    return ind
end

"""
    CosmoParticles.removeind!(p::AbstractParticles, ind::AbstractVector)

In-place removal of the particles at the indices `ind` from all particle properties.

As for [`Base.deleteat!`](@extref), the indices must be unique and sorted, or `ind` is a `Bool` mask of the particles.

# Examples
```jldoctest
julia> p = Particles(:dm, :mass => [1.0, 2.0, 3.0]);

julia> CosmoParticles.removeind!(p, [2]);

julia> p[:mass]
2-element Vector{Float64}:
 1.0
 3.0
```
"""
function removeind!(p::AbstractParticles, ind::AbstractVector)
    ind = _removal_indices(p, ind)
    Threads.@threads for key in keys(p) |> collect # collect used for compatibility with threads
        _setprop!(p, key, _removeind(p[key], ind))
    end

    return p
end

"""
    CosmoParticles.removeind(p::AbstractParticles, ind::AbstractVector; affect=keys(p))

Create new particles without the particles at the indices `ind`.

As for [`Base.deleteat!`](@extref), the indices must be unique and sorted, or `ind` is a `Bool` mask of the particles.

If the keyword argument `affect` is a vector of `Symbol`s, only those properties are indexed into and
added to the newly created particles object.

# Examples
```jldoctest
julia> p = Particles(:dm, :mass => [1.0, 2.0, 3.0]);

julia> CosmoParticles.removeind(p, [2])[:mass]
2-element Vector{Float64}:
 1.0
 3.0
```
"""
function removeind(p::AbstractParticles, ind::AbstractVector; affect=keys(p))
    ind = _removal_indices(p, ind)
    affected_keys = intersect(affect, keys(p)) |> collect # collect used for compatibility with threads

    # preallocate particles (to avoid threading issues)
    pnew = empty(p)
    for key in affected_keys
        key::Symbol # the element type of `affect` is not known
        pnew[key] = p[key]
    end

    Threads.@threads for key in affected_keys
        _setprop!(pnew, key, _removeind(p[key], ind))
    end

    return pnew
end




"""
    CosmoParticles.findall_in(a::AbstractVector, set)

Return all indices of `a` that are in `set`.

If `a` is sorted without repeated values and `set` is sorted, the optimized [`findall_in_sorted`](@ref) is called.
Otherwise, a `Set` is constructed from `set` to perform the checks with `in`.

# Examples
```jldoctest
julia> CosmoParticles.findall_in([5, 1, 3, 2], [2, 3, 7])
2-element Vector{Int64}:
 3
 4
```
"""
function findall_in(a::AbstractVector, set::AbstractVector)
    if issorted(a; lt=(≤)) && issorted(set)
        return findall_in_sorted(a, set)
    else
        return findall_in(a, Set(set))
    end
end

findall_in(a::AbstractVector, set::AbstractSet) = findall(in.(a, (set,)))

"""
    CosmoParticles.findall_in_sorted(a::AbstractVector, set::AbstractVector)

Return all indices of `a` that are in `set`, where both `a` and `set` are assumed to be sorted, and `a` to have no
repeated values.

This uses an optimized algorithm that is faster than creating a `Set` from `set` and performing checks with `in`.

# Examples
```jldoctest
julia> CosmoParticles.findall_in_sorted([1, 2, 3, 5], [2, 3, 7])
2-element Vector{Int64}:
 2
 3
```
"""
function findall_in_sorted(a::AbstractVector, set::AbstractVector)
    Base.require_one_based_indexing(a, set)
    if isempty(a) || isempty(set)
        return Int64[]
    end

    na = length(a)
    nset = length(set)

    ind_all = Vector{Int64}(undef, min(na, nset))

    # for few values in `set` compared with `a`, each value is searched in `a` instead of stepping through all of `a`
    na > 64 * nset && return resize!(ind_all, _gallop_loop!(ind_all, a, set))

    # NOTE: this is an alternative algorithm, which performs slightly worse than the below
    # iind = 0
    # iset = 1
    # for ia in 1:na
    # while a[ia] > set[iset] && iset < nset
    # iset += 1
    # end
    # if a[ia] == set[iset]
    # iind += 1
    # iset += 1
    # ind_all[iind] = ia
    # end
    # end

    iind = 0
    iset = 1
    ia = 1

    # for a large number of values, search for the first indices in a faster way
    if na > 1_000_000
        if first(a) < first(set)
            ia = searchsortedfirst(a, first(set))
        else
            iset = searchsortedfirst(set, first(a))
            iset > nset && return Int64[]
            ia = searchsortedfirst(a, set[iset])
        end
    end

    if ia > na || iset > nset
        return Int64[]
    end

    ind_all, iind = _run_loop!(ind_all, a, ia, set, iset, iind, na, nset)

    return resize!(ind_all, iind)
end

# Searches the values of `set` one after another in `a`, each starting at the index after the previous one, with steps
# doubling in size and then a binary search. Returns the number of indices written to `ind_all`.
function _gallop_loop!(ind_all, a, set)
    na = length(a)
    iind = 0
    ia = 1
    for x in set
        ia > na && break
        lo, hi, step = ia, ia, 1
        while hi ≤ na && a[hi] < x
            lo = hi + 1
            hi = lo + step
            step *= 2
        end
        i = searchsortedfirst(view(a, lo:min(hi, na)), x) + lo - 1
        if i ≤ na && a[i] == x
            iind += 1
            ind_all[iind] = i
            ia = i + 1
        else
            ia = i
        end
    end
    return iind
end

function _run_loop!(ind_all, a, ia, set, iset, iind, na, nset)
    @inbounds while true
        if a[ia] == set[iset]
            iind += 1
            ind_all[iind] = ia
            iset += 1
            ia += 1
            ((ia > na) || (iset > nset)) && break
        else
            if a[ia] < set[iset]
                ia += 1
                ia > na && break
            else
                iset += 1
                iset > nset && break
            end
        end
    end

    return ind_all, iind
end

"""
    CosmoParticles.product_preserve_type(arr::AbstractArray{T}, b::Real) where {T}

Multiply an array with a scalar while preserving the element type of the array.

For unitful arrays, the scalar factor is converted to the number type of the quantity before multiplying.

# Examples
```jldoctest
julia> CosmoParticles.product_preserve_type(Float32[1, 2], 2)
2-element Vector{Float32}:
 2.0
 4.0
```
"""
product_preserve_type(arr::AbstractArray{T}, b::Real) where {T<:Real} = arr .* convert(T, b)
product_preserve_type(arr::AbstractArray{<:Quantity{T}}, b::Real) where {T<:Real} = arr .* convert(T, b)

"""
    CosmoParticles.product_preserve_type!(arr::AbstractArray{T}, b::Real) where {T}

Multiply an array with a scalar in-place while preserving the element type of the array.

By converting the scalar factor to the array element type, this can be more performant than a normal
broadcasted product.
For unitful arrays, the scalar factor is converted to the number type of the quantity before multiplying.

# Examples
```jldoctest
julia> a = Float32[1, 2];

julia> CosmoParticles.product_preserve_type!(a, 2);

julia> a
2-element Vector{Float32}:
 2.0
 4.0
```
"""
function product_preserve_type!(arr::AbstractArray{T}, b::Real) where {T<:Real}
    arr .*= convert(T, b)
end
function product_preserve_type!(arr::AbstractArray{<:Quantity{T}}, b::Real) where {T<:Real}
    arr .*= convert(T, b)
end
function product_preserve_type!(
    arr::ApplyArray{<:Any,N,F},
    b::Real,
) where {N,F<:Union{typeof(hcat),typeof(vcat)}}
    product_preserve_type!.(arr.args, b)
    return arr
end


"""
    CosmoParticles.ustrip_lazy([unit,] a::Number)
    CosmoParticles.ustrip_lazy([unit,] a::AbstractArray)
    CosmoParticles.ustrip_lazy!(unit, a::AbstractArray)

Strips off the units of unitful arrays in a performant way while keeping the number type conserved (not always the case
for [`ustrip`](@extref Unitful.ustrip)).

Like `ustrip` for normal unitful arrays, but without reallocating non-unitful or lazy arrays. Differently to `ustrip`,
this also works for `Number`s and arrays thereof, simply returning the original array.

`ustrip_lazy!` converts the array in place: afterwards, the original array still has the old units, but its
numerical values correspond to the new units. Only the returned array should be used after calling it.

# Examples
```jldoctest
julia> using Unitful

julia> CosmoParticles.ustrip_lazy(u"km", [1.0, 2.0]u"km")
2-element reinterpret(Float64, ::Vector{Quantity{Float64, 𝐋, Unitful.FreeUnits{(km,), 𝐋, nothing}}}):
 1.0
 2.0

julia> CosmoParticles.ustrip_lazy(u"m", [1.0, 2.0]u"km")
2-element Vector{Float64}:
 1000.0
 2000.0

julia> a = [1.0, 2.0]u"km";

julia> CosmoParticles.ustrip_lazy!(u"m", a)
2-element reinterpret(Float64, ::Vector{Quantity{Float64, 𝐋, Unitful.FreeUnits{(km,), 𝐋, nothing}}}):
 1000.0
 2000.0

julia> a[1]  # the original array keeps its units, but holds the values in m
1000.0 km
```
"""
ustrip_lazy(a::Unitful.AbstractQuantity) = ustrip(a)
ustrip_lazy(a::Number) = a
ustrip_lazy(a::AbstractArray) = a
ustrip_lazy(a::Array{<:Quantity}) = ustrip(a)
ustrip_lazy(a::Diagonal{<:Quantity}) = ustrip(a)
ustrip_lazy(a::Bidiagonal{<:Quantity}) = ustrip(a)
ustrip_lazy(a::Tridiagonal{<:Quantity}) = ustrip(a)
ustrip_lazy(a::SymTridiagonal{<:Quantity}) = ustrip(a)

ustrip_lazy(a::AbstractArray{<:Quantity{T}}) where {T} = reinterpret(T, a) #ustrip.(a) # alternative implementation
ustrip_lazy(a::ApplyArray{<:Quantity{T}}) where {T} = reinterpret(T, a)
ustrip_lazy(a::AbstractFill{<:Quantity{T}}) where {T} = reinterpret(T, a)

ustrip_lazy!(u::Unitful.Units, a) = ustrip_lazy(uconvert_lazy!(u, a))
ustrip_lazy(_::Unitful.Units, a::Number) = a
ustrip_lazy(_::Unitful.Units, a::AbstractArray{<:Number}) = a
ustrip_lazy(u::Unitful.Units, a::AbstractArray{<:Quantity}) = ustrip.(u, a)
# ustrip_lazy(u::Unitful.Units, a::AbstractVector{<:Quantity{T}}) where {T<:AbstractFloat} = ustrip_lazy.(u, a)
ustrip_lazy(u::Unitful.Units, a::Quantity{T}) where {T<:Real} = ustrip_lazy(uconvert_lazy(u, a))
function ustrip_lazy(u::Unitful.Units, a::AbstractArray{<:Quantity{T}}) where {T<:AbstractFloat}
    unit(eltype(a)) == u ? ustrip_lazy(a) : ustrip_lazy.(u, a)
end

"""
    CosmoParticles.uconvert_lazy(u::Unitful.Units, a::Quantity)
    CosmoParticles.uconvert_lazy(u::Unitful.Units, a::AbstractArray{<:Quantity})

Converts the unitful number or array to the given units while preserving the number type passed (not always the
case for [`uconvert`](@extref Unitful.uconvert)).

# Examples
```jldoctest
julia> using Unitful

julia> CosmoParticles.uconvert_lazy(u"m", [1.0, 2.0]u"km")
2-element reinterpret(Quantity{Float64, 𝐋, Unitful.FreeUnits{(m,), 𝐋, nothing}}, ::Vector{Quantity{Float64, 𝐋, Unitful.FreeUnits{(km,), 𝐋, nothing}}}):
 1000.0 m
 2000.0 m
```
"""
function uconvert_lazy end

uconvert_lazy(u::Unitful.Units, a::AbstractArray{<:Quantity}) = uconvert_lazy!(u, copy(a))

function uconvert_lazy(u::Unitful.Units, a::Quantity{T,D,U}) where {T,D,U}
    return convert(T, ustrip(u, a)) * u
end

"""
    CosmoParticles.uconvert_lazy!(u::Unitful.Units, a::AbstractArray{<:Quantity{T,D,U}}) where {T,D,U}

Converts the unitful array to the specified units in-place.

Note that after calling this method the original array still has the old units, but the numerical values
correspond to the new units. This method should always be called as `a = uconvert_lazy!(u, a)`.

# Examples
```jldoctest
julia> using Unitful

julia> a = [1.0, 2.0]u"km";

julia> a = CosmoParticles.uconvert_lazy!(u"m", a)
2-element reinterpret(Quantity{Float64, 𝐋, Unitful.FreeUnits{(m,), 𝐋, nothing}}, ::Vector{Quantity{Float64, 𝐋, Unitful.FreeUnits{(km,), 𝐋, nothing}}}):
 1000.0 m
 2000.0 m
```
"""
function uconvert_lazy!(u::Unitful.Units, a::AbstractArray{<:Quantity{T,D,U}}) where {T,D,U}
    Q = Quantity{T,dimension(u),typeof(u)}
    if typeof(u) == U
        return reinterpret(Q, a)
    elseif (u isa Unitful.AffineUnits) || (U <: Unitful.AffineUnits)
        a_unitless = ustrip_lazy(a)
        a_unitless .= ustrip_lazy(Unitful.uconvert_affine.(u, a))
        return reinterpret(Q, a_unitless)
    else
        product_preserve_type!(a, Unitful.convfact(u, U()))
        return reinterpret(Q, a)
    end
end

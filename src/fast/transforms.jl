# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# A forward transform returns Fourier coefficients, so the first bin is the
# spatial mean. The inverse sums both partners of every real Fourier mode.
packed_size(sizes::NTuple{D,Int}) where {D} =
    ntuple(i -> i == 1 ? sizes[1] ÷ 2 + 1 : sizes[i], Val(D))

struct RealTransforms{T,D,F,R}
    forward::F
    backward::R
    scratch::Array{Complex{T},D}
    invnodes::T
end

function RealTransforms(::Type{T}, sizes::NTuple{D,Int}) where {T<:AbstractFloat,D}
    D in (1, 2) && all(>(1), sizes) || throw(ArgumentError("expected a line or rectangle with at least two nodes per axis"))
    a = zeros(Complex{T}, packed_size(sizes))
    if T === Float32 || T === Float64
        axes = ntuple(identity, Val(D))
        f = FFTW.plan_rfft(zeros(T, sizes), axes; num_threads=1)
        b = FFTW.plan_brfft(a, first(sizes), axes; num_threads=1)
        return RealTransforms(f, b, a, inv(T(prod(sizes))))
    end
    # Direct separable DFT in the requested precision. Only n distinct roots
    # are needed on each axis. Reduce the phase before taking the sine.
    roots = map(n -> [cispi(-T(2j)/n) for j in 0:n-1], sizes)
    RealTransforms(roots, similar(a), a, inv(T(prod(sizes))))
end

function forward!(out, fft::RealTransforms, x)
    mul!(out, fft.forward, x)
    out .*= fft.invnodes
end

# A multidimensional brfft may overwrite its input. Keep the caller's
# coefficients intact, except for scratch itself, which is disposable.
function backward!(out, fft::RealTransforms, spectrum)
    a = fft.scratch
    a === spectrum || copyto!(a, spectrum)
    mul!(out, fft.backward, a)
end

function forward!(out, fft::RealTransforms{T,D,<:Tuple}, x) where {T,D}
    nx, ny = size(x,1), size(x,2)
    rx = fft.forward[1]
    tmp = D == 1 ? out : fft.backward
    for y in 1:ny, i in 0:nx÷2
        v = zero(Complex{T})
        for j in 0:nx-1
            v += x[1+j,y] * rx[1+mod(i*j,nx)]
        end
        tmp[1+i,y] = v * fft.invnodes
    end
    if D == 2
        ry = fft.forward[2]
        for i in axes(out,1), j in 0:ny-1
            v = zero(Complex{T})
            for y in 0:ny-1
                v += tmp[i,1+y] * ry[1+mod(y*j,ny)]
            end
            out[i,1+j] = v
        end
    end
    out
end

function backward!(out, fft::RealTransforms{T,D,<:Tuple}, spectrum) where {T,D}
    nx, ny = size(out,1), size(out,2)
    tmp = D == 1 ? spectrum : fft.backward
    if D == 2
        ry = fft.forward[2]
        for i in axes(spectrum,1), y in 0:ny-1
            v = zero(Complex{T})
            for j in 0:ny-1
                v += spectrum[i,1+j] * conj(ry[1+mod(y*j,ny)])
            end
            tmp[i,1+y] = v
        end
    end
    rx = fft.forward[1]
    for y in 1:ny, j in 0:nx-1
        v = real(tmp[1,y])
        for i in 1:nx÷2
            c = real(tmp[1+i,y] * conj(rx[1+mod(i*j,nx)]))
            v += 2i == nx ? c : 2c
        end
        out[1+j,y] = v
    end
    out
end

signed_mode(i, n) = i <= n÷2 ? i : i-n

function wavenumbers(lengths::Union{NTuple{1,T},NTuple{2,T}}, sizes) where {T}
    D = length(lengths)
    dims = packed_size(sizes)
    ntuple(Val(D)) do a
        step = 2T(pi)/lengths[a]
        [step*signed_mode(i,sizes[a]) for i in 0:dims[a]-1]
    end
end

# Keeping both endpoints requires a strict inequality in the padding rule
# of West et al. (1987), Eqs. (21) to (24). The velocity grid must also
# resolve every product through degree M before the final projection.
function padded_sizes(::Type{T}, sizes, order, truncation=:west) where {T}
    factor = Int(widemul(2, order) + (truncation === :dommermuth_yue ? 3 : 0))
    map(sizes) do n
        lower = Int(widemul(factor, n÷2) + 1)
        T <: Union{Float32,Float64} ? nextprod((2,3,5,7), lower) : nextpow(2, lower)
    end
end

function mode_degree(index::CartesianIndex{D}, sizes, fine) where {D}
    maximum(ntuple(a -> cld(abs(signed_mode(index[a]-1, fine[a])), sizes[a]÷2), Val(D)))
end

# A Nyquist cosine on an even grid splits equally between the two signed
# modes. A negative first-axis mode is stored via its Hermitian partner.
function map_spectrum!(coarse, fine, sizes::NTuple{D,Int}, ::Val{lift}) where {D,lift}
    fill!(lift ? fine : coarse, 0)
    ny = size(fine,2)
    for index in CartesianIndices(coarse)
        i = index[1]
        split_x = 2(i-1) == sizes[1]
        j = D == 2 ? signed_mode(index[2]-1, sizes[2]) : 0
        split_y = D == 2 && 2j == sizes[2]
        divisor = (split_x ? 2 : 1) * (split_y ? 2 : 1)
        for y in (split_y ? (j, -j) : (j,))
            b = 1 + mod(y,ny)
            if lift
                fine[i,b] = coarse[index] / divisor
            else
                v = fine[i,b]
                split_x && (v += conj(fine[i,1+mod(-y,ny)]))
                coarse[index] += v
            end
        end
    end
    lift ? fine : coarse
end

lift_spectrum!(fine, coarse, sizes) = map_spectrum!(coarse, fine, sizes, Val(true))
restrict_spectrum!(coarse, fine, sizes) = map_spectrum!(coarse, fine, sizes, Val(false))

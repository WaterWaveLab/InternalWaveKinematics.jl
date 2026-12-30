# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

for family in ("crest-modal", "vertical-taylor", "residual-bounds")
    for dim in ("1d", "2d")
        println(family, "-", dim)
    end
end
println("conformal-strip-1d")
println("interior-contour-1d")
println("certified-kinematics-1d")
println("certified-kinematics-2d")

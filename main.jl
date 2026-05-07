using CSV
const librand = "librandnum.dylib"   

function dot(u, v)
    return Float32(real(conj(u)*v))
end

function length(u)
    return Float32(abs(u))
end

# returns the point on segment s closest to x
function closestPoint(x, s)
    u = s[2] - s[1]
    t = Float32(clamp(Float32(dot(x - s[1], u)) / Float32(dot(u, u)), Float32(0.0), Float32(1.0)))
    return ComplexF32((1 - t) * s[1] + t * s[2])
end

# returns a random value in the range [rMin,rMax]
function random(rMin::Float32, rMax::Float32)            
    t = Float32(ccall((:randnum, librand), Cfloat, ()))
    return Float32(t * (rMax - rMin) + rMin)
end

# solves a Laplace equation Δu = 0 at x0, where the boundary is given
# by a collection of segments, and the boundary conditions are given
# by a function g that can be evaluated at any point in space
function solve(x0, segments, g)         
    eps::Float32 = Float32(0.01) # stopping tolerance
    nWalks::Int = Int(128)   # number of Monte Carlo samples
    maxSteps::Int = Int(16)  # maximum walk length

    total::Float32 = Float32(0.0)
    for i in 1:nWalks
        x::ComplexF32 = x0
        steps::Int = Int(0)
        while true
            R::Float32 = typemax(Float32)
            for s in segments
                p::ComplexF32 = closestPoint(x, s)
                #R = Float32(min(R, length((x - p))))
                R = Float32(min(R, ccall((:length, librand), Cfloat, (Cfloat, Cfloat), real(x-p), imag(x-p))))
            end

            theta::Float32 = Float32(random(Float32(0.0), Float32(2.0 * pi)))
            x = x + ComplexF32(Float32(R * Base.Math.cos(Float32(theta))), Float32(R * Base.Math.sin(Float32(theta))))
            steps = steps + 1

            if (R <= eps || steps >= maxSteps)
                break
            end

        end
        total = total + g(x)
    end
    return Float32(total / nWalks); # Monte Carlo estimate
end

function checker(x)
    s::Float32 = 6.
    return Float32(rem(floor(s * real(x)) + floor(s * imag(x)), 2.0))
end

function float_to_hex(x::Float32)
    bits = reinterpret(UInt32, x)
    return "0x" * uppercase(lpad(string(bits, base=16), 8, '0'))
end

scene = [
    [ComplexF32(0.5, 0.1), ComplexF32(0.9, 0.5)],
    [ComplexF32(0.5, 0.9), ComplexF32(0.1, 0.5)],
    [ComplexF32(0.1, 0.5), ComplexF32(0.5, 0.1)],
    [ComplexF32(0.5, 0.33333333), ComplexF32(0.5, 0.6666666)],
    [ComplexF32(0.33333333, 0.5), ComplexF32(0.6666666, 0.5)]
]

function main()
    ccall((:init_random, librand), Cvoid, ())
    open("juliaOut.csv", "w") do out
        s = Int(128)    # image size
        for j in 0:s-1
            println(stderr, "row $j of $s")
            for i in 0:s-1
                x0 = ComplexF32(Float32(i)/Float32(s), Float32(j)/Float32(s))
                u = solve(x0, scene, checker)
                hex = float_to_hex(u)
                write(out, string(hex)) 
                if (i < s - 1)
                    write(out, ",") 
                end
            end
            write(out, "\n") 
        end
    end
end

main()
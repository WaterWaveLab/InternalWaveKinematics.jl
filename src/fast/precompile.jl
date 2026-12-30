# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

@setup_workload begin
    x = (0:8) .* (2pi/9)
    eta, psi = 0.02 .* cos.(x), 0.05 .* sin.(x)
    @compile_workload begin
        f = kinematics(2pi, eta, psi; order=3, depth=2., unsteady=true)
        kinematic_point(f, (0.2,), -0.4)
        kinematic_grid(f, [-1., -0.1])
        subsurface_velocity(f, [(0., -0.5)])
        subsurface_kinematics(f, [(0., -0.5)])
        g = kinematics((2pi, 2pi), repeat(eta, 1, 5), repeat(psi, 1, 5); order=2)
        kinematic_point(g, (0.2, 0.3), -0.4)
        kinematic_grid(g, [-0.4])
        subsurface_velocity(g, [(0., 0., -0.5)])
    end
end

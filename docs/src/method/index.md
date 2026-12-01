# Method overview

A step of ThetaL has three parts, each on its own page:

1. [Kinematics and the rigid split](@ref): how a normal velocity moves a curve held at equal arclength, and how its
   rigid part is taken out and integrated exactly.
2. [Schemes](@ref): the one-step exponential Runge–Kutta methods that advance all curves together, with the stiff
   part exactly and the rest explicitly.
3. [Symbols, filter and resolution](@ref): the stiff rate per mode that the caller gives, the spectral filter, and
   when N changes.

[Limits](@ref) lists where the method needs care: close approach, rough velocities, the explicit tangential
transport, and the initial layer of a stiff problem.

[Validation](@ref) measures the method against exact solutions, linear stability theory from the literature,
conservation laws and equilibria: the order of each scheme in time, the spectral accuracy in space, and the rate at
which each mode of a stiff flow decays.

%% Section 0: General Information
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Authors : Endre Kovács & Mahmoud Saleh                         %%%
% Date    : 27.01.2026                                           %%%
% Contact : kendre01@gmail.com & mhmodsalh84@gmail.com           %%%
%******************************************************************
%%%                Condition Initializer Function                %%%
%******************************************************************
% DESCRIPTION:
%
% This function sets the initial condition (U0) at time t0 for all grid
% nodes in the computational domain. The analytical form is based on the
% traveling wave solution of the Nagumo equation.
%
%******************************************************************
% INPUTS:
%   t0      : Initial simulation time
%   Node    : Structure containing node coordinates (Node.coords)
%   x0      : Initial wavefront location
%   Nx      : Number of nodes along the x-direction
%   Nz      : Number of nodes along the z-direction
%   Beta    : Parameter in Nagumo equation
%   Gamma   : Parameter in Nagumo equation
%   Delta   : Parameter in Nagumo equation
%
% OUTPUTS:
%   U0      : Column vector containing initial condition values at each node
%
%%% End of Section 0
%% Section 1: The Function
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [U0] = InitializeConditions(t0, Node, x0, Nx, Nz, Beta, Gamma, Delta)

%******************************************************************
% Pre-allocation and Constant Computation
%******************************************************************

N   = Nx * Nz;
U0  = zeros(N,1);

Kappa = sqrt(4 * Beta * (1 + Delta));
Sigma = (Kappa * Delta) / (4 * (1 + Delta));
v     = ((1 + Delta - Gamma) * Kappa) / (2 * (1 + Delta));  % Speed of traveling wave

%******************************************************************
% Set the Initial Conditions
%******************************************************************

for i = 1:N
    U0(i) = (Gamma / 2 * (1 + tanh(Sigma * Gamma * (Node.coords(i, 1) - v * t0 - x0)))).^(1 / Delta);
end

end
%%% End of Section 1

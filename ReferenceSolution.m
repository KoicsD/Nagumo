%% Section 0: General Information
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Authors : Endre Kovács & Mahmoud Saleh                        %%%
% Date    : 27.01.2026                                          %%%
% Contact : kendre01@gmail.com & mhmodsalh84@gmail.com          %%%
%******************************************************************
%%%                   Generate BenchMark Solution               %%%
%******************************************************************
% DESCRIPTION:
%
% This function computes the exact analytical solution of the Nagumo
% equation at a given time, based on Eq. (xxxx) from our published work
% (Ref. xxxx, 2025).
%
%******************************************************************
% INPUTS:
%   tfin              - Final Time
%   Node              - structure variable that contains the grid node coordinates and
%                        their associated physical properties
%                        (e.g. capacity, diffusivity, etc.)
%   x0                - Initial front wave location
%   Nx                - Number of nodes in the x direction
%   Nz                - Number of nodes in the z direction
%   Beta, Gamma       - Nagumo coefficients
%   Delta             - Nagumo coefficient
%
% OUTPUT:
%   BenchMarkSolution - Reference (analytical) solution
%
%%% End of Section 0
%% Section 1: The Function
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [BenchMarkSolution] = ReferenceSolution(tfin, Node, x0, Nx, Nz, Beta, Gamma, Delta)

%******************************************************************
% Pre-allocation and parameter computation
%******************************************************************

%========================================================
% Analytical wave profile constants
%========================================================

N      = Nx * Nz;
Kappa  = sqrt(4 * Beta * (1 + Delta));
Sigma  = (Kappa * Delta) / (4 * (1 + Delta));
v      = ((1 + Delta - Gamma) * Kappa) / (2 * (1 + Delta)); % Wave speed

BenchMarkSolution = zeros(N, 1);

%******************************************************************
% Evaluate analytical solution at all nodes
%******************************************************************

%========================================================
% Loop over all nodes and compute reference solution
%========================================================

for i = 1:N
    BenchMarkSolution(i) = (Gamma / 2 * (1 + tanh(Sigma * Gamma * ...
        (Node.coords(i, 1) - v * tfin - x0)))).^(1 / Delta);
end

end
%%% End of Section 1

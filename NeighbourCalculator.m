%% Section 0: General Information
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Authors : Endre Kovács & Mahmoud Saleh
% Date    : 02.02.2026
% Contact : kendre01@gmail.com & mhmodsalh84@gmail.com
%
%******************************************************************
%%%                 NeighbourCalculator                         %%%
%******************************************************************
%
% DESCRIPTION:
%
% This function determines the four direct neighbors of each cell
% in a structured 2D grid:
%   - Left
%   - Right
%   - Upper
%   - Lower
%
% The neighbor relations are extracted from the system matrix M1.
% While the numerical scheme can be implemented without explicitly
% storing neighbor vectors, their use significantly simplifies and
% accelerates the computations.
%
% Conceptually, this approach is similar to neighbor lists used in
% particle-based methods such as SPH.
%
%%% End of Section 0
%% Section 1: Function Interface
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%******************************************************************
% Input Arguments
%******************************************************************
%
% M1   : system matrix resulting from discretizing Nagumo Equation
% Nx   : Number of cells in the x-direction
% Nz   : Number of cells in the z-direction
%
%******************************************************************
% Output Arguments
%******************************************************************
%
% Neb1 : Left neighbor indicator for each cell
% Neb2 : Right neighbor indicator for each cell
% Neb3 : Upper neighbor indicator for each cell
% Neb4 : Lower neighbor indicator for each cell
%
%%% End of Section 1
%% Section 2: NeighbourCalculator Function
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [Neb1, Neb2, Neb3, Neb4] = NeighbourCalculator(M1, Nx, Nz)

%******************************************************************
% 🧮 Preallocation
%******************************************************************

%========================================================
% Total number of cells
%========================================================

N = Nx * Nz;

%========================================================
% Neighbor vectors
%========================================================

Neb1 = zeros(N, 1);
Neb2 = zeros(N, 1);
Neb3 = zeros(N, 1);
Neb4 = zeros(N, 1);


%******************************************************************
% 🔍 Neighbor Identification
%******************************************************************

%========================================================
% Loop over all cells
%========================================================

for i = 1:N

    % ----------------------------------------------------
    % Position index in x-direction
    % ----------------------------------------------------
    rx = rem(i, Nx);

    % ----------------------------------------------------
    % Left neighbor
    % ----------------------------------------------------
    if (rx > 1 || rx < 1)
        Neb1(i) = M1(i, i - 1);
    end

    % ----------------------------------------------------
    % Right neighbor
    % ----------------------------------------------------
    if (rx > 0)
        Neb2(i) = M1(i, i + 1);
    end

    % ----------------------------------------------------
    % Upper neighbor
    % ----------------------------------------------------
    if (i > Nx)
        Neb3(i) = M1(i, i - Nx);
    end

    % ----------------------------------------------------
    % Lower neighbor
    % ----------------------------------------------------
    if (i <= Nx * (Nz - 1))
        Neb4(i) = M1(i, i + Nx);
    end
end

end


%%% End of Section 2
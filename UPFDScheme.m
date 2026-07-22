%% Section 0: General Information
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Authors : Endre Kovács & Mahmoud Saleh                        %%%
% Date    : 02.02.2026                                          %%%
% Contact : kendre01@gmail.com & mhmodsalh84@gmail.com          %%%
%******************************************************************
%%%                         UPFDScheme                           %%%
%******************************************************************
% Description:
%
% This function implements the final formula of the UPFD scheme.
%
% The UPFD method treats the actual node implicitly and the neighbouring
% nodes explicitly.
%
% The implemented formula is:
%
%   U_Temp(i) = ( U(i) + dt * a0(i) ) / ( 1 + dt * b(i) )
%
% where:
%
%   a0(i) = sum of neighbour contributions
%
% More explicitly:
%
%   a0(i) =
%       Neb1(i) * U(i - 1)  +
%       Neb2(i) * U(i + 1)  +
%       Neb3(i) * U(i - Nx) +
%       Neb4(i) * U(i + Nx)
%
% depending on whether the corresponding neighbour exists.
%
% The function computes only the linear diffusion contribution.
% Nonlinear reaction terms and boundary conditions should be applied
% outside this function in the main solver script.
%
%%% End of Section 0


%% Section 1: The Arguments
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%******************************************************************
% Input Arguments
%******************************************************************
%
%   U    : State vector of the unknown variable at the current
%          simulation time t.
%
%   Nx, Nz : Number of nodes in the x and z directions, respectively.
%
%   dt   : Current time-step size.
%
%   b    : Diagonal decay-rate vector.
%
%   Neb1 : Vector of left-neighbour coefficients for each node.
%   Neb2 : Vector of right-neighbour coefficients for each node.
%   Neb3 : Vector of upper-neighbour coefficients for each node.
%   Neb4 : Vector of lower-neighbour coefficients for each node.
%
% The function is called as:
%
%   UPFDScheme(U, Nx, Nz, dt, b, Neb1, Neb2, Neb3, Neb4)
%
%******************************************************************
% Output Arguments
%******************************************************************
%
%   U_Temp : Solution vector obtained using the UPFD scheme.

%
% This function can return either:
%
%   U_Temp
%
% or:
%
%   U_Temp, a0
%
%%% End of Section 1


%% Section 2: The Function
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [U_Temp] = UPFDScheme(U, Nx, Nz, dt, b, Neb1, Neb2, Neb3, Neb4)

%******************************************************************
% Pre-Allocation
%******************************************************************

N      = Nx * Nz;
a0     = zeros(N,1);
U_Temp = zeros(N,1);

%******************************************************************
% Core Calculations: UPFD Formula
%******************************************************************

for i = 1:N

    rx = rem(i, Nx);

    % Left neighbour
    if rx ~= 1
        a0(i) = a0(i) + Neb1(i) * U(i - 1);
    end

    % Right neighbour
    if rx ~= 0
        a0(i) = a0(i) + Neb2(i) * U(i + 1);
    end

    % Upper neighbour
    if i > Nx
        a0(i) = a0(i) + Neb3(i) * U(i - Nx);
    end

    % Lower neighbour
    if i <= Nx * (Nz - 1)
        a0(i) = a0(i) + Neb4(i) * U(i + Nx);
    end

    U_Temp(i) = (U(i) + dt * a0(i)) / (1 + dt * b(i));

end

end % End of Function

%%% End of Section 2
%% Section 0: General Information
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Authors : Endre Kovács & Mahmoud Saleh                        %%%
% Date    : 27.01.2026                                          %%%
% Contact : kendre01@gmail.com & mhmodsalh84@gmail.com          %%%
%******************************************************************
%%%                   Stiffness Calculator                      %%%
%******************************************************************
% DESCRIPTION:
%
% This function performs the following tasks:
%    1. Calculates the stiffness ratio of the ODEs system
%    2. Determines the maximum time-step for which the Explicit-
%       Euler method remains stable
%
%******************************************************************
% INPUT:
%   M1          - Matrix of the ODE system
%   N           - Total Number of Nodes
%
% OUTPUT:
%   StiffRatio  : Stiffness ratio of the system
%   dtMAX       : Maximum stable time-step for the Explicit Euler method
%
%%% End of Section 0

%% Section 1: The Function
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [StiffRatio, dtMAX] = StiffnessCalculator(M1, N)

%******************************************************************
% Pre-Allocation and Eigenvalue Calculation
%******************************************************************

%========================================================
% Compute all eigenvalues of the system matrix
%========================================================

E    = eig(M1);  % Eigenvalues
Emax = 0;
E0   = -1;
Emin = -2;

%******************************************************************
% Determine Max and Min Eigenvalues
%******************************************************************

%========================================================
% Find the maximum negative and minimum non-zero eigenvalues
%========================================================

for i = 1:N
    if E(i) < Emax
        Emax = E(i);
    end

    if E(i) > E0
        E0 = E(i);
    end
end

for i = 1:N
    if E(i) > Emin
        if E(i) < E0
            Emin = E(i);
        end
    end
end

%******************************************************************
% Calculate Output Quantities
%******************************************************************

%========================================================
% Compute the maximum stable time step and stiffness ratio
%========================================================

dtMAX      = -2 / Emax;      % Max timestep for Explicit Euler
StiffRatio = Emax / Emin;

end

%%% End of Section 1

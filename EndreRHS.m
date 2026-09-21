%% Section 0: General Information
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Authors : Endre Kovács & Mahmoud Saleh                         %%%
% Date    : 06.09.2026                                           %%%
% Contact : kendre01@gmail.com & mhmodsalh84@gmail.com           %%%
%******************************************************************
%%%              Right-Hand Side Calculation                     %%%
%%%                 for MATLAB ode15s Solver                     %%%
%******************************************************************
% DESCRIPTION:
%
% This function calculates the right-hand side of the spatially
% discretized Nagumo equation during the ode15s reference solution.
%
% The governing semi-discrete system is:
%
%        dU/dt = M1*U
%                + Beta*U.*(1-U.^Delta).*(U.^Delta-Gamma)
%
% The treatment of the solution vector depends on the prescribed
% boundary-condition type.
%
% Two cases are currently considered:
%
%   1. Dirichlet boundary conditions
%
%      The solution vector received from ode15s may contain boundary
%      values that do not satisfy the prescribed Dirichlet conditions.
%
%      Therefore, before calculating the right-hand side, the boundary
%      values are replaced by the exact prescribed values evaluated at
%      the current time and boundary-node coordinates.
%
%   2. Neumann boundary conditions
%
%      The current implementation supports zero-Neumann boundary
%      conditions. The system matrix M1 already represents the absence
%      of external diffusive flux through the domain boundaries.
%
%      Therefore, the complete solution vector received from ode15s
%      is used directly in the right-hand-side calculation.
%
% Mixed Dirichlet and Neumann boundary conditions are already excluded
% in the ReferenceSolutionode15s function.
%
% Non-zero Neumann boundary conditions are not included yet.
%
%******************************************************************
% INPUTS:
%
%   time   : Current time supplied by ode15s
%
%   y      : Current solution vector supplied by ode15s
%
%   M1     : System matrix resulting from the spatial discretization
%
%   Node   : Structure variable containing node coordinates and
%            physical properties
%
%   Border : Structure variable containing boundary node indices
%
%   BC     : Structure variable containing boundary-condition
%            types and formulas
%
%   Beta   : Coefficient in the Nagumo reaction term
%
%   Gamma  : Coefficient in the Nagumo reaction term
%
%   Delta  : Coefficient in the Nagumo reaction term
%
%   BCMode : Boundary-condition mode identified by
%            ReferenceSolutionode15s
%
% OUTPUT:
%
%   dydt   : Right-hand-side vector returned to ode15s
%
%%% End of Section 0


%% Section 1: The Function
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [dydt] = EndreRHS( ...
    time,y,M1,Node,Border,BC,Beta,Gamma,Delta,BCMode)


%******************************************************************
% Dirichlet Boundary Condition Case
%******************************************************************

%========================================================
% Apply the prescribed Dirichlet boundary values
%========================================================

if strcmpi(BCMode,'Dirichlet')

    % Create a local copy of the solution vector received from ode15s
    yForRHS = y;

    % Replace the boundary-node values by the exact prescribed
    % Dirichlet values at the current time
    yForRHS = ApplyBoundaryConditions( ...
        yForRHS,time,Node,Border,BC);


    %========================================================
    % Calculate the right-hand side
    %========================================================
    %
    % The right-hand side is calculated using the corrected
    % Dirichlet boundary values.

    RHS = M1*yForRHS ...
        + Beta*yForRHS.*(1-yForRHS.^Delta) ...
        .*(yForRHS.^Delta-Gamma);


%******************************************************************
% Neumann Boundary Condition Case
%******************************************************************

elseif strcmpi(BCMode,'Neumann')

    %========================================================
    % Calculate the right-hand side
    %========================================================
    %
    % For zero-Neumann boundary conditions, M1 already represents
    % zero external diffusive flux.
    %
    % Therefore, the complete solution vector supplied by ode15s
    % is used directly.

    RHS = M1*y ...
        + Beta*y.*(1-y.^Delta) ...
        .*(y.^Delta-Gamma);


%******************************************************************
% Unknown Boundary Condition Case
%******************************************************************

else

    error('Unknown boundary-condition mode in EndreRHS.');

end


%******************************************************************
% Return Right-Hand Side to ode15s
%******************************************************************

%========================================================
% Define the time derivative
%========================================================

dydt = RHS;


end

%%% End of Section 1
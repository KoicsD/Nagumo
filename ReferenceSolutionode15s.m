%% Section 0: General Information
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Authors : Endre Kovács & Mahmoud Saleh                         %%%
% Date    : 06.09.2026                                           %%%
% Contact : kendre01@gmail.com & mhmodsalh84@gmail.com           %%%
%******************************************************************
%%%                    Reference Solution                        %%%
%%%              Using MATLAB ode15s Solver                      %%%
%******************************************************************
% DESCRIPTION:
%
% This function calculates a high-precision reference solution of
% the spatially discretized Nagumo equation using MATLAB ode15s.
%
% The function first identifies the type of boundary conditions
% prescribed on the computational domain.
%
% The following cases are considered:
%
%   1. All boundary conditions are Dirichlet.
%
%   2. All boundary conditions are Neumann.
%
%   3. Mixed Dirichlet and Neumann boundary conditions.
%
% In the Dirichlet case, the prescribed boundary values are imposed
% during the evaluation of the right-hand side in the Endre function.
%
% In the zero-Neumann case, the complete system is solved using the
% system matrix M1.
%
% Mixed Dirichlet and Neumann boundary conditions are not included
% in the reference solver yet.
%
% The precision of ode15s is defined by the user through the input
% variable "Precision".
%
%******************************************************************
% INPUTS:
%
%   t0        : Initial simulation time
%
%   tfin      : Final simulation time
%
%   U0        : Initial-condition vector
%
%   M1        : System matrix resulting from the spatial
%               discretization
%
%   Node      : Structure variable containing node coordinates
%               and physical properties
%
%   Border    : Structure variable containing boundary node indices
%
%   BC        : Structure variable containing boundary-condition
%               types and formulas
%
%   Beta      : Coefficient in the Nagumo reaction term
%
%   Gamma     : Coefficient in the Nagumo reaction term
%
%   Delta     : Coefficient in the Nagumo reaction term
%
%   Precision : Relative and absolute tolerance used by ode15s
%
% OUTPUT:
%
%   BenchMarkSolution : Reference solution vector at t = tfin
%
%%% End of Section 0


%% Section 1: The Function
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [BenchMarkSolution] = ReferenceSolutionode15s( ...
    t0,tfin,U0,M1,Node,Border,BC,Beta,Gamma,Delta,Precision)


%******************************************************************
% Identify Boundary Condition Types
%******************************************************************

%========================================================
% Names of the boundary groups
%========================================================

BoundaryNames = {'Left','Right','Upper','Lower','Corners'};


%========================================================
% Read the boundary-condition type of each boundary
%========================================================

BoundaryTypes = cell(size(BoundaryNames));

for i = 1:length(BoundaryNames)

    BoundaryTypes{i} = BC.(BoundaryNames{i}).Type;

end


%******************************************************************
% Determine Boundary Condition Case
%******************************************************************

%========================================================
% Check whether all boundaries have the same type
%========================================================

AllDirichlet = all(strcmpi(BoundaryTypes,'Dirichlet'));

AllNeumann = all(strcmpi(BoundaryTypes,'Neumann'));


%========================================================
% Select the boundary-condition mode
%========================================================

if AllDirichlet

    BCMode = 'Dirichlet';

elseif AllNeumann

    BCMode = 'Neumann';

else

    error(['Mixed Dirichlet and Neumann boundary conditions are not ' ...
        'included in the reference solution yet.']);

end


%******************************************************************
% Define ode15s Solver Settings
%******************************************************************

%========================================================
% Define solver precision
%========================================================

opts = odeset( ...
    'RelTol',Precision, ...
    'AbsTol',Precision);


%========================================================
% Define simulation time interval
%========================================================

tspan = [t0 tfin];


%******************************************************************
% Calculate Reference Solution
%******************************************************************

%========================================================
% Solve the semi-discrete system using ode15s
%========================================================
%
% ode15s sends the current time and solution vector to the
% Endre function.
%
% Endre calculates the right-hand side of the system while
% applying the appropriate treatment of the boundary conditions.

[T,Y] = ode15s( ...
    @(time,y) EndreRHS( ...
    time,y,M1,Node,Border,BC,Beta,Gamma,Delta,BCMode), ...
    tspan,U0,opts);


%******************************************************************
% Extract Final Reference Solution
%******************************************************************

%========================================================
% Extract the solution at the final simulation time
%========================================================
%
% The last row of Y contains the solution calculated by ode15s
% at t = tfin.
%
% The transpose converts the solution into an N x 1 vector.

BenchMarkSolution = Y(end,:).';


%******************************************************************
% Apply Final Dirichlet Boundary Values
%******************************************************************

%========================================================
% Set the exact boundary values at t = tfin
%========================================================
%
% In the Dirichlet case, the boundary values carried internally
% by ode15s are not used when calculating the physical right-hand
% side.
%
% Therefore, after ode15s reaches tfin, the exact prescribed
% Dirichlet values are assigned to the boundary nodes.

if AllDirichlet

    BenchMarkSolution = ApplyDirichletBC( ...
        BenchMarkSolution,tfin,Node,Border,BC);

end


end

%%% End of Section 1
%% Section 0: General Information
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Authors : Endre Kovács & Mahmoud Saleh                         %%%
% Date    : 06.09.2026                                           %%%
% Contact : kendre01@gmail.com & mhmodsalh84@gmail.com           %%%
%******************************************************************
%%%                 Apply Boundary Conditions                    %%%
%%%             for Structured Mesh Applications                 %%%
%******************************************************************
% DESCRIPTION:
%
% This function applies the prescribed boundary conditions to the
% solution vector.
%
% The boundary-condition information is obtained from the BC
% structure defined by the DefineConditions function.
%
% The following boundary groups are considered:
%
%   - Left boundary
%   - Right boundary
%   - Upper boundary
%   - Lower boundary
%   - Corner nodes
%
% Two boundary-condition cases are currently considered:
%
%   1. Dirichlet boundary conditions
%
%      The solution values at the boundary nodes are replaced by
%      the prescribed boundary values:
%
%             U = BC.Formula(t,x,z)
%
%   2. Neumann boundary conditions
%
%      The current implementation considers zero-Neumann boundary
%      conditions. No direct modification of the solution vector
%      is required.
%
%      Therefore, the solution vector U is returned unchanged.
%
% Mixed Dirichlet and Neumann boundary conditions are not included
% in the current implementation.
%
% This function can be used by both:
%
%   - The ode15s reference solver through EndreRHS
%
%   - The numerical time-integration schemes
%
%******************************************************************
% INPUTS:
%
%   U      : Current solution vector
%
%   Border : Structure variable containing boundary node indices
%
%   Node   : Structure variable containing node coordinates
%
%   time   : Current simulation time
%
%   BC     : Structure variable containing boundary-condition
%            types and formulas
%
% OUTPUT:
%
%   U      : Solution vector after applying the prescribed
%            boundary conditions
%
%%% End of Section 0


%% Section 1: The Function
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [U] = ApplyBoundaryConditions(U,Border,Node,time,BC)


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


%========================================================
% Determine the boundary-condition case
%========================================================

AllDirichlet = all(strcmpi(BoundaryTypes,'Dirichlet'));

AllNeumann = all(strcmpi(BoundaryTypes,'Neumann'));


%******************************************************************
% Neumann Boundary Condition Case
%******************************************************************

%========================================================
% Return the solution vector without modification
%========================================================
%
% For zero-Neumann boundary conditions, no boundary values
% have to be imposed directly on U.
%
% Therefore, U is returned unchanged.

if AllNeumann

    return

end


%******************************************************************
% Dirichlet Boundary Condition Case
%******************************************************************

%========================================================
% Apply the prescribed Dirichlet boundary values
%========================================================

if AllDirichlet

    for i = 1:length(BoundaryNames)

        boundary = BoundaryNames{i};

        nodeIDs = Border.(boundary);


        % ----------------------------------------------------
        % Loop through the nodes of the current boundary
        % ----------------------------------------------------

        for j = 1:length(nodeIDs)

            node = nodeIDs(j);

            x = Node.coords(node,1);
            z = Node.coords(node,2);

            U(node) = BC.(boundary).Formula(time,x,z);

        end

    end


%******************************************************************
% Mixed Boundary Condition Case
%******************************************************************

else

    error(['Mixed Dirichlet and Neumann boundary conditions are not ' ...
        'included in ApplyBoundaryConditions yet.']);

end


end

%%% End of Section 1
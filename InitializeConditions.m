%% Section 0: General Information
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Authors : Endre Kovács & Mahmoud Saleh                         %%%
% Date    : 05.09.2026                                           %%%
% Contact : kendre01@gmail.com & mhmodsalh84@gmail.com           %%%
%******************************************************************
%%%                Condition Initializer Function                %%%
%******************************************************************
%
% DESCRIPTION:
%
% This function initializes the solution vector U0 by evaluating
% the prescribed initial-condition formula at every computational
% node.
%
% The ordering of U0 follows exactly the ordering already defined
% in Node.coords.
%
% For the rectangular computational domain:
%
%   - The upper-left corner is the origin.
%   - The x-coordinate increases from left to right.
%   - The z-coordinate increases from top to bottom.
%   - Nodes are numbered from left to right along each row and
%     then continue on the following row.
%
% Therefore:
%
%       U0(i)
%
% corresponds directly to:
%
%       Node.coords(i,:)
%
%******************************************************************
%
% INPUTS:
%
%   Node
%       Structure containing the coordinates of all computational
%       nodes:
%
%           Node.coords(:,1) = x-coordinate
%           Node.coords(:,2) = z-coordinate
%
%
%   IC
%       Structure containing the prescribed initial-condition
%       formula:
%
%           IC.Formula(x,z)
%
%
% OUTPUT:
%
%   U0
%       Column vector containing the initial-condition value at
%       every computational node.
%
%%% End of Section 0


%% Section 1: The Function
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function U0 = InitializeConditions(Node, IC)


%******************************************************************
% Pre-allocation
%******************************************************************

%========================================================
% Number of Computational Nodes
%========================================================

N = size(Node.coords, 1);


%========================================================
% Initialize Solution Vector
%========================================================

U0 = zeros(N,1);


%******************************************************************
% Set Initial Conditions
%******************************************************************

%========================================================
% Evaluate Initial Condition at Every Node
%========================================================

for i = 1:N

    %-----------------------------------------------------
    % Coordinates of Node i
    %-----------------------------------------------------

    x = Node.coords(i,1);

    z = Node.coords(i,2);


    %-----------------------------------------------------
    % Initial-Condition Value at Node i
    %-----------------------------------------------------

    U0(i) = IC.Formula(x,z);

end


%%% End of Section 1

end
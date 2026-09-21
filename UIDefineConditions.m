%% Section 0: General Information
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Authors : Endre Kovács & Mahmoud Saleh                         %%%
% Date    : 03.09.2026                                           %%%
% Contact : kendre01@gmail.com & mhmodsalh84@gmail.com           %%%
%******************************************************************
%%%           Initial and Boundary Condition Definition           %%%
%%%             for Structured Mesh Applications                 %%%
%******************************************************************
% DESCRIPTION:
%
% This function defines:
%
%   1. The boundary-condition type and corresponding formula
%      for each boundary of the computational domain.
%
%   2. The initial-condition formula.
%
% The following boundary groups are considered:
%
%   - Left boundary
%   - Right boundary
%   - Upper boundary
%   - Lower boundary
%   - Corner nodes
%
% For each boundary group, the user defines:
%
%   - Boundary-condition type
%     (Dirichlet or Neumann)
%
%   - Boundary-condition formula as a function of:
%
%          t : time
%          x : x-coordinate
%          z : z-coordinate
%
% The initial condition is defined as a function of:
%
%          x : x-coordinate
%          z : z-coordinate
%
% The user enters only the mathematical expression.
% The function automatically converts the expressions into
% MATLAB anonymous functions.
%
%******************************************************************
% INPUTS:
%
%   None
%
% OUTPUTS:
%
%   BC.Left.Type       : Type of left boundary condition
%   BC.Left.Formula    : Formula of left boundary condition
%
%   BC.Right.Type      : Type of right boundary condition
%   BC.Right.Formula   : Formula of right boundary condition
%
%   BC.Upper.Type      : Type of upper boundary condition
%   BC.Upper.Formula   : Formula of upper boundary condition
%
%   BC.Lower.Type      : Type of lower boundary condition
%   BC.Lower.Formula   : Formula of lower boundary condition
%
%   BC.Corners.Type    : Type of corner boundary condition
%   BC.Corners.Formula : Formula of corner boundary condition
%
%   IC.Formula         : Formula of the initial condition
%
%%% End of Section 0


%% Section 1: The Function
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [BC, IC] = UIDefineConditions()

%******************************************************************
% Display Instructions
%******************************************************************

%========================================================
% Explain the required condition information
%========================================================

fprintf('\n');
fprintf('============================================================\n');
fprintf('          INITIAL AND BOUNDARY CONDITION DEFINITION\n');
fprintf('============================================================\n');
fprintf('\n');

fprintf('For each boundary, specify:\n');
fprintf('  1. Boundary-condition type: Dirichlet or Neumann\n');
fprintf('  2. Boundary-condition formula\n');
fprintf('\n');

fprintf('The boundary formula can depend on:\n');
fprintf('        t = time\n');
fprintf('        x = x-coordinate\n');
fprintf('        z = z-coordinate\n');
fprintf('\n');

fprintf('The initial-condition formula can depend on:\n');
fprintf('        x = x-coordinate\n');
fprintf('        z = z-coordinate\n');
fprintf('\n');

fprintf('Enter only the mathematical expression of each formula.\n');
fprintf('The code will construct the corresponding function.\n');
fprintf('\n');

fprintf('============================================================\n');
fprintf('\n');


%******************************************************************
% Boundary Groups
%******************************************************************

%========================================================
% Names of the boundary groups
%========================================================

boundaryNames = {'Left', 'Right', 'Upper', 'Lower', 'Corners'};


%******************************************************************
% Define Boundary Conditions
%******************************************************************

%========================================================
% Loop through all boundary groups
%========================================================

for i = 1:length(boundaryNames)

    boundary = boundaryNames{i};


    % ----------------------------------------------------
    % Define boundary-condition type
    % ----------------------------------------------------

    validType = false;

    while ~validType

        BC.(boundary).Type = input( ...
            ['Enter ' boundary ...
            ' boundary type (Dirichlet/Neumann): '], 's');

        if strcmpi(BC.(boundary).Type, 'Dirichlet')

            BC.(boundary).Type = 'Dirichlet';
            validType = true;

        elseif strcmpi(BC.(boundary).Type, 'Neumann')

            BC.(boundary).Type = 'Neumann';
            validType = true;

        else

            fprintf('❌ Invalid boundary type.\n');
            fprintf('   Please enter either Dirichlet or Neumann.\n\n');

        end

    end


    % ----------------------------------------------------
    % Define boundary-condition formula
    % ----------------------------------------------------

    validFormula = false;

    while ~validFormula

        FormulaText = input( ...
            ['Enter ' boundary ...
            ' boundary formula using t, x, and z: '], 's');

        try

            % Construct the anonymous function
            TestFormula = str2func( ...
                ['@(t,x,z) ' FormulaText]);

            % Test the formula using numerical values
            TestValue = TestFormula(0.37, 0.41, 0.53);

            % Confirm numerical output
            if ~isnumeric(TestValue)

                error('The formula does not return a numerical value.');

            end

            % Store the validated formula
            BC.(boundary).Formula = TestFormula;

            validFormula = true;

        catch

            fprintf('❌ Invalid boundary formula.\n');
            fprintf('   The formula may contain only t, x, z,\n');
            fprintf('   numerical constants, and valid MATLAB functions.\n\n');

        end

    end

    fprintf('\n');

end


%******************************************************************
% Define Initial Condition
%******************************************************************

%========================================================
% Define initial-condition formula
%========================================================

fprintf('------------------------------------------------------------\n');
fprintf('                 INITIAL CONDITION\n');
fprintf('------------------------------------------------------------\n');
fprintf('\n');

validFormula = false;

while ~validFormula

    FormulaText = input( ...
        'Enter initial-condition formula using x and z: ', 's');

    try

        % Construct the anonymous function
        TestFormula = str2func( ...
            ['@(x,z) ' FormulaText]);

        % Test the formula using numerical values
        TestValue = TestFormula(0.41, 0.53);

        % Confirm numerical output
        if ~isnumeric(TestValue)

            error('The formula does not return a numerical value.');

        end

        % Store the validated formula
        IC.Formula = TestFormula;

        validFormula = true;

    catch

        fprintf('❌ Invalid initial-condition formula.\n');
        fprintf('   The formula may contain only x, z,\n');
        fprintf('   numerical constants, and valid MATLAB functions.\n\n');

    end

end

fprintf('\n');


%******************************************************************
% Display Condition Summary
%******************************************************************

%========================================================
% Show selected boundary-condition types
%========================================================

fprintf('============================================================\n');
fprintf('                    CONDITIONS DEFINED\n');
fprintf('============================================================\n');
fprintf('\n');

for i = 1:length(boundaryNames)

    boundary = boundaryNames{i};

    fprintf('%-8s : %s\n', ...
        boundary, BC.(boundary).Type);

end

fprintf('\n');
fprintf('Initial-condition formula successfully defined.\n');
fprintf('\n');
fprintf('Initial and boundary conditions completed successfully.\n');
fprintf('============================================================\n');

end

%%% End of Section 1